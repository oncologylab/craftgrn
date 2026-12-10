"""Shipped model registry, model download / cache and model bundles (model.json card + LightGBM text models)."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
import sys
import tarfile
import tempfile
import urllib.request
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from craftgrn.core.genome import check_genome
from craftgrn.core.resources import shared_path

# Placeholder until the bundle is hosted (Zenodo or similar); set CRAFTGRN_MODEL_URL to use another location.
MODEL_URL = "https://example.invalid/craftgrn-models/v0.2.0"
INPUT_KEYS = ("ATAC", "DNase", "H3K27ac", "ATAC+H3K27ac")
KINDS = {
    "model": "per-TF model",
    "fallback_motif_x_signal": "fallback: untrained motif x signal",
    "fallback_motif": "fallback: motif alone (no model)",
}


# binding_call cutoffs per target precision (held-out LOCO scores of the line's training rows; NaN = not calibrated)
CUTOFF_COLUMNS = {0.5: "cutoff_p50", 0.6: "cutoff_p60", 0.7: "cutoff_p70"}


def cutoff_column(target_precision: float) -> str:
    for t, c in CUTOFF_COLUMNS.items():
        if abs(float(target_precision) - t) < 1e-9:
            return c
    raise ValueError(f"target_precision must be one of {sorted(CUTOFF_COLUMNS)}")


def cache_dir(path: str | os.PathLike[str] | None = None) -> Path:
    if path is not None:
        return Path(path)
    if os.environ.get("CRAFTGRN_CACHE"):
        return Path(os.environ["CRAFTGRN_CACHE"])
    if sys.platform == "win32":
        return Path(os.environ.get("LOCALAPPDATA", Path.home())) / "craftgrn" / "Cache"
    return Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "craftgrn"


@lru_cache(maxsize=4)
def registry(genome: str) -> pd.DataFrame:
    check_genome(genome)
    r = pd.read_csv(shared_path("models", f"registry_{genome}.tsv"), sep="\t", dtype=str, keep_default_na=False)
    r["bytes"] = r["bytes"].astype(np.int64)
    r["prior_experiments"] = r["prior_experiments"].astype(np.int64)
    for c in CUTOFF_COLUMNS.values():
        r[c] = pd.to_numeric(r[c], errors="coerce")
    return r


def list_models(genome: str, input: str | None = None) -> pd.DataFrame:
    """One line per TF and input: model kind, training data tier, scoring, features, motif matrices, download size.

    motif_A / motif_K name the matrices scored on the ATAC or DNase part and on the H3K27ac part ("HOCOMOCO:<id>",
    "JASPAR:<id>+<id>" or "de novo"); motif_flags lists models whose training tables were scored with more than one
    matrix set. cutoff_p50 / cutoff_p60 / cutoff_p70 are the binding_call cutoffs for target precision 0.5 / 0.6 / 0.7
    (NaN: no calibrated cutoff; cutoff_note says why).
    """
    r = registry(genome)
    if input is not None:
        if input not in INPUT_KEYS:
            raise ValueError(f"input must be one of {INPUT_KEYS}")
        r = r[r.input == input]
    cols = ["tf", "input", "kind", "tier", "scoring", "features", "motif_A", "motif_K", "motif_flags"]
    out = r[[*cols, *CUTOFF_COLUMNS.values(), "cutoff_note", "bytes"]].copy()
    out["kind"] = out.kind.map(KINDS)
    return out.reset_index(drop=True)


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _model_dir(entry: pd.Series, cache: Path) -> Path:
    return cache / "models" / Path(entry.archive).with_suffix("").with_suffix("")


def fetch_model(
    entry: pd.Series, cache: str | os.PathLike[str] | None = None, model_dir: str | os.PathLike[str] | None = None
) -> Path:
    """Folder of one model: a local bundle (`model_dir` / CRAFTGRN_MODEL_DIR) or the cache, downloading when absent."""
    local = model_dir or os.environ.get("CRAFTGRN_MODEL_DIR")
    if local:
        d = Path(local) / Path(entry.archive).with_suffix("").with_suffix("")
        if (d / "model.json").exists():
            return d
        tgz = Path(local) / entry.archive
        if not tgz.exists():
            raise FileNotFoundError(f"model {entry.archive} not found under {local}")
        return _unpack(tgz, entry, cache_dir(cache))
    c = cache_dir(cache)
    d = _model_dir(entry, c)
    if (d / "model.json").exists():
        return d
    base = os.environ.get("CRAFTGRN_MODEL_URL", MODEL_URL)
    if "example.invalid" in base:
        raise RuntimeError(
            "the CraftGRN model bundle has no download location yet: set CRAFTGRN_MODEL_URL, or "
            "CRAFTGRN_MODEL_DIR to a local copy of the bundle"
        )
    c.mkdir(parents=True, exist_ok=True)
    with (
        tempfile.NamedTemporaryFile(dir=c, suffix=".tar.gz", delete=False) as tmp,
        urllib.request.urlopen(f"{base}/{entry.archive}", timeout=120) as resp,
    ):
        shutil.copyfileobj(resp, tmp)
    try:
        return _unpack(Path(tmp.name), entry, c)
    finally:
        Path(tmp.name).unlink(missing_ok=True)


def _unpack(tgz: Path, entry: pd.Series, cache: Path) -> Path:
    got = _sha256(tgz)
    if got != entry.sha256:
        raise RuntimeError(f"checksum mismatch for {entry.archive}: expected {entry.sha256}, got {got}")
    d = _model_dir(entry, cache)
    d.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tgz) as tf:
        names = tf.getnames()
        if any(n.startswith(("/", "..")) or "/../" in n for n in names):
            raise RuntimeError(f"unsafe path in {tgz}")
        tf.extractall(d.parent, filter="data")
    return d


def download_models(
    genome: str, tfs: list[str] | None = None, input: str | None = None, cache: str | os.PathLike[str] | None = None
) -> pd.DataFrame:
    """Download (and verify) model archives into the cache; returns the registry lines fetched."""
    r = registry(genome)
    r = r[r.kind == "model"]
    if tfs:
        r = r[r.tf.str.upper().isin({t.upper() for t in tfs})]
    if input:
        r = r[r.input == input]
    for _, e in r.iterrows():
        fetch_model(e, cache)
    return r.reset_index(drop=True)


@dataclass
class TFBSModel:
    """A per-TF model bundle: card (model.json), LightGBM model text(s), TF prior table, optional motif."""

    card: dict[str, Any]
    start_model: str
    prior_model: str | None = None
    prior_table: pd.DataFrame | None = field(default=None, repr=False)
    motif: list[tuple[str, np.ndarray]] | None = field(default=None, repr=False)
    parts: tuple[TFBSModel, TFBSModel] | None = field(default=None, repr=False)  # (local, shipped) when combined

    @property
    def features(self) -> list[str]:
        return list(self.card["features"])

    def save(self, path: str | os.PathLike[str]) -> Path:
        d = Path(path)
        d.mkdir(parents=True, exist_ok=True)
        if self.parts is not None:
            self.parts[0].save(d / "local")
            self.parts[1].save(d / "shipped")
        (d / "model.json").write_text(json.dumps(self.card, indent=1, sort_keys=True) + "\n")
        (d / "start_model.txt").write_text(self.start_model)
        if self.prior_model is not None:
            (d / "prior_model.txt").write_text(self.prior_model)
        if self.prior_table is not None:
            self.prior_table.to_csv(
                d / "prior_table.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0}
            )
        if self.motif is not None:
            from craftgrn.tfbs.motifs import write_jaspar

            (d / "motif.jaspar").write_text(write_jaspar([(mid, self.card["tf"], c) for mid, c in self.motif]))
        return d


def load_model(path: str | os.PathLike[str], genome: str | None = None, input: str | None = None) -> TFBSModel:
    """Read a model bundle folder; refuses a genome or input that does not match the card."""
    from craftgrn.tfbs.motifs import read_jaspar

    d = Path(path)
    card = json.loads((d / "model.json").read_text())
    if genome is not None and card["genome"] != genome:
        raise ValueError(f"model {d} is for {card['genome']}, not {genome}")
    if input is not None and _input_key(card["input"]) != input:
        raise ValueError(f"model {d} takes input {card['input']}, not {input}")
    pt = None
    if (d / "prior_table.tsv.gz").exists():
        with gzip.open(d / "prior_table.tsv.gz", "rt") as fh:
            pt = pd.read_csv(fh, sep="\t", dtype=np.int64)
    motif = None
    for name in ("motif.jaspar", "denovo_motif.jaspar"):
        if (d / name).exists():
            motif = [(mid, c) for mid, _, c in read_jaspar((d / name).read_text())]
    prior = (d / "prior_model.txt").read_text() if (d / "prior_model.txt").exists() else None
    parts = (load_model(d / "local"), load_model(d / "shipped")) if card.get("scoring") == "combine" else None
    return TFBSModel(card, (d / "start_model.txt").read_text(), prior, pt, motif, parts)


def _input_key(x: str) -> str:
    return x.replace(" + ", "+")
