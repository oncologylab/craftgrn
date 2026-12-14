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

# Models ship as one uncompressed tar per genome holding the per-model .tar.gz archives (shared/models/bundles.tsv).
# MODEL_URL is the Zenodo record (doi:10.5281/zenodo.25076872). CRAFTGRN_MODEL_URL replaces it ("{file}" is
# filled with the bundle name, otherwise "/<bundle name>" is appended); CRAFTGRN_MODEL_DIR points at a local bundle.
MODEL_URL = "https://zenodo.org/records/25076872/files/{file}?download=1"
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
    """List the shipped per-TF models and fallbacks.

    One line per TF and input: model kind, training data tier, scoring, features, motif matrices, binding_call
    cutoffs and download size. motif_A / motif_K name the matrices scored on the ATAC or DNase part and on the
    H3K27ac part ("HOCOMOCO:<id>", "JASPAR:<id>+<id>" or "de novo"); motif_flags lists models whose training tables
    were scored with more than one matrix set. cutoff_p50 / cutoff_p60 / cutoff_p70 are the binding_call cutoffs for
    target precision 0.5 / 0.6 / 0.7 (NaN: no calibrated cutoff; cutoff_note says why).

    Parameters
    ----------
    genome : str
        ``"hg38"`` or ``"mm10"``.
    input : str or None, default None
        Optional input filter: ``"ATAC"``, ``"DNase"``, ``"H3K27ac"`` or ``"ATAC+H3K27ac"``.

    Returns
    -------
    pandas.DataFrame
        Columns tf, input, kind, tier, scoring, features, motif_A, motif_K, motif_flags, cutoff_p50, cutoff_p60,
        cutoff_p70, cutoff_note, bytes.

    Examples
    --------
    >>> import craftgrn as cg
    >>> m = cg.list_models("hg38", "ATAC")
    >>> list(m.columns[:4])
    ['tf', 'input', 'kind', 'tier']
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
    """Folder of one model: a local bundle (`model_dir` / CRAFTGRN_MODEL_DIR) or the cache, fetching when absent.

    Without a local bundle the genome's model bundle is downloaded once, when a model of that genome is first
    needed, checked against its SHA-256 and kept in the cache; each model is unpacked from it on first use and
    checked against its own SHA-256."""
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
    bundle = fetch_bundle(entry.archive.split("/")[0], c)
    with tempfile.NamedTemporaryFile(dir=c, suffix=".tar.gz", delete=False) as tmp, tarfile.open(bundle) as tf:
        try:
            fh = tf.extractfile(entry.archive)
        except KeyError:
            fh = None
        if fh is None:
            raise RuntimeError(f"model {entry.archive} is missing from {bundle}")
        shutil.copyfileobj(fh, tmp)
    try:
        return _unpack(Path(tmp.name), entry, c)
    finally:
        Path(tmp.name).unlink(missing_ok=True)


def bundles() -> pd.DataFrame:
    """Model bundles of this release (one per genome): file, genome, sha256, bytes."""
    b = pd.read_csv(shared_path("models", "bundles.tsv"), sep="\t", dtype=str, keep_default_na=False)
    b["bytes"] = b["bytes"].astype(np.int64)
    return b


def bundle_url(name: str) -> str:
    base = os.environ.get("CRAFTGRN_MODEL_URL", MODEL_URL)
    return base.replace("{file}", name) if "{file}" in base else f"{base.rstrip('/')}/{name}"


def fetch_bundle(genome: str, cache: str | os.PathLike[str] | None = None) -> Path:
    """The genome's model bundle in the cache, verified; downloaded when absent, resuming a partial download.

    A bundle that fails its SHA-256 check is deleted (never kept or unpacked) and an error says how to retry."""
    b = bundles()
    row = b[b.genome == genome]
    if row.empty:
        raise RuntimeError(f"no model bundle is listed for genome {genome}")
    name, want = row.file.iloc[0], row.sha256.iloc[0]
    dst = cache_dir(cache) / "bundles" / name
    if dst.exists():
        return dst
    src = bundle_url(name)
    dst.parent.mkdir(parents=True, exist_ok=True)
    part = dst.with_name(name + ".part")
    have = part.stat().st_size if part.exists() else 0
    req = urllib.request.Request(src, headers={"Range": f"bytes={have}-"} if have else {})
    with urllib.request.urlopen(req, timeout=120) as resp:
        resumed = have > 0 and getattr(resp, "status", None) == 206
        with open(part, "ab" if resumed else "wb") as fh:
            shutil.copyfileobj(resp, fh, 1 << 20)
    got = _sha256(part)
    if got != want:
        part.unlink(missing_ok=True)
        raise RuntimeError(
            f"checksum mismatch for model bundle {name} (downloaded from {src}): expected {want}, got {got}. "
            "The download was deleted; run the call again to retry, or download the bundle yourself, unpack it and "
            "set CRAFTGRN_MODEL_DIR to that folder"
        )
    os.replace(part, dst)
    return dst


def _unpack(tgz: Path, entry: pd.Series, cache: Path) -> Path:
    got = _sha256(tgz)
    if got != entry.sha256:
        raise RuntimeError(f"checksum mismatch for {entry.archive}: expected {entry.sha256}, got {got}")
    d = _model_dir(entry, cache)
    d.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tgz) as tf, tempfile.TemporaryDirectory(dir=d.parent) as tmp:
        if any(n.startswith(("/", "..")) or "/../" in n for n in tf.getnames()):
            raise RuntimeError(f"unsafe path in {tgz}")
        tf.extractall(tmp, filter="data")
        # the finished folder moves into place in one step: an interrupted unpack never leaves a partial model
        if not (d / "model.json").exists():
            shutil.rmtree(d, ignore_errors=True)
            os.replace(Path(tmp) / d.name, d)
    return d


def download_models(
    genome: str, tfs: list[str] | None = None, input: str | None = None, cache: str | os.PathLike[str] | None = None
) -> pd.DataFrame:
    """Download (and verify) shipped model archives into the cache.

    The first model of a genome downloads that genome's bundle once (hg38 about 354 MB, mm10 about 91 MB; exact
    sizes in `bundles()`); it stays in the cache and every model is unpacked from it and checked by SHA-256.
    The model files are licensed separately from the package code: models CC BY 4.0. Set ``CRAFTGRN_MODEL_DIR`` to
    use a local copy of the model bundle instead.

    Parameters
    ----------
    genome : str
        ``"hg38"`` or ``"mm10"``.
    tfs : list of str or None, default None
        TF symbols (None: all).
    input : str or None, default None
        ``"ATAC"``, ``"DNase"``, ``"H3K27ac"`` or ``"ATAC+H3K27ac"`` (None: all inputs).
    cache : str, os.PathLike or None, default None
        Cache folder (None: ``CRAFTGRN_CACHE`` or the user cache folder ``~/.cache/craftgrn``).

    Returns
    -------
    pandas.DataFrame
        The registry lines fetched.

    Examples
    --------
    >>> import craftgrn as cg
    >>> cg.download_models("hg38", tfs=["CTCF", "FOXA1"], input="ATAC")  # doctest: +SKIP
    """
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
    """A per-TF model bundle: card (model.json), LightGBM model text(s), TF prior table, optional motif.

    Returned by :func:`load_model`, :func:`train_tfbs_model` and :func:`combine_with_pretrained`; written with
    :meth:`TFBSModel.save` (R: ``save_model()``).

    Attributes
    ----------
    card : dict
        Model card (genome, tf, input, features, scoring, training rows / cell types, parameters, held-out metrics).
    start_model : str
        LightGBM text model.
    prior_model : str or None
        LightGBM text model of the TF-prior arm (prior / blend scoring).
    prior_table : pandas.DataFrame or None
        TF prior table (bin, n_experiments).
    motif : list of (id, counts) or None
        Motif matrices the model was trained with (positions x 4 counts, A C G T).
    parts : (TFBSModel, TFBSModel) or None
        (local, shipped) for a model from :func:`combine_with_pretrained`.
    """

    card: dict[str, Any]
    start_model: str
    prior_model: str | None = None
    prior_table: pd.DataFrame | None = field(default=None, repr=False)
    motif: list[tuple[str, np.ndarray]] | None = field(default=None, repr=False)
    parts: tuple[TFBSModel, TFBSModel] | None = field(default=None, repr=False)  # (local, shipped) when combined

    @property
    def features(self) -> list[str]:
        """Feature names of the start model."""
        return list(self.card["features"])

    def save(self, path: str | os.PathLike[str]) -> Path:
        """Write the model bundle folder (model.json, start_model.txt and, where used, prior_model.txt,
        prior_table.tsv.gz, motif.jaspar, local/ and shipped/); same layout as R ``save_model()``.

        Parameters
        ----------
        path : str or os.PathLike
            Model folder (created if needed).

        Returns
        -------
        pathlib.Path
            The folder.

        Examples
        --------
        >>> import tempfile
        >>> import pandas as pd
        >>> import craftgrn as cg
        >>> from craftgrn.core.resources import shared_path
        >>> ex = shared_path("example")
        >>> md = pd.read_csv(ex / "metadata.tsv", sep="\\t", dtype=str, keep_default_na=False)
        >>> md.loc[(md.assay == "TF_ChIP") & (md.sample_id == "A"), "role"] = "training_label"
        >>> obj = cg.create_craftgrn_object(md, tempfile.mkdtemp(), base_dir=ex)
        >>> params = dict(num_leaves=7, learning_rate=0.1, n_estimators=20)
        >>> cfg = cg.TrainingConfig(default_params=params, use_motif=False)
        >>> m = cg.train_tfbs_model(obj, "CTCF", config=cfg, input="ATAC", evaluate=False)
        >>> d = m.save(tempfile.mkdtemp())
        >>> cg.load_model(d, genome="hg38", input="ATAC").card["tf"]
        'CTCF'
        """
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
    """Read a model bundle folder; refuses a genome or input that does not match the card.

    Parameters
    ----------
    path : str or os.PathLike
        Model folder (written by :meth:`TFBSModel.save`, R ``save_model()``, or unpacked from the model bundle).
    genome : str or None, default None
        Expected genome (``"hg38"`` / ``"mm10"``); None: not checked.
    input : str or None, default None
        Expected input (``"ATAC"``, ``"DNase"``, ``"H3K27ac"``, ``"ATAC+H3K27ac"``); None: not checked.

    Returns
    -------
    TFBSModel

    Examples
    --------
    >>> import tempfile
    >>> import pandas as pd
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> ex = shared_path("example")
    >>> md = pd.read_csv(ex / "metadata.tsv", sep="\\t", dtype=str, keep_default_na=False)
    >>> md.loc[(md.assay == "TF_ChIP") & (md.sample_id == "A"), "role"] = "training_label"
    >>> obj = cg.create_craftgrn_object(md, tempfile.mkdtemp(), base_dir=ex)
    >>> params = dict(num_leaves=7, learning_rate=0.1, n_estimators=20)
    >>> cfg = cg.TrainingConfig(default_params=params, use_motif=False)
    >>> m = cg.train_tfbs_model(obj, "CTCF", config=cfg, input="ATAC", evaluate=False)
    >>> m2 = cg.load_model(m.save(tempfile.mkdtemp()), genome="hg38", input="ATAC")
    >>> m2.features
    ['f_atac']
    """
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
