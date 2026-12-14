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
# MODEL_URL is the Zenodo record (doi:10.5281/zenodo.25209877). CRAFTGRN_MODEL_URL replaces it ("{file}" is
# filled with the bundle name, otherwise "/<bundle name>" is appended); CRAFTGRN_MODEL_DIR points at a local bundle.
MODEL_URL = "https://zenodo.org/records/25209877/files/{file}?download=1"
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


def alphagenome_lines(genome: str) -> pd.DataFrame:
    """(TF, input) pairs that use AlphaGenome 2 when an API key is given (use = 'default' or 'fallback')."""
    check_genome(genome)
    r = pd.read_csv(shared_path("models", f"alphagenome_{genome}.tsv"), sep="\t", dtype=str, keep_default_na=False)
    for c in CUTOFF_COLUMNS.values():
        r[c] = pd.to_numeric(r[c], errors="coerce")
    return r


def list_models(genome: str, input: str | None = None) -> pd.DataFrame:
    """List the ready-made models.

    Shows, for each transcription factor (TF) and data type, which ready-made CraftGRN model will be used and how it was
    built. Nothing is downloaded.

    Parameters
    ----------
    genome : str
        ``"hg38"`` (human) or ``"mm10"`` (mouse).
    input : str or None, default None
        Show only one data type: ``"ATAC"``, ``"DNase"``, ``"H3K27ac"`` or ``"ATAC+H3K27ac"``. None shows all.

    Returns
    -------
    pandas.DataFrame
        One row per TF and data type. The main columns:

        * tf, input: the TF and the data type;
        * kind: ``"per-TF model"`` (a model trained for this TF) or a ``"fallback"`` (no model; a simple score from
          the TF's DNA motif and the peak signal);
        * tier: how much training data the model had: A = 3 or more cell types, B = 2, C = 1, F = fallback;
        * features: what the model looks at (f_atac / f_k27 = peak signal, f_pwm = known DNA motif, f_dn = motif
          learned from the data);
        * cutoff_p50, cutoff_p60, cutoff_p70: the binding_score cutoffs that :func:`predict_tfbs` uses for
          target_precision 0.5, 0.6 and 0.7. NaN means no cutoff; cutoff_note says why;
        * also scoring, motif_A and motif_K (the motif used on ATAC / DNase and on H3K27ac), motif_flags (notes on the
          motif) and bytes (download size).

    Examples
    --------
    >>> import craftgrn as cg
    >>> models = cg.list_models("hg38", "ATAC")
    >>> list(models.columns[:4])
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
    """Download ready-made models in advance.

    :func:`predict_tfbs` downloads the models it needs by itself, so you rarely need this function. Use it to download
    models before working offline. The first time, all models of a genome are downloaded at once (human about 352 MB,
    mouse about 92 MB) and kept on your computer, so later calls are fast. Each file is checked after download.

    To use model files you downloaded yourself, set the environment variable ``CRAFTGRN_MODEL_DIR`` to their folder.
    The model files are shared under the CC BY 4.0 licence, separately from the package code.

    Parameters
    ----------
    genome : str
        ``"hg38"`` (human) or ``"mm10"`` (mouse).
    tfs : list of str or None, default None
        Which TFs to get, for example ``["CTCF", "FOXA1"]``. None gets all.
    input : str or None, default None
        Only one data type: ``"ATAC"``, ``"DNase"``, ``"H3K27ac"`` or ``"ATAC+H3K27ac"``. None gets all.
    cache : str, os.PathLike or None, default None
        Folder to keep the models in. None uses the folder in the environment variable ``CRAFTGRN_CACHE``, or else
        ``~/.cache/craftgrn``.

    Returns
    -------
    pandas.DataFrame
        The rows of :func:`list_models` for the models downloaded.

    Examples
    --------
    Downloads the hg38 model bundle (about 352 MB) once:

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
    """A model that predicts where one transcription factor (TF) binds.

    You get one from :func:`load_model`, :func:`train_tfbs_model` or :func:`combine_with_pretrained`, and save it with
    :meth:`TFBSModel.save` (R: ``save_model()``). Give it to :func:`predict_tfbs` with ``models={"TF": model}``.

    Attributes
    ----------
    card : dict
        Facts about the model: genome, TF, data type, what it looks at, how it was trained (samples, cell types,
        settings) and its test results.
    start_model : str
        The trained model, as LightGBM text.
    prior_model : str or None
        A second trained model that also uses where the TF bound in public data (for models that use it).
    prior_table : pandas.DataFrame or None
        Where the TF bound in public data: genome bins and the number of experiments with a peak there.
    motif : list of (id, counts) or None
        The DNA motif(s) the model was trained with (one row per position, counts for A, C, G, T).
    parts : (TFBSModel, TFBSModel) or None
        For a model from :func:`combine_with_pretrained`: (your model, ready-made model).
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
        """Save the model to a folder, so you can use it again later.

        Open it again with :func:`load_model`. R ``save_model()`` writes the same folder.

        Parameters
        ----------
        path : str or os.PathLike
            Folder to save to. It is created if needed.

        Returns
        -------
        pathlib.Path
            The folder.

        Examples
        --------
        >>> import tempfile
        >>> import craftgrn as cg
        >>> from craftgrn.core.resources import shared_path
        >>> example_dir = shared_path("example")
        >>> model = cg.load_model(example_dir / "models" / "CTCF_ATAC")
        >>> path = model.save(tempfile.mkdtemp())
        >>> cg.load_model(path).card["tf"]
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
    """Open a saved model.

    Opens a model saved with :meth:`TFBSModel.save` (or R ``save_model()``). Give the opened model to
    :func:`predict_tfbs` with ``models={"TF": model}``.

    Parameters
    ----------
    path : str or os.PathLike
        The model's folder.
    genome : str or None, default None
        Optional check: the genome you expect (``"hg38"`` or ``"mm10"``). Stops with an error if the model was made for
        another genome. None: not checked.
    input : str or None, default None
        Optional check: the data type you expect (``"ATAC"``, ``"DNase"``, ``"H3K27ac"`` or ``"ATAC+H3K27ac"``). None:
        not checked.

    Returns
    -------
    TFBSModel
        The model.

    Examples
    --------
    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> example_dir = shared_path("example")
    >>> model = cg.load_model(example_dir / "models" / "CTCF_ATAC", genome="hg38", input="ATAC")
    >>> model.features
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
    if card.get("source") == "local" and card.get("motif_ids"):
        ids = [m for m, _ in motif or []]
        if set(ids) != set(card["motif_ids"]):
            raise ValueError(
                f"model {d}: motif file does not match the motif the model was trained with "
                f"({', '.join(card['motif_ids'])})"
            )
    prior = (d / "prior_model.txt").read_text() if (d / "prior_model.txt").exists() else None
    parts = (load_model(d / "local"), load_model(d / "shipped")) if card.get("scoring") == "combine" else None
    return TFBSModel(card, (d / "start_model.txt").read_text(), prior, pt, motif, parts)


def _input_key(x: str) -> str:
    return x.replace(" + ", "+")


def load_model_dir(path: str | os.PathLike[str], genome: str) -> dict[str, TFBSModel]:
    """Every model in a folder written by train_tfbs_model(out_dir=...): subfolders with a model.json."""
    d = Path(path)
    if not d.is_dir():
        raise ValueError(f"model folder not found: {d}")
    subs = sorted((x for x in d.iterdir() if (x / "model.json").exists()), key=lambda x: x.name.encode())
    if not subs:
        raise ValueError(f"no models in {d} (no subfolder with a model.json)")
    out: dict[str, TFBSModel] = {}
    for sub in subs:
        m = load_model(sub, genome=genome)
        if str(m.card["tf"]).upper() != sub.name.upper():
            raise ValueError(f"model folder {sub} holds a model for {m.card['tf']}; the folder name must be the TF")
        out[str(m.card["tf"]).upper()] = m
    return out


def check_local_model(m: TFBSModel, tf: str, sr: Any, fasta: Any) -> None:
    """A user's model must fit the sample: same data type(s), and a FASTA when it uses the motif."""
    need = {"f_atac", "f_k27"} & set(m.features)
    have = {f for f, v in (("f_atac", sr.atac), ("f_k27", sr.k27)) if v is not None}
    if not need <= have:
        raise ValueError(
            f"your model for {tf} was trained on {m.card['input']} but sample {sr.sample_id} has {sr.input}; "
            f"train a model on {sr.input} or leave this TF to the ready-made models"
        )
    if {"f_pwm", "f_dn"} & set(m.features) and fasta is None:
        raise ValueError(f"your model for {tf} uses the DNA motif; give the genome FASTA (fasta=...)")
