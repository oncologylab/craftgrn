"""Metadata table: one row per file, validated against shared/metadata_schema.json."""

from __future__ import annotations

import json
import os
from functools import lru_cache
from pathlib import Path
from typing import Any

import pandas as pd

from craftgrn.core.resources import shared_path


@lru_cache(maxsize=1)
def schema() -> dict[str, Any]:
    with open(shared_path("metadata_schema.json")) as fh:
        out: dict[str, Any] = json.load(fh)
    return out


def read_metadata(
    metadata: str | os.PathLike[str] | pd.DataFrame, base_dir: str | os.PathLike[str] | None = None
) -> pd.DataFrame:
    """Read (TSV / CSV path) or take a data frame, validate it and resolve relative paths.

    Relative `path` values are resolved against the metadata file's folder (or `base_dir` for a data frame).
    """
    if isinstance(metadata, pd.DataFrame):
        md = metadata.copy()
        base = Path(base_dir) if base_dir is not None else Path.cwd()
    else:
        p = Path(metadata)
        if not p.exists():
            raise FileNotFoundError(f"metadata file not found: {p}")
        sep = "," if p.suffix.lower() == ".csv" else "\t"
        md = pd.read_csv(p, sep=sep, dtype=str, keep_default_na=False)
        base = p.resolve().parent
    return validate_metadata(md, base)


def validate_metadata(md: pd.DataFrame, base: Path) -> pd.DataFrame:
    sc = schema()["columns"]
    md = md.astype(str).apply(lambda s: s.str.strip())
    missing = [c for c, d in sc.items() if d["required"] and c not in md.columns]
    if missing:
        raise ValueError(f"metadata is missing required column(s): {', '.join(missing)}")
    for c, d in sc.items():
        if c not in md.columns:
            md[c] = d.get("default", "")
        elif "default" in d:
            md[c] = md[c].replace("", d["default"])
    errors = []
    for c, d in sc.items():
        if "values" in d:
            bad = sorted(set(md[c]) - set(d["values"]) - ({""} if not d["required"] else set()))
            if bad:
                errors.append(f"column '{c}': unknown value(s) {bad}; allowed: {d['values']}")
    for c in ("sample_id", "path"):
        if (md[c] == "").any():
            errors.append(f"column '{c}' has empty values (rows {list(md.index[md[c] == ''][:5])})")
    if len(set(md.genome)) > 1:
        errors.append(f"one genome per object, found {sorted(set(md.genome))}")
    labels = set(schema()["module1"]["label_assays"]) | {"model"}
    no_tf = md.assay.isin(labels) & (md.tf == "")
    if no_tf.any():
        errors.append(f"TF and model rows need a 'tf' value (rows {list(md.index[no_tf][:5])})")
    mod = md.assay == "model"
    if (mod & ~md.file_type.isin(("model", ""))).any() or (~mod & (md.file_type == "model")).any():
        errors.append("file_type 'model' goes with assay 'model' (and only there)")
    if errors:
        raise ValueError("invalid metadata:\n  " + "\n  ".join(errors))
    files = md.assay != "model"  # model rows name a model, not a file
    md.loc[files, "path"] = [str(Path(x) if Path(x).is_absolute() else (base / x).resolve()) for x in md.path[files]]
    absent = [x for x in md.path[files] if not Path(x).exists()]
    if absent:
        raise FileNotFoundError(f"{len(absent)} file(s) listed in the metadata do not exist, e.g. {absent[:3]}")
    return md.reset_index(drop=True)
