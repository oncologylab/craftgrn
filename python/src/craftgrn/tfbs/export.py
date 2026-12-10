"""export_tfbs(): write predictions as BED / narrowPeak files (one per sample and TF) plus a metadata JSON."""

from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from craftgrn import __version__
from craftgrn.core.object import CraftGRN


def export_tfbs(
    obj: CraftGRN, path: str | os.PathLike[str], format: str = "narrowPeak", bound_only: bool = False
) -> list[Path]:
    """One file per sample and TF: <sample>.<tf>.<bed|narrowPeak>, score = binding_score; plus tfbs_export.json."""
    if obj.tfbs is None:
        raise ValueError("no predictions: run predict_tfbs() first")
    if format not in ("bed", "narrowPeak"):
        raise ValueError("format must be 'bed' or 'narrowPeak'")
    out = Path(path)
    out.mkdir(parents=True, exist_ok=True)
    files = []
    for (sid, tf), d in obj.tfbs.groupby(["sample_id", "tf"], sort=True):
        if bound_only:
            d = d[d.binding_call == "bound"]
        d = d.sort_values(["chrom", "start", "end"], kind="stable")
        s = d.binding_score.to_numpy(np.float64)
        score: np.ndarray | list[int] = (
            np.clip(np.round(1000 * pd.Series(s).rank(pct=True).to_numpy()), 0, 1000).astype(int) if len(s) else []
        )
        name = d.binding_call.astype("string").fillna(".").to_numpy()
        t = pd.DataFrame(
            {"chrom": d.chrom, "start": d.start, "end": d.end, "name": name, "score": score, "strand": "."}
        )
        if format == "narrowPeak":
            t["signalValue"], t["pValue"], t["qValue"], t["peak"] = s, -1, -1, -1
        f = out / f"{sid}.{tf}.{format}"
        t.to_csv(f, sep="\t", header=False, index=False, float_format="%.6g")
        files.append(f)
    meta = dict(
        craftgrn_version=__version__,
        genome=obj.genome,
        format=format,
        bound_only=bound_only,
        columns="signalValue (narrowPeak) = binding_score; score = within-file percentile x 1000; "
        "name = binding_call ('.' when no cutoff)",
        files=[f.name for f in files],
        models=sorted(obj.tfbs.model.unique().tolist()),
    )
    (out / "tfbs_export.json").write_text(json.dumps(meta, indent=1) + "\n")
    return files
