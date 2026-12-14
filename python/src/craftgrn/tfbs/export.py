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
    """Write TFBS predictions as BED / narrowPeak files.

    One file per sample and TF, ``<sample>.<tf>.<bed|narrowPeak>``: name = binding_call (``.`` without a cutoff),
    score = within-file percentile x 1000, narrowPeak signalValue = binding_score; plus ``tfbs_export.json``.

    Parameters
    ----------
    obj : CraftGRN
        Object with predictions from :func:`predict_tfbs`.
    path : str or os.PathLike
        Output folder.
    format : str, default "narrowPeak"
        ``"narrowPeak"`` or ``"bed"``.
    bound_only : bool, default False
        Write only regions called bound.

    Returns
    -------
    list of pathlib.Path
        The written files.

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
    >>> obj = cg.predict_tfbs(obj, tfs=["CTCF"], models={"CTCF": m}, verbose=False)
    >>> [f.name for f in cg.export_tfbs(obj, tempfile.mkdtemp())]
    ['A.CTCF.narrowPeak', 'B.CTCF.narrowPeak']
    """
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
