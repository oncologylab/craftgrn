"""R vs Python parity: same metadata -> local model (text), predictions, evaluation, export. Maintainer tool.

usage: python dev/parity_r_py.py --fasta GENOME.fa --rlib RLIB --out DIR [--model-dir BUNDLE] [--tfs CTCF,...]
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

import craftgrn as cg

R_SCRIPT = r"""
suppressMessages(library(craftgrn))
a <- commandArgs(TRUE); out <- a[1]; md <- a[2]; tfs <- strsplit(a[3], ",")[[1]]; mdir <- a[4]
cfg <- training_config(grid = list(list(num_leaves = 7, learning_rate = 0.1, n_estimators = 50),
                                   list(num_leaves = 15, learning_rate = 0.05, n_estimators = 100)))
o <- create_craftgrn_object(md, file.path(out, "r_project"))
m <- train_tfbs_model(o, "CTCF", cfg)
save_model(m, file.path(out, "r_model"))
o <- predict_tfbs(o, tfs = "CTCF", models = list(CTCF = m), verbose = FALSE)
write.table(o$tfbs, file.path(out, "r_local_pred.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (nzchar(mdir)) {
  o2 <- predict_tfbs(o, tfs = tfs, model_dir = mdir, verbose = FALSE)
  write.table(o2$tfbs, file.path(out, "r_shipped_pred.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
export_tfbs(o, file.path(out, "r_export"))
"""


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--rlib", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--model-dir", default="")
    ap.add_argument("--tfs", default="CTCF")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ex = Path(__file__).resolve().parents[1] / "shared" / "example"
    md = pd.read_csv(ex / "metadata.tsv", sep="\t", dtype=str, keep_default_na=False)
    md["path"] = [str(ex / p) for p in md.path]
    md.loc[md.assay == "TF_ChIP", "role"] = "training_label"
    md.loc[len(md)] = ["ref", "", "", "", "hg38", "reference", "", "fasta", a.fasta, "input"]
    mdf = out / "metadata.tsv"
    md.to_csv(mdf, sep="\t", index=False)
    cfg = cg.TrainingConfig(
        grid=[
            dict(num_leaves=7, learning_rate=0.1, n_estimators=50),
            dict(num_leaves=15, learning_rate=0.05, n_estimators=100),
        ]
    )
    o = cg.create_craftgrn_object(mdf, out / "py_project")
    m = cg.train_tfbs_model(o, "CTCF", cfg)
    m.save(out / "py_model")
    o = cg.predict_tfbs(o, ["CTCF"], models={"CTCF": m}, verbose=False)
    o.tfbs.to_csv(out / "py_local_pred.tsv", sep="\t", index=False)
    cg.export_tfbs(o, out / "py_export")  # local predictions, as in R (predict_tfbs replaces o.tfbs in place)
    tfs = a.tfs.split(",")
    if a.model_dir:
        o2 = cg.predict_tfbs(o, tfs, model_dir=a.model_dir, verbose=False)
        o2.tfbs.to_csv(out / "py_shipped_pred.tsv", sep="\t", index=False)
    (out / "parity.R").write_text(R_SCRIPT)
    env = dict(os.environ, R_LIBS=a.rlib + ":" + os.environ.get("R_LIBS", ""))
    subprocess.run(["Rscript", str(out / "parity.R"), str(out), str(mdf), a.tfs, a.model_dir], check=True, env=env)
    res = {}
    pm, rm = (out / "py_model" / "start_model.txt").read_text(), (out / "r_model" / "start_model.txt").read_text()
    strip = lambda t: "\n".join(x for x in t.splitlines() if not x.startswith("[num_threads"))  # noqa: E731
    res["model_text_identical"] = strip(pm.split("parameters:")[0]) == strip(rm.split("parameters:")[0])
    pc = json.loads((out / "py_model" / "model.json").read_text())
    rc = json.loads((out / "r_model" / "model.json").read_text())
    res["params_identical"] = pc["params"] == {k: rc["params"][k] for k in pc["params"]}
    res["inner_cv_auroc"] = [pc["inner_cv_auroc"], rc["inner_cv_auroc"]]
    res["held_out_max_diff"] = max(
        abs(p[k] - r[k])
        for p, r in zip(pc["held_out"], rc["held_out"])
        for k in ("tf_specific_auroc", "tf_specific_auprc", "auroc_all_regions", "auprc_all_regions")
    )
    for kind in ("local", "shipped"):
        fp, fr = out / f"py_{kind}_pred.tsv", out / f"r_{kind}_pred.tsv"
        if not fp.exists():
            continue
        p = pd.read_csv(fp, sep="\t", keep_default_na=False)
        r = pd.read_csv(fr, sep="\t", keep_default_na=False)
        key = ["sample_id", "tf", "chrom", "start", "end"]
        j = p.merge(r, on=key, suffixes=("_py", "_r"), how="outer", indicator=True)
        res[f"{kind}_rows"] = [len(p), len(r), int((j._merge == "both").sum())]
        res[f"{kind}_max_abs_diff"] = float(np.nanmax(np.abs(j.binding_score_py - j.binding_score_r)))
        res[f"{kind}_labels_equal"] = bool((j.model_py == j.model_r).all())
    pe = sorted((out / "py_export").glob("*.narrowPeak"))
    res["export_files_identical"] = all(
        f.read_text() == (out / "r_export" / f.name).read_text() for f in pe
    ) and len(pe) == len(list((out / "r_export").glob("*.narrowPeak")))
    print(json.dumps(res, indent=1))
    (out / "parity_result.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
