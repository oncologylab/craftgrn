"""R vs Python parity: same training table -> stored models (text), predictions, auto pick, list, export. Maintainer tool.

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
Sys.setenv(CRAFTGRN_MODEL_STORE = file.path(out, "r_store"))
cfg <- training_config(grid = list(list(num_leaves = 7, learning_rate = 0.1, n_estimators = 50),
                                   list(num_leaves = 15, learning_rate = 0.05, n_estimators = 100)))
s <- train_local_tfbs_model(md, c("GATA1", "TAL1"), "parity", config = cfg, overwrite = TRUE)
write.table(s, file.path(out, "r_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
o <- create_craftgrn_object(md, file.path(out, "r_project"))
o <- predict_tfbs(o, tfs = c("GATA1", "TAL1"), models = c(GATA1 = "GATA1_parity", TAL1 = "TAL1_parity"),
                  verbose = FALSE)
write.table(o$tfbs, file.path(out, "r_local_pred.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
export_tfbs(o, file.path(out, "r_export"))
o2 <- predict_tfbs(o, tfs = tfs, model_dir = if (nzchar(mdir)) mdir else NULL, verbose = FALSE)
write.table(o2$tfbs, file.path(out, "r_shipped_pred.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
l <- list_tfbs_models("hg38", tfs = c(tfs, "GATA1", "TAL1"))
write.table(l, file.path(out, "r_list.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
"""


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--rlib", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--model-dir", default="")
    ap.add_argument("--tfs", default="CTCF,GATA1,TAL1")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ex = Path(__file__).resolve().parents[1] / "shared" / "example"
    # GATA1: trained on sample A, sample B held out (evaluation rows, so the auto pick tests every model on them)
    md = pd.read_csv(ex / "metadata_training.tsv", sep="\t", dtype=str, keep_default_na=False)
    md["path"] = [str(ex / p) for p in md.path]
    md.loc[(md.tf == "GATA1") & (md.sample_id == "B"), "role"] = "evaluation"
    md.loc[len(md)] = ["ref", "", "", "", "hg38", "reference", "", "fasta", a.fasta, "input"]
    mdf = out / "metadata.tsv"
    md.to_csv(mdf, sep="\t", index=False)
    os.environ["CRAFTGRN_MODEL_STORE"] = str(out / "py_store")
    cfg = cg.TrainingConfig(
        grid=[
            dict(num_leaves=7, learning_rate=0.1, n_estimators=50),
            dict(num_leaves=15, learning_rate=0.05, n_estimators=100),
        ]
    )
    s = cg.train_local_tfbs_model(mdf, ["GATA1", "TAL1"], "parity", config=cfg, overwrite=True)
    s.to_csv(out / "py_summary.tsv", sep="\t", index=False)
    o = cg.create_craftgrn_object(mdf, out / "py_project")
    o = cg.predict_tfbs(
        o, ["GATA1", "TAL1"], models={"GATA1": "GATA1_parity", "TAL1": "TAL1_parity"}, verbose=False
    )
    o.tfbs.to_csv(out / "py_local_pred.tsv", sep="\t", index=False)
    cg.export_tfbs(o, out / "py_export")
    tfs = a.tfs.split(",")
    # ready-made models from --model-dir or the cache (downloaded when absent); auto pick on the evaluation rows
    o2 = cg.predict_tfbs(o, tfs, model_dir=a.model_dir or None, verbose=False)
    o2.tfbs.to_csv(out / "py_shipped_pred.tsv", sep="\t", index=False)
    cg.list_tfbs_models("hg38", tfs=[*tfs, "GATA1", "TAL1"]).to_csv(out / "py_list.tsv", sep="\t", index=False)
    (out / "parity.R").write_text(R_SCRIPT)
    env = dict(os.environ, R_LIBS=a.rlib + ":" + os.environ.get("R_LIBS", ""))
    subprocess.run(["Rscript", str(out / "parity.R"), str(out), str(mdf), a.tfs, a.model_dir], check=True, env=env)
    res = {}
    strip = lambda t: "\n".join(x for x in t.splitlines() if not x.startswith("[num_threads"))  # noqa: E731
    for tf in ("GATA1", "TAL1"):
        pd_, rd = out / "py_store" / "hg38" / f"{tf}_parity", out / "r_store" / "hg38" / f"{tf}_parity"
        pm, rm = (pd_ / "start_model.txt").read_text(), (rd / "start_model.txt").read_text()
        res[f"{tf}_model_text_identical"] = strip(pm.split("parameters:")[0]) == strip(rm.split("parameters:")[0])
        pc = json.loads((pd_ / "model.json").read_text())
        rc = json.loads((rd / "model.json").read_text())
        res[f"{tf}_params_identical"] = pc["params"] == {k: rc["params"][k] for k in pc["params"]}
        res[f"{tf}_held_out_auprc"] = [pc.get("held_out_auprc"), rc.get("held_out_auprc")]
        res[f"{tf}_held_out_max_diff"] = max(
            (
                abs(p[k] - r[k])
                for p, r in zip(pc["held_out"], rc["held_out"])
                for k in ("tf_specific_auroc", "tf_specific_auprc", "auroc_all_regions", "auprc_all_regions")
            ),
            default=0.0,
        )
    ps = pd.read_csv(out / "py_summary.tsv", sep="\t", keep_default_na=False, dtype=str)
    rs = pd.read_csv(out / "r_summary.tsv", sep="\t", keep_default_na=False, dtype=str)
    res["summary_columns_identical"] = list(ps.columns) == list(rs.columns)
    res["summary_status_identical"] = ps[["tf", "model", "status"]].equals(rs[["tf", "model", "status"]])
    pl = pd.read_csv(out / "py_list.tsv", sep="\t", keep_default_na=False, dtype=str)
    rl = pd.read_csv(out / "r_list.tsv", sep="\t", keep_default_na=False, dtype=str)
    cols = ["tf", "input", "model", "auto_pick"]
    res["list_identical"] = list(pl.columns) == list(rl.columns) and pl[cols].equals(
        rl[cols].replace({"TRUE": "True", "FALSE": "False"})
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
        res[f"{kind}_source_equal"] = bool((j.source_py == j.source_r).all() and (j.chosen_by_py == j.chosen_by_r).all())
        res[f"{kind}_auto_pick"] = sorted(set(zip(j.tf, j.input_py, j.source_py)))
    pe = sorted((out / "py_export").glob("*.narrowPeak"))
    res["export_files_identical"] = all(
        f.read_text() == (out / "r_export" / f.name).read_text() for f in pe
    ) and len(pe) == len(list((out / "r_export").glob("*.narrowPeak")))
    print(json.dumps(res, indent=1))
    (out / "parity_result.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
