"""Which motif matrix produced the stored `pwm` column of every training table a shipped model was trained on
(maintainer tool, not shipped).

For every model in the bundle whose features use f_pwm, every training row and every table the model read
(ATAC / DNase -> A, H3K27ac -> K, ATAC + H3K27ac -> A and K), the stored pwm of the first N regions with a finite
value is compared with the package scanner fed each candidate: the TF's HOCOMOCO v13 primary matrix, all its
JASPAR 2024 matrices together (max over matrices) and each JASPAR matrix alone. A candidate matches when
max |stored - rescanned| <= 1e-4.

Usage: python dev/motif_scan.py BUNDLE OUT_DIR [--n 300] [--workers 4] [--genomes hg38,mm10]
Writes OUT_DIR/motif_scan_tables.csv (one line per table) and OUT_DIR/motif_scan_models.csv (one line per model).
"""
from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python" / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

ET = Path("/data/homes/yl814/episcope_test")
ROOTS = {"train": ET / "tfbs_chip_catalogue/training_set/tables",
         "dnase": ET / "tfbs_dnase_input_2026-12-08/ts/tables",
         "fx": ET / "tfbs_flagged_expansion_2026-12-08/rows/tables"}
FASTA = {"hg38": "/data/homes/cy232/genome/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta",
         "mm10": "/data/homes/cy232/genome/mm10_no_alt_analysis_set_ENCODE.fasta"}
UNITS = {"ATAC": ["A"], "DNase": ["A"], "H3K27ac": ["K"], "ATAC + H3K27ac": ["A", "K"]}
TOL = 1e-4

_MO: dict = {}
# extra candidates found by hand (training tables scored with a human ortholog's HOCOMOCO matrix): genome:TF -> ids
EXTRA = {"mm10:ZFP384": ["ZN384.H13CORE.0.PSM.A"]}


def _motifs(g: str):
    if g not in _MO:
        import build_bundle as bb
        _MO[g] = bb.Motifs(g)
    return _MO[g]


def candidates(g: str, tf: str) -> dict[str, list[np.ndarray]]:
    """Candidate name -> list of positions x 4 count matrices."""
    mo, t, out = _motifs(g), tf.upper(), {}
    if t in mo.pr:
        out[f"HOCOMOCO:{mo.pr[t]}"] = [mo.h13[mo.pr[t]].T]
    ids = mo.js.get(t, [])
    if ids:
        out["JASPAR:" + "+".join(ids)] = [mo.pfm[i].T for i in ids]
        if len(ids) > 1:
            out.update({f"JASPAR:{i}": [mo.pfm[i].T] for i in ids})
    for i in EXTRA.get(f"{g}:{t}", []):
        out[f"HOCOMOCO:{i}"] = [mo.h13[i].T]
    return out


def table_dir(g: str, key: str, model_set: str) -> Path | None:
    order = ["dnase", "train"] if model_set.startswith("dnase") else (
        ["fx", "train"] if model_set.startswith("flagged") else ["train", "fx"])
    for r in order:
        d = ROOTS[r] / g / key
        if d.exists():
            return d
    return None


def scan_one(job: tuple) -> dict:
    from craftgrn.core.genome import Fasta
    from craftgrn.tfbs.features import SampleRegions

    g, tf, key, unit, path, n = job
    res = dict(genome=g, tf=tf, key=key, unit=unit, table=path, n_regions=0, match="", best="", best_diff=np.nan)
    if not path or not Path(path).exists():
        res["match"] = "table missing"
        return res
    tb = pd.read_parquet(path, columns=["peak", "pwm"])
    tb = tb[np.isfinite(tb.pwm.to_numpy(np.float64))].head(n)
    reg = tb.peak.str.extract(r"^([^:]+):(\d+)-(\d+)$")
    reg.columns = ["chrom", "start", "end"]
    reg[["start", "end"]] = reg[["start", "end"]].astype(np.int64)
    reg = reg.reset_index(drop=True)
    st = tb.pwm.to_numpy(np.float64)
    res["n_regions"] = len(tb)
    cands = candidates(g, tf)
    if not cands:
        res["match"] = "no candidate matrix"
        return res
    with Fasta(FASTA[g]) as fa:
        sr = SampleRegions("s", unit, reg, None, None, fa, [(reg, np.arange(len(reg)))])
        diffs = {}
        for name, mats in cands.items():
            v = sr.motif_max(name, mats)
            ok = np.isfinite(v) & np.isfinite(st)
            diffs[name] = float(np.abs(v - st)[ok].max()) if ok.any() else np.inf
    best = min(diffs, key=diffs.get)
    res.update(best=best, best_diff=diffs[best],
               match=";".join(k for k, d in diffs.items() if d <= TOL) or "other")
    return res


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("bundle")
    ap.add_argument("out")
    ap.add_argument("--n", type=int, default=300)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--genomes", default="hg38,mm10")
    ap.add_argument("--tfs", default="")
    ap.add_argument("--reuse", default="", help="earlier motif_scan_tables.csv: its tables are not rescanned")
    a = ap.parse_args()
    want = {t.upper() for t in a.tfs.split(",") if t}
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    repo = Path(__file__).resolve().parents[1]
    models, jobs = [], {}
    for g in a.genomes.split(","):
        rg = pd.read_csv(repo / "shared/models" / f"registry_{g}.tsv", sep="\t", keep_default_na=False)
        rg = rg[(rg.kind == "model") & (rg.features + ";" + rg.prior_features).str.contains("f_pwm")]
        if want:
            rg = rg[rg.tf.str.upper().isin(want)]
        for r in rg.itertuples(index=False):
            card = json.loads((Path(a.bundle) / r.archive.replace(".tar.gz", "") / "model.json").read_text())
            inp = card["input"]
            keys = card["training_rows"]
            ex = ET / "tfbs_chip_catalogue/models" / r.model_set / "model_experiments.csv"
            if not keys and ex.exists():  # same fallback as build_bundle.py: rows listed in model_experiments.csv
                e = pd.read_csv(ex, keep_default_na=False, usecols=["genome", "tf", "key"])
                keys = list(dict.fromkeys(e.key[(e.genome == g) & (e.tf == r.tf)]))
            tabs = []
            for k in keys:
                d = table_dir(g, k, r.model_set)
                for u in UNITS[inp]:
                    p = str(d / f"{u}.parquet") if d is not None else ""
                    jobs[(g, r.tf, k, u, p)] = None
                    tabs.append((k, u, p))
            models.append(dict(genome=g, tf=r.tf, input=r.input, model_set=r.model_set, archive=r.archive,
                               n_training_rows=len(keys), tables=tabs))
    print("models", len(models), "tables", len(jobs), flush=True)
    old = {}
    if a.reuse:
        for r in pd.read_csv(a.reuse, keep_default_na=False).to_dict("records"):
            old[(r["genome"], r["tf"], r["key"], r["unit"], r["table"])] = r
    jl = [(g, tf, k, u, p, a.n) for (g, tf, k, u, p) in jobs if (g, tf, k, u, p) not in old]
    print("tables reused", len(jobs) - len(jl), "to scan", len(jl), flush=True)
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(scan_one, jl, chunksize=4))
    res += [old[j] for j in jobs if j in old]
    tdf = pd.DataFrame(res)
    tdf.to_csv(out / "motif_scan_tables.csv", index=False)
    look = {(r.genome, r.tf, r.key, r.unit, r.table): r for r in tdf.itertuples(index=False)}
    rows = []
    for m in models:
        per_unit: dict[str, set] = {}
        bad = []
        for k, u, p in m["tables"]:
            r = look[(m["genome"], m["tf"], k, u, p)]
            if r.match in ("other", "table missing", "no candidate matrix"):
                bad.append(f"{k}/{u}:{r.match}")
                continue
            # a table may match several candidates (e.g. one JASPAR matrix = the JASPAR set); keep the set
            per_unit.setdefault(u, []).append(frozenset(r.match.split(";")))
        motif = {}
        mixed = []
        for u, sets in per_unit.items():
            common = frozenset.intersection(*sets)
            if common:
                motif[u] = sorted(common, key=lambda x: (not x.startswith("HOCOMOCO"), len(x)))[0]
            else:
                mixed.append(u)
                motif[u] = "mixed:" + "|".join(sorted({sorted(s)[0] for s in sets}))
        rows.append(dict({k: v for k, v in m.items() if k != "tables"},
                         motif_A=motif.get("A", ""), motif_K=motif.get("K", ""),
                         mixed_units=";".join(mixed), unresolved_tables=";".join(bad)))
    mdf = pd.DataFrame(rows)
    mdf.to_csv(out / "motif_scan_models.csv", index=False)
    print(tdf.groupby(["genome", "unit"]).match.apply(lambda s: s.str.split(":").str[0].value_counts()).to_string())
    print("models with mixed units", int((mdf.mixed_units != "").sum()), "with unresolved tables",
          int((mdf.unresolved_tables != "").sum()))


if __name__ == "__main__":
    main()
