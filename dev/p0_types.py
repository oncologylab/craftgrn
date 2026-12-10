"""P0 parity of the other model types: DNase, merged ATAC + H3K27ac, de novo motif and partial input.

Package pipeline (raw peak files -> regions -> features -> bundled model, served as resolve() serves it) vs
reference features built from the episcope training tables (stored regions, signal and PWM; merged regions via the
Step 1 build_M recipe; de novo PWM via the L2 scanner and the model's own pfm json) scored with the ORIGINAL episcope
model files. Maintainer tool (not shipped).

usage: python dev/p0_types.py BUNDLE_DIR OUT.json
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python/src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from craftgrn.core.genome import Fasta  # noqa: E402
from craftgrn.tfbs.features import pct, sample_regions  # noqa: E402
from craftgrn.tfbs.predict import resolve, score_model  # noqa: E402
from craftgrn.tfbs.regions import region_ids  # noqa: E402
from craftgrn.tfbs.registry import fetch_model, load_model  # noqa: E402
from p0_models import FASTA, MODELS, TS, find_bed, ref_prior  # noqa: E402

ET = Path("/data/homes/yl814/episcope_test")
DTS = ET / "tfbs_dnase_input_2026-12-08/ts"
BENCH = Path("/data/homes/yl814/package/episcope/dev/benchmark")
L2 = ET / "tfbs_nomotif_prior_2026-11-27/coverage_levers_20261129/L2_denovo/scripts/l2_denovo.py"


def _load(name: str, path: Path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def s1():
    return _load("s1_model_selection", BENCH / "01_tfbs_step1_model_selection.py")


def l2():
    return _load("l2_denovo_ref", L2)


def ref_table(g: str, key: str, unit: str, dnase: bool = False) -> pd.DataFrame:
    """Stored region table of a row: unit A / K (columns peak, atac | k27, pwm) or M (build_M of A and K)."""
    root = (DTS if dnase else TS) / "tables" / g / key
    if unit in ("A", "K"):
        return pd.read_parquet(root / f"{unit}.parquet")
    m, _, _ = s1().build_M(pd.read_parquet(root / "A.parquet"), pd.read_parquet(root / "K.parquet"))
    return m


def ref_denovo(g: str, peaks: np.ndarray, pfm_json: Path) -> np.ndarray:
    """L2 recipe: log-odds of the model's pfm counts, max over the whole region (both strands)."""
    L = l2()
    lo = L._lo(json.loads(pfm_json.read_text())["pfm_counts"])
    codes, off = L.full_seq(g, list(peaks))
    return L.FS().scan_fast(codes, off, lo).astype(np.float64)


def ref_score(mp: Path, card: dict, feats: dict[str, np.ndarray]) -> np.ndarray:
    def X(names):
        return np.column_stack([feats[f] for f in names])

    if mp.is_dir():
        sm = lgb.Booster(model_file=str(mp / "start_model.txt"))
        pm = lgb.Booster(model_file=str(mp / "prior_model.txt"))
        s0, s1_ = sm.predict(X(card["features"])), pm.predict(X(card["prior_features"]))
        return s1_ if card["scoring"] == "prior" else 0.5 * pct(s0) + 0.5 * pct(s1_)
    return lgb.Booster(model_file=str(mp)).predict(X(card["features"]))


def case(bundle: Path, kind: str, g: str, key: str, tf: str, sample_input: str) -> dict:
    """kind: dnase | merged | denovo | partial. sample_input: the input the sample provides."""
    dn = kind == "dnase"
    if dn:
        r = pd.read_csv(DTS / "rows.csv", keep_default_na=False).set_index("key").loc[key]
        loc = DTS.parent / "dnase_files" / g / f"{r.dnase_id}.bed.gz"  # dn_build.dnase_path()
        files = [("DNase", str(loc if loc.exists() else Path(r.dnase_path)))]
    else:
        r = pd.read_csv(TS / "rows.csv", keep_default_na=False, low_memory=False).set_index("key").loc[key]
        files = []
        if sample_input in ("ATAC", "ATAC+H3K27ac"):
            files += [("ATAC", str(find_bed(s))) for s in r.atac_srx.split(";") if s]
        if sample_input in ("H3K27ac", "ATAC+H3K27ac"):
            files += [("H3K27ac", str(find_bed(s))) for s in r.k27_srx.split(";") if s]
    md = pd.DataFrame([dict(sample_id="s", condition="", cell_type="", replicate="", genome=g, assay=a, tf="",
                            file_type="narrowPeak", path=p, role="input") for a, p in files])
    with Fasta(FASTA[g]) as fa:
        sr = sample_regions(md, "s", g, fa, input=sample_input)
        line, how = resolve(g, tf, sample_input)
        m = load_model(fetch_model(line, None, bundle), genome=g)
        s_pkg = score_model(m, sr, how)
    pkg = pd.DataFrame(dict(peak=region_ids(sr.regions), score=s_pkg))
    unit = {"ATAC": "A", "DNase": "A", "H3K27ac": "K", "ATAC+H3K27ac": "M"}[sample_input]
    t = ref_table(g, key, unit, dn)
    peaks = t.peak.astype(str).to_numpy()
    pk = pd.read_csv(MODELS / "models/picks.csv", keep_default_na=False, low_memory=False)
    pr = pk[(pk.genome == g) & (pk.tf == line.tf) & (pk.input.str.replace(" ", "") == line.input)].iloc[0]
    mp = MODELS / pr.model_path
    card = m.card
    pa = pct(t.atac.to_numpy(np.float64)) if "atac" in t else None
    pkk = pct(t.k27.to_numpy(np.float64)) if "k27" in t else None
    feats: dict[str, np.ndarray] = {}
    variants = {}
    if how == "partial":
        two = {"f_atac", "f_k27"} <= set(card["features"])
        if two:  # missing mark = 0 (package) and NaN (comparison)
            have = pa if pa is not None else pkk
            feats = {"f_atac": pa if pa is not None else np.zeros(len(t)),
                     "f_k27": pkk if pkk is not None else np.zeros(len(t))}
            variants["missing_nan"] = {"f_atac": pa if pa is not None else np.full(len(t), np.nan),
                                       "f_k27": pkk if pkk is not None else np.full(len(t), np.nan)}
            _ = have
        else:  # single-mark model reads the other mark's percentile
            feats = {"f_atac": pkk if pa is None else pa, "f_k27": pa if pkk is None else pkk}
    else:
        feats = {"f_atac": pa if pa is not None else pkk, "f_k27": pkk if pkk is not None else pa}
    if "pwm" in t:
        feats["f_pwm"] = pct(np.nan_to_num(t.pwm.to_numpy(np.float64), nan=-np.inf))
    if "f_dn" in card["features"] + card.get("prior_features", []):
        pj = mp.with_name(mp.stem + ".denovo_pfm.json")
        feats["f_dn"] = pct(np.nan_to_num(ref_denovo(g, peaks, pj), nan=-np.inf))
    if mp.is_dir() and (mp / "prior_table.parquet").exists():
        feats["f_prior"] = ref_prior(peaks, pd.read_parquet(mp / "prior_table.parquet"), int(card["prior_experiments"]))
    for v in variants.values():
        for f in ("f_pwm", "f_dn", "f_prior"):
            if f in feats:
                v[f] = feats[f]
    ref = ref_score(mp, card, feats)
    j = pkg.merge(pd.DataFrame(dict(peak=peaks, ref=ref)), on="peak", how="outer", indicator=True)
    both = j[j._merge == "both"]
    out = dict(kind=kind, genome=g, key=key, tf=tf, sample_input=sample_input, served_line=f"{line.input} {line.scoring}",
               served_as=how, model=str(line.archive), model_file=str(pr.model_path), features=card["features"],
               motif_used=card.get("motif_used", {}), motif_flags=card.get("motif_flags", []),
               regions_pkg=len(pkg), regions_stored=len(t), regions_both=len(both),
               score_max_abs_diff=float(np.abs(both.score - both.ref).max()),
               score_identical=bool(np.array_equal(both.score.to_numpy(), both.ref.to_numpy())))
    for name, v in variants.items():
        rv = pd.Series(ref_score(mp, card, v), index=peaks).reindex(both.peak).to_numpy()
        out[f"ref_{name}_max_abs_diff_vs_zero"] = float(np.abs(rv - both.ref.to_numpy()).max())
    return out


CASES = [
    ("dnase", "hg38", "DN_hg38__gm12878__ARID3A__ENCSR725LYT", "ARID3A", "DNase"),
    ("dnase", "hg38", "DN_hg38__gm12878__ATF2__ENCSR000BQK", "ATF2", "DNase"),
    ("dnase", "hg38", "DN_hg38__gm12878__ATF7__ENCSR014YCR", "ATF7", "DNase"),
    ("dnase", "hg38", "DN_hg38__hepg2__AHR__ENCSR412ZDC", "AHR", "DNase"),  # no DNase model: served by the ATAC line
    # merged / partial-merged rows: one ATAC and one H3K27ac file (pooled-union rows cannot be rebuilt from files)
    ("merged", "hg38", "CA_hg38__BE_2_C__ASCL1", "ASCL1", "ATAC+H3K27ac"),
    ("merged", "hg38", "CA_hg38__42D__AR", "AR", "ATAC+H3K27ac"),
    ("merged", "hg38", "CA_hg38__Ca_Ski__CTCF", "CTCF", "ATAC+H3K27ac"),
    ("merged", "hg38", "CA_hg38__DOHH_2__SPI1", "SPI1", "ATAC+H3K27ac"),
    ("denovo", "hg38", "CA_hg38__Hep_G2__HNF4A", "ADNP", "ATAC"),
    ("denovo", "hg38", "CA_hg38__Hep_G2__HNF4A", "AHDC1", "ATAC"),
    ("denovo", "hg38", "CA_hg38__PC_3__FOXA2", "BPTF", "ATAC"),
    ("partial", "hg38", "CA_hg38__U_87_MG__REST", "REST", "ATAC"),
    ("partial", "hg38", "CA_hg38__SEM__TCF3", "TCF3", "ATAC"),
    ("partial", "hg38", "CA_hg38__Erythroblasts__ATF4", "ATF4", "H3K27ac"),
    ("partial", "hg38", "CA_hg38__OCI_LY_7__BCL6", "BCL6", "H3K27ac"),
]


def main() -> None:
    bundle, out = Path(sys.argv[1]), Path(sys.argv[2])
    sel = set(sys.argv[3:])
    res = []
    for c in CASES:
        if sel and c[0] not in sel:
            continue
        try:
            res.append(case(bundle, *c))
        except Exception as e:  # report, keep going
            import traceback

            traceback.print_exc()
            res.append(dict(kind=c[0], genome=c[1], key=c[2], tf=c[3], sample_input=c[4], error=repr(e)))
        print(json.dumps(res[-1]), flush=True)
    out.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
