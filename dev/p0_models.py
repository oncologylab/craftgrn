"""P0 parity of shipped models: package pipeline (raw peak files -> regions -> features -> bundled model) vs the
episcope training tables scored with the ORIGINAL episcope model files. Maintainer tool (not shipped).

usage: python dev/p0_models.py BUNDLE_DIR OUT.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python/src"))
from craftgrn.core.genome import Fasta  # noqa: E402
from craftgrn.tfbs.features import SampleRegions, pct, sample_regions  # noqa: E402
from craftgrn.tfbs.predict import resolve, score_model  # noqa: E402
from craftgrn.tfbs.regions import region_ids  # noqa: E402
from craftgrn.tfbs.registry import fetch_model, load_model  # noqa: E402

ET = Path("/data/homes/yl814/episcope_test")
TS = ET / "tfbs_chip_catalogue/training_set"
MODELS = ET / "tfbs_chip_catalogue"
FASTA = {"hg38": "/data/homes/cy232/genome/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta",
         "mm10": "/data/homes/cy232/genome/mm10_no_alt_analysis_set_ENCODE.fasta"}
CH = {f"chr{c}": i for i, c in enumerate([str(x) for x in range(1, 23)] + ["X", "Y"])}
INPUT = {"ATAC": "ATAC", "H3K27ac": "H3K27ac"}


PEAK_DIRS = [ET / "reference" / d for d in ["chip_atlas/crosscell", "chip_atlas/peaks", "chip_atlas/crosscell_mm10",
                                             "chip_atlas/peaks_mm10"]] + \
    [ET / "tfbs_chip_library_2026-11-16/chipatlas" / d for d in ["peaks_hg38", "peaks_mm10"]]


def find_bed(srx: str) -> Path:
    for d in PEAK_DIRS:
        for suf in (".05.bed", ".bed"):
            p = d / f"{srx}{suf}"
            if p.exists():
                return p
    raise FileNotFoundError(srx)


def ref_prior(peaks: np.ndarray, table: pd.DataFrame, n: int) -> np.ndarray:
    """Independent re-implementation of the grid's peak_bins + prior lookup (no own-cell exclusion at serving)."""
    p = pd.Series(peaks).str.extract(r"^([^:]+):(\d+)-(\d+)$")
    c = np.array([CH.get(x, -10**6) for x in p[0]], np.int64)
    b = c * 2_000_000 + (p[1].astype(np.int64).to_numpy() + p[2].astype(np.int64).to_numpy()) // 2 // 200
    d = dict(zip(table.bin.to_numpy().tolist(), table.n_experiments.to_numpy().tolist()))
    return np.array([d.get(int(x), 0) for x in b], np.float64) / n


def case(bundle: Path, g: str, key: str, tf: str, u: str) -> dict:
    rows = pd.read_csv(TS / "rows.csv", keep_default_na=False, low_memory=False).set_index("key")
    r = rows.loc[key]
    files = [("ATAC", s) for s in r.atac_srx.split(";") if s] if u == "A" else [("H3K27ac", s) for s in r.k27_srx.split(";") if s]
    md = pd.DataFrame([dict(sample_id="s", condition="", cell_type="", replicate="", genome=g, assay=a, tf="",
                            file_type="narrowPeak", path=str(find_bed(s)), role="input") for a, s in files])
    inp = "ATAC" if u == "A" else "H3K27ac"
    with Fasta(FASTA[g]) as fa:
        sr = sample_regions(md, "s", g, fa, input=inp)
        line, how = resolve(g, tf, inp)
        m = load_model(fetch_model(line, None, bundle), genome=g)
        s_pkg = score_model(m, sr, how)
    pkg = pd.DataFrame(dict(peak=region_ids(sr.regions), score=s_pkg,
                            sig=sr.atac if u == "A" else sr.k27))
    t = pd.read_parquet(TS / "tables" / g / key / f"{u}.parquet")
    sigc = "atac" if u == "A" else "k27"
    # reference features from the stored table, scored with the original episcope model files
    pk = pd.read_csv(MODELS / "models/picks.csv", keep_default_na=False, low_memory=False)
    pr = pk[(pk.genome == g) & (pk.tf == line.tf) & (pk.input.str.replace(" ", "") == line.input)].iloc[0]
    mp = MODELS / pr.model_path
    base = {"f_atac": pct(t[sigc].to_numpy()), "f_k27": pct(t[sigc].to_numpy()),
            "f_pwm": pct(np.nan_to_num(t.pwm.to_numpy(np.float64), nan=-np.inf))}
    if mp.is_dir():
        man = json.loads((mp / "manifest.json").read_text()) if (mp / "manifest.json").exists() else {}
        sm = lgb.Booster(model_file=str(mp / "start_model.txt"))
        pm = lgb.Booster(model_file=str(mp / "prior_model.txt"))
        f0, f1 = sm.feature_name(), pm.feature_name()
        f0 = m.features
        f1 = m.card["prior_features"]
        base["f_prior"] = ref_prior(t.peak.to_numpy(str), pd.read_parquet(mp / "prior_table.parquet"),
                                    int(m.card["prior_experiments"]))
        s0 = sm.predict(np.column_stack([base[f] for f in f0]))
        s1 = pm.predict(np.column_stack([base[f] for f in f1]))
        ref = s1 if m.card["scoring"] == "prior" else 0.5 * pct(s0) + 0.5 * pct(s1)
        _ = man
    else:
        sm = lgb.Booster(model_file=str(mp))
        ref = sm.predict(np.column_stack([base[f] for f in m.features]))
    # model-only parity: the stored regions / signal / PWM scored by the package (bundled model, feature + prior code)
    reg = t.peak.astype(str).str.extract(r"^([^:]+):(\d+)-(\d+)$")
    reg.columns = ["chrom", "start", "end"]
    reg[["start", "end"]] = reg[["start", "end"]].astype(np.int64)
    sig = t[sigc].to_numpy(np.float64)
    st = SampleRegions("s", inp, reg, sig if u == "A" else None, sig if u == "K" else None, None)
    pwm = t.pwm.to_numpy(np.float64)
    st.motif_max = lambda *a, **k: pwm  # type: ignore[method-assign]
    s_mod = score_model(m, st, how)
    j = pkg.merge(pd.DataFrame(dict(peak=t.peak.astype(str), ref=ref, sig_ref=t[sigc])), on="peak", how="outer",
                  indicator=True)
    both = j[j._merge == "both"]
    return dict(genome=g, key=key, tf=tf, input=inp, model=str(line.archive), scoring=m.card.get("scoring", "model"),
                motif_used=m.card.get("motif_used") or "library default (no motif_parts in card)",
                motif_flags=m.card.get("motif_flags", []),
                regions_pkg=len(pkg), regions_stored=len(t), regions_both=len(both),
                signal_max_abs_diff=float(np.abs(both.sig - both.sig_ref).max()),
                score_max_abs_diff=float(np.abs(both.score - both.ref).max()),
                score_identical=bool(np.array_equal(both.score.to_numpy(), both.ref.to_numpy())),
                model_only_max_abs_diff=float(np.abs(s_mod - ref).max()),
                model_only_identical=bool(np.array_equal(s_mod, ref)),
                switched_by_b5=bool(r.atac_srx_pooled_before_b5) if u == "A" else False)


# ATAC rows not switched by the batch 5 one-ATAC rule (their stored regions are rebuildable from one peak file)
CASES = [
    ("hg38", "CA_hg38__Hep_G2__HNF4A", "HNF4A", "A"),
    ("hg38", "CA_hg38__PC_3__FOXA2", "FOXA2", "A"),
    ("hg38", "CA_hg38__IMR_90__TP53", "TP53", "A"),
    ("mm10", "CA_mm10__416B__CTCF", "CTCF", "A"),
    ("mm10", "CA_mm10__416B__SPI1", "SPI1", "A"),
]


def main() -> None:
    bundle, out = Path(sys.argv[1]), Path(sys.argv[2])
    extra = [tuple(x.split(",")) for x in sys.argv[3:]]
    res = []
    for c in CASES + extra:
        try:
            res.append(case(bundle, *c))
        except Exception as e:  # report, keep going
            res.append(dict(genome=c[0], key=c[1], tf=c[2], input=c[3], error=repr(e)))
        print(json.dumps(res[-1]))
    out.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
