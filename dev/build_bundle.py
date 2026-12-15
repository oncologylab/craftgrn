"""Build the CraftGRN Module 1 model bundle and registry from the episcope model store (maintainer tool, not shipped).

Writes
  <out>/<genome>/<set>/<TF>/  model files (start_model.txt [+ prior_model.txt, prior_table.tsv.gz], denovo_motif.txt)
  <out>/<genome>/<set>/<TF>.tar.gz   one archive per model (the download unit)
  shared/models/registry_<genome>.tsv  one line per served (TF, input): model archive, sha256, features, scoring, tier
  shared/motifs/<genome>.jaspar   motif counts of every TF the registry needs (HOCOMOCO v13 primary, else all JASPAR2024)

Usage: python dev/build_bundle.py --out DIR [--genomes hg38,mm10] [--tfs CTCF,FOXA1]
       python dev/build_bundle.py --serve-only ARCHIVE_DIR --out REPORT_DIR
--serve-only refreshes only the serve_given_<input> columns of the existing registry from picks.csv and keeps every
model archive (and the archive-derived columns) unchanged; see serve_only().
       python dev/build_bundle.py --ag2 --out REPORT_DIR
--ag2 writes shared/models/alphagenome_<genome>.tsv (AlphaGenome 2 lines, used only with an API key) from picks.csv
and the AG2 track table; the model registry is not touched; see ag2_table().
Needs the episcope benchmark scripts (motif resolution: motif_maps in 01_tfbs_step1p_pool.py) and pysam on PYTHONPATH.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

EPI = Path("/data/homes/yl814/package/episcope/dev/benchmark")
STORE = Path("/data/homes/yl814/episcope_test/tfbs_chip_catalogue/models")
REPO = Path(__file__).resolve().parents[1]
H13 = Path("/data/homes/yl814/genome/H13CORE_jaspar_format.txt")
JPFM = Path("/data/homes/yl814/genome/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt")
INPUTS = {"ATAC": "ATAC", "H3K27ac": "H3K27ac", "ATAC + H3K27ac": "ATAC+H3K27ac", "DNase": "DNase"}
CUTOFF_COLUMNS = ("cutoff_p50", "cutoff_p60", "cutoff_p70")
INPUT_UNITS = {"ATAC": "A", "DNase": "A", "H3K27ac": "K", "ATAC+H3K27ac": "AK"}
# cross-input serving columns of picks.csv (Step 4: "b: ..." = serve the TF's a16 pick model given that input,
# "c: ..." = serve the line trained on that input); a column missing from an older picks.csv counts as empty
SERVE_INPUTS = ("ATAC", "H3K27ac", "DNase")


def serve_flag(r: pd.Series, given: str) -> str:
    """'b', 'c' or '' for picks row `r` and input `given`."""
    v = str(r.get(f"serve_given_{given}", ""))
    return v[:1] if v[:2] in ("b:", "c:") else ""


def _load(name: str, fname: str):
    spec = importlib.util.spec_from_file_location(name, EPI / fname)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_h13() -> dict[str, np.ndarray]:
    out, name, rows = {}, None, []
    for line in open(H13):
        line = line.strip()
        if line.startswith(">"):
            if name:
                out[name] = np.array(rows, float)
            name, rows = line[1:].split()[0], []
        elif line:
            rows.append([float(x) for x in line.split()])
    if name:
        out[name] = np.array(rows, float)
    return out  # name -> 4 x w


def read_jaspar(path: Path) -> dict[str, np.ndarray]:
    out, name, rows = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name:
                out[name] = np.array(rows, float)
            name, rows = line[1:].split()[0], []
        elif line:
            rows.append([float(x) for x in line.split("[")[1].split("]")[0].split()])
    if name:
        out[name] = np.array(rows, float)
    return out


class Motifs:
    """TF label -> list of (matrix id, 4 x w counts): HOCOMOCO v13 primary, else every JASPAR2024 matrix of the TF."""

    def __init__(self, g: str) -> None:
        pool = _load("pool1p", "01_tfbs_step1p_pool.py")
        self.pr, js = pool.motif_maps(g)
        self.h13 = read_h13()
        pfm = read_jaspar(JPFM)
        cmap = pd.read_csv(Path("/data/homes/yl814/package/episcope/inst/extdata/genome") / f"JASPAR2024_{g}.txt", sep="\t")
        cmap = cmap.assign(TF=cmap.gene_symbol.str.upper().str.split("::")).explode("TF")
        cmap["id"] = cmap.motif.str.rsplit("_", n=1).str[1]
        ids = {tf: [i for i in x.id.unique() if i in pfm] for tf, x in cmap.groupby("TF")}
        self.js = {lab: ids[key] for lab, key in js.items() if ids.get(key)}
        self.pfm = pfm

    def get(self, tf: str) -> tuple[str, list[tuple[str, np.ndarray]]]:
        t = tf.upper()
        if t in self.pr:
            return "HOCOMOCO v13", [(self.pr[t], self.h13[self.pr[t]])]
        if t in self.js:
            return "JASPAR2024", [(i, self.pfm[i]) for i in self.js[t]]
        return "", []


def scan_choice(tables: pd.DataFrame, g: str, tf: str, unit: str, keys: list[str], model_set: str) -> tuple[str, str]:
    """Matrix set that reproduces the stored pwm of the model's training tables for one unit (dev/motif_scan.py
    output): the candidate matching most tables (ties: HOCOMOCO, then fewer matrices). Returns (candidate, flag)."""
    import motif_scan

    paths = set()
    for k in keys:
        d = motif_scan.table_dir(g, k, model_set)
        paths.add(str(d / f"{unit}.parquet") if d is not None else "")
    t = tables[(tables.genome == g) & (tables.tf == tf) & (tables.unit == unit) & tables.table.isin(paths)]
    t = t.drop_duplicates("table")
    if not len(t):
        return "", ""
    votes: dict[str, int] = {}
    for m in t.match:
        if m in ("other", "table missing", "no candidate matrix", ""):
            continue
        for c in m.split(";"):
            votes[c] = votes.get(c, 0) + 1
    if not votes:
        return "", f"{unit}: no table reproduced ({len(t)} tables)"
    best = sorted(votes, key=lambda c: (-votes[c], not c.startswith("HOCOMOCO"), c.count("+"), c))[0]
    n, hit = len(t), votes[best]
    return best, "" if hit == n else f"{unit}: {best} reproduces {hit} of {n} training tables"


def library_cand(src: str, mats: list[tuple[str, np.ndarray]]) -> str:
    """Motifs.get() result in the motif_used notation ('HOCOMOCO:id' or 'JASPAR:id+id')."""
    return ("HOCOMOCO:" if src.startswith("HOCOMOCO") else "JASPAR:") + "+".join(i for i, _ in mats)


def candidate_mats(mo: "Motifs", cand: str) -> list[tuple[str, np.ndarray]]:
    src, ids = cand.split(":", 1)
    if src == "HOCOMOCO":
        return [(ids, mo.h13[ids])]
    return [(i, mo.pfm[i]) for i in ids.split("+")]


def manifest_row(set_dir: Path, g: str, tf: str) -> dict:
    m = pd.read_csv(set_dir / "model_manifest.csv", keep_default_na=False)
    m = m[(m.genome == g) & (m.tf == tf)]
    if len(m) != 1:
        raise ValueError(f"{set_dir.name}/{g}/{tf}: {len(m)} manifest lines")
    return m.iloc[0].to_dict()


FEATURE_TEXT = {"ATAC percentile + PWM max percentile (within row)": "f_atac;f_pwm",
                "H3K27ac percentile + PWM max percentile (within row)": "f_k27;f_pwm"}


def feats(x: str) -> list[str]:
    return FEATURE_TEXT.get(x, x).split(";")


def write_tsv_gz(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})


def build_model(row: pd.Series, out: Path, g: str, mo: "Motifs | None" = None,
                scan: pd.DataFrame | None = None, extra: dict[str, str] | None = None) -> dict:
    """extra: unit -> matrix candidate for a part the model is also served on (partial input, Step 4 option b: the
    other input's tables were scored with the matrices of that input's own models)."""
    mp = Path(row.model_path)
    mp = mp if mp.is_absolute() else STORE.parent / mp
    set_name = mp.parent.parent.name if mp.is_file() else mp.parent.parent.name
    set_dir = STORE / set_name
    man = manifest_row(set_dir, g, row.tf)
    dst = out / g / set_name / row.tf
    dst.mkdir(parents=True, exist_ok=True)
    card: dict = dict(genome=g, tf=row.tf, input=row.input, model_set=set_name, pick=row.pick, tier=row.tier,
                      tier_note=row.tier_note, status=row.status)
    if mp.is_dir():  # TF prior model: start + prior model (+ blend)
        (dst / "start_model.txt").write_bytes((mp / "start_model.txt").read_bytes())
        (dst / "prior_model.txt").write_bytes((mp / "prior_model.txt").read_bytes())
        write_tsv_gz(pd.read_parquet(mp / "prior_table.parquet"), dst / "prior_table.tsv.gz")
        card.update(features=feats(man["start_model_features"]), prior_features=feats(man["prior_model_features"]),
                    prior_experiments=int(man["prior_experiments"]),
                    scoring="blend" if str(man.get("blend", "")).startswith("0.5 x percentile") else "prior")
        if man.get("scoring", "") and str(man["scoring"]).startswith("blend") != (card["scoring"] == "blend"):
            raise ValueError(f"{set_name}/{row.tf}: blend / scoring columns disagree")
        if card["scoring"] == "blend" and "blend" not in row.status:
            raise ValueError(f"{set_name}/{row.tf}: picks status {row.status!r} vs blend")
        train = man.get("training_rows", "")
    else:
        (dst / "start_model.txt").write_bytes(mp.read_bytes())
        card.update(features=feats(man["features"]), prior_features=[], prior_experiments=0, scoring="model")
        train = man.get("training_rows", "")
        dn = mp.with_name(f"{row.tf}.denovo_pfm.json")
        if "f_dn" in card["features"]:
            d = json.loads(dn.read_text())
            c = np.asarray(d["pfm_counts"], float).T
            (dst / "denovo_motif.jaspar").write_text(jaspar_text([(f"denovo_{row.tf}", row.tf, c)]))
            card["denovo_consensus"] = d.get("consensus", "")
    for k in ("n_training_rows", "n_rows", "n_train_rows"):
        if man.get(k, "") != "":
            card["n_training_rows"] = int(float(man[k]))
            break
    for k in ("n_cell_types", "n_cells"):
        if man.get(k, "") != "":
            card["n_cell_types"] = int(float(man[k]))
            break
    card["training_rows"] = [x for x in str(train).split(";") if x]
    if not card["training_rows"] and (set_dir / "model_experiments.csv").exists():
        # sets whose manifest has no training_rows column list them in model_experiments.csv (one line per row)
        ex = pd.read_csv(set_dir / "model_experiments.csv", keep_default_na=False, usecols=["genome", "tf", "key"])
        card["training_rows"] = list(dict.fromkeys(ex.key[(ex.genome == g) & (ex.tf == row.tf)]))
        if card.get("n_training_rows") not in (None, len(card["training_rows"])):
            raise ValueError(f"{set_name}/{row.tf}: {len(card['training_rows'])} experiment rows vs manifest "
                             f"n_training_rows {card['n_training_rows']}")
    card["test_benchmarks_in_training"] = [x for x in str(man.get("test_benchmarks_in_training", "")).split(";") if x]
    card["flags"] = str(man.get("fx_flags", "") or "")
    for f in card["features"] + card["prior_features"]:
        if f not in ("f_atac", "f_k27", "f_pwm", "f_dn", "f_prior"):
            raise ValueError(f"unknown feature {f} in {set_name}/{row.tf}")
    if mo is not None and scan is not None and "f_pwm" in card["features"] + card["prior_features"]:
        # serve each part with the matrices its training tables were scored with (A: ATAC / DNase, K: H3K27ac)
        units = list(INPUT_UNITS[INPUTS[row.input]])
        lib = mo.get(row.tf)[1]
        lib_ids = [i for i, _ in lib]
        parts, used, flags = {}, {}, []
        for u in units + [u for u in (extra or {}) if u not in units]:
            if u in units:
                cand, flag = scan_choice(scan, g, row.tf, u, card["training_rows"], set_name)
            else:
                cand = (extra or {})[u]
                flag = "" if cand else f"{u}: partial input, the TF has no native {u} model; library matrix"
            if flag:
                flags.append(flag)
            if not cand:
                continue
            mats = candidate_mats(mo, cand)
            card.setdefault("motif_used", {})[u] = cand
            if [i for i, _ in mats] != lib_ids:
                parts[u] = [i for i, _ in mats]
                used.update(dict(mats))
        if parts:
            card["motif_parts"] = parts
            (dst / "motif.jaspar").write_text(jaspar_text([(i, row.tf, c) for i, c in used.items()]))
        if flags:
            card["motif_flags"] = flags
    (dst / "model.json").write_text(json.dumps(card, indent=1, sort_keys=True) + "\n")
    tgz = dst.parent / f"{row.tf}.tar.gz"
    with tarfile.open(tgz, "w:gz", compresslevel=9) as tf:
        for f in sorted(dst.iterdir()):
            ti = tf.gettarinfo(str(f), arcname=f"{row.tf}/{f.name}")
            ti.mtime, ti.uid, ti.gid, ti.uname, ti.gname = 0, 0, 0, "", ""
            with open(f, "rb") as fh:
                tf.addfile(ti, fh)
    return dict(card, archive=f"{g}/{set_name}/{row.tf}.tar.gz", sha256=sha256(tgz), bytes=tgz.stat().st_size)


def jaspar_text(mats: list[tuple[str, str, np.ndarray]]) -> str:
    out = []
    for mid, tf, c in mats:
        out.append(f">{mid}\t{tf}\n")
        for b, r in zip("ACGT", c):
            out.append(f"{b} [ " + " ".join(repr(float(v)) for v in r) + " ]\n")
    return "".join(out)


def _library_ids(g: str) -> dict[str, list[str]]:
    """TF -> library matrix ids (shared/motifs/<genome>.jaspar, written by the full build)."""
    out: dict[str, list[str]] = {}
    for line in open(REPO / "shared" / "motifs" / f"{g}.jaspar"):
        if line.startswith(">"):
            mid, tf = line[1:].rstrip("\n").split("\t")[:2]
            out.setdefault(tf, []).append(mid)
    return out


def _archive_card(archives: Path, rel: str, sha: str) -> dict:
    f = archives / rel
    if sha256(f) != sha:
        raise SystemExit(f"{rel}: sha256 differs from the registry")
    with tarfile.open(f) as t:
        m = [x for x in t.getmembers() if x.name.endswith("/model.json")]
        return json.loads(t.extractfile(m[0]).read())


def serve_only(archives: Path, genomes: list[str], report: Path) -> None:
    """Refresh the serve_given_<input> columns of shared/models/registry_<genome>.tsv from picks.csv.

    Every other column stays as built, so each line keeps its released archive (same sha256). A new partial-input
    flag 'b' on a part (A = ATAC / DNase, K = H3K27ac) the line was not trained on is kept only when the released
    archive already scores that part with the matrices a full build would give it (the TF's native model of that
    input, else the library matrix); otherwise the line keeps its previous value and is listed in
    serve_only_left_out.csv. Report files: serve_only_changes.csv, serve_only_left_out.csv."""
    picks = pd.read_csv(STORE / "picks.csv", keep_default_na=False, dtype=str)
    changes, left = [], []
    for g in genomes:
        path = REPO / "shared" / "models" / f"registry_{g}.tsv"
        rg = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        before = rg.copy()
        cols = [f"serve_given_{x}" for x in SERVE_INPUTS]
        for c in cols:
            if c not in rg:
                rg.insert(rg.columns.get_loc("serve_given_H3K27ac") + 1 if c == "serve_given_DNase" else
                          len(rg.columns), c, "")
        p = picks[(picks.genome == g) & picks.input.isin(list(INPUTS))].copy()
        p["input"] = p.input.map(INPUTS)
        p = p.set_index(["tf", "input"])
        assert p.index.is_unique
        lib = _library_ids(g)
        native = {(r.tf, r.input): r for r in rg.itertuples(index=False)}
        for i, r in rg.iterrows():
            pr = p.loc[(r.tf, r.input)]
            assert pr.a16_tf_pick == r.a16_tf_pick and pr.tier == r.tier, (g, r.tf, r.input)
            for x in SERVE_INPUTS:
                c, new, old = f"serve_given_{x}", serve_flag(pr, x), r[f"serve_given_{x}"]
                if new == old:
                    continue
                u = INPUT_UNITS[x]
                motif_col, flag_add = f"motif_{u}", ""
                if new == "b" and r.kind == "model" and u not in INPUT_UNITS[r.input] and \
                        "f_pwm" in (r.features + ";" + r.prior_features).split(";"):
                    nat = native.get((r.tf, x))
                    want = nat.__getattribute__(motif_col) if nat is not None and nat.kind == "model" else ""
                    want = "" if want == "de novo" else want
                    card = _archive_card(archives, r.archive, r.sha256)
                    has = (card.get("motif_parts") or {}).get(u)
                    lib_ids = lib.get(r.tf, [])
                    want_ids = want.split(":", 1)[1].split("+") if want else lib_ids
                    served = list(has) if has else lib_ids
                    ok = served == want_ids and (card.get("motif_used", {}).get(u, want) == want)
                    if not ok:
                        left.append(dict(genome=g, tf=r.tf, input=r.input, column=c, old=old, picks=new,
                                         archive_part=("+".join(served) if served else ""),
                                         build_part=("+".join(want_ids) if want_ids else ""),
                                         reason=f"archive scores part {u} with a different matrix set than a "
                                                f"full build would; needs a new archive (not on Zenodo)"))
                        continue
                    if r[motif_col] != want:
                        rg.at[i, motif_col] = want
                    if not want:
                        flag_add = f"{u}: partial input, the TF has no native {u} model; library matrix"
                        fl = [f for f in rg.at[i, "motif_flags"].split("; ") if f]
                        if flag_add not in fl:
                            rg.at[i, "motif_flags"] = "; ".join(fl + [flag_add])
                rg.at[i, c] = new
                changes.append(dict(genome=g, tf=r.tf, input=r.input, column=c, old=old, new=new,
                                    a16_tf_pick=r.a16_tf_pick, kind=r.kind, note=flag_add))
        keep = [c for c in before.columns if c not in cols + ["motif_A", "motif_K", "motif_flags"]]
        assert (rg[keep] == before[keep]).all().all() and len(rg) == len(before)
        rg.to_csv(path, sep="\t", index=False)
        print(g, "registry lines", len(rg), "serve cells changed",
              sum(1 for x in changes if x["genome"] == g), "left out", sum(1 for x in left if x["genome"] == g))
    report.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(changes).to_csv(report / "serve_only_changes.csv", index=False)
    pd.DataFrame(left, columns=["genome", "tf", "input", "column", "old", "picks", "archive_part", "build_part",
                                "reason"]).to_csv(report / "serve_only_left_out.csv", index=False)


# ---------------------------------------------------------------------------------------------- AlphaGenome 2 lines
# Recipe of the AG2 evaluation (episcope_test/tfbs_ag2_all_tfs_2026-11-30, frozen_7 01_tfbs_ag2_all_tfs.py row_panel /
# names_of): per peak max over the TF's CHIP_TF tracks (TF name + aliases) in a panel of conditions; panel = the Step 2b
# default panel (no held-out cell at prediction time) restricted to conditions with a track of the TF, else up to 3
# other track conditions ordered by number of track TFs.
AG2_TRACKS = Path("/data/homes/yl814/episcope_test/tfbs_step1_model_selection_2026-11-12/ag_api/"
                  "ag2_chip_tf_observed_tracks.csv")
AG2_ORG = {"hg38": "HOMO_SAPIENS", "mm10": "MUS_MUSCULUS"}
AG2_PANEL = {"hg38": ["EFO:0002067", "EFO:0001187", "EFO:0002784"], "mm10": ["EFO:0003971", "EFO:0005233", "CL:0000187"]}
AG2_ALIAS = {"hg38": {"BMAL1": "ARNTL", "TBXT": "T", "PRDM5": "PFM2", "ZNF788P": "ZNF788"},
             "mm10": {"BMAL1": "ARNTL", "ZFP384": "ZNF384", "TBXT": "T"}}
AG2_COLUMNS = ["genome", "tf", "input", "use", "factors", "conditions", "n_tracks", *CUTOFF_COLUMNS, "cutoff_note", "note"]


def _ag2_names(g: str, tf: str, have: set[str]) -> list[str]:
    u, s = tf.upper(), {tf.upper()}
    for k, v in AG2_ALIAS[g].items():
        if u == k:
            s.add(v)
        if u == v:
            s.add(k)
    return sorted(s & have)


def _ag2_note(text: str) -> str:
    """Short note from picks.csv ag2_selected (addendum 15 comparison)."""
    m = re.search(r"median combined score ([0-9.]+) vs the (?:grid )?pick.*? ([0-9.]+) on the same (\d+) cell lines?", text)
    if not m:
        return "AG2 beat the model in testing"
    n = int(m.group(3))
    return (f"AG2 median {m.group(1)} vs model {m.group(2)} on {n} cell line{'s' if n != 1 else ''} not in AG2 training"
            + ("; low power (< 5)" if "low power" in text else ""))


def ag2_table(genomes: list[str], report: Path) -> None:
    """shared/models/alphagenome_<genome>.tsv: one line per (TF, input) that uses AlphaGenome 2 when the user gives a key.

    use = 'default': picks.csv ag2_selected (AG2 beat the TF's model on cell lines not in AG2 training, addendum 15);
    use = 'fallback': picks tier G rows (no model) and tier F rows whose optional_fallback starts 'G:' (AG2 preferred
    over the motif fallback with a key, Step 4). Cutoff columns stay empty here (dev/apply_cutoffs.py --ag2), and the
    held-out score columns are not written here: run dev/alphagenome_heldout.py after rebuilding this table."""
    picks = pd.read_csv(STORE / "picks.csv", keep_default_na=False, dtype=str)
    obs = pd.read_csv(AG2_TRACKS)
    report.mkdir(parents=True, exist_ok=True)
    for g in genomes:
        o = obs[obs.organism == AG2_ORG[g]].copy()
        o["TF"] = o.transcription_factor.astype(str).str.upper()
        have = set(o.TF)
        ci = o.groupby("biosample_curie").agg(n_tf=("TF", "nunique")).reset_index()
        order = ci.sort_values(["n_tf", "biosample_curie"], ascending=[False, True]).biosample_curie.tolist()
        p = picks[(picks.genome == g) & picks.input.isin(list(INPUTS))]
        rows, skipped = [], []
        for r in p.itertuples(index=False):
            if r.ag2_selected:
                use, note = "default", _ag2_note(r.ag2_selected)
            elif r.tier == "G" or (r.tier == "F" and r.optional_fallback.startswith("G:")):
                use = "fallback"
                note = "AG2 not tested for this TF" if "not validated" in (r.tier_note + r.optional_fallback) else \
                    "AG2 tested for this TF"
            else:
                continue
            nm = _ag2_names(g, r.tf, have)
            if not nm:
                skipped.append(dict(genome=g, tf=r.tf, input=r.input, use=use, reason="no AG2 track of the TF"))
                continue
            tc = set(o[o.TF.isin(nm)].biosample_curie)
            panel = [c for c in AG2_PANEL[g] if c in tc] or [c for c in order if c in tc][:3]
            rows.append(dict(genome=g, tf=r.tf, input=INPUTS[r.input], use=use, factors=";".join(nm),
                             conditions=";".join(panel), n_tracks=int((o.TF.isin(nm) & o.biosample_curie.isin(panel)).sum()),
                             **{c: np.nan for c in CUTOFF_COLUMNS}, cutoff_note="not yet calibrated", note=note))
        t = pd.DataFrame(rows, columns=AG2_COLUMNS).sort_values(["tf", "input"], kind="stable")
        assert not t.duplicated(["tf", "input"]).any(), "duplicate AG2 line"
        t.to_csv(REPO / "shared" / "models" / f"alphagenome_{g}.tsv", sep="\t", index=False)
        pd.DataFrame(skipped).to_csv(report / f"ag2_skipped_{g}.csv", index=False)
        print(g, "AG2 lines", len(t), t.groupby(["use", "input"]).size().to_dict(), "TFs", t.tf.nunique(),
              "skipped", len(skipped))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--genomes", default="hg38,mm10")
    ap.add_argument("--tfs", default="")
    ap.add_argument("--motif-scan", default="", help="motif_scan_tables.csv from dev/motif_scan.py")
    ap.add_argument("--serve-only", default="", help="released archive dir: refresh only the serve_given_* columns")
    ap.add_argument("--ag2", action="store_true", help="write only the AlphaGenome 2 tables (alphagenome_<genome>.tsv)")
    a = ap.parse_args()
    if a.ag2:
        ag2_table(a.genomes.split(","), Path(a.out))
        return
    if a.serve_only:
        serve_only(Path(a.serve_only), a.genomes.split(","), Path(a.out))
        return
    scan = pd.read_csv(a.motif_scan, keep_default_na=False) if a.motif_scan else None
    out = Path(a.out)
    picks = pd.read_csv(STORE / "picks.csv", keep_default_na=False)
    for g in a.genomes.split(","):
        mo = Motifs(g)
        p = picks[(picks.genome == g) & picks.input.isin(list(INPUTS))]
        if a.tfs:
            p = p[p.tf.str.upper().isin({t.upper() for t in a.tfs.split(",")})]
        reg, motif_tfs = [], set()
        for given in SERVE_INPUTS:
            if f"serve_given_{given}" not in p:
                p = p.assign(**{f"serve_given_{given}": ""})
        # partial-input lines (serve_given_<input> = b) last: they reuse the other input's served matrices
        part = np.logical_or.reduce([p[f"serve_given_{x}"].str[:2] == "b:" for x in SERVE_INPUTS])
        p = pd.concat([p[~part], p[part]])
        other_used: dict[tuple[str, str], str] = {}  # (tf, unit) -> matrices of the TF's native model of that unit
        for r in p.itertuples(index=False):
            r = pd.Series(r._asdict())
            base = dict(genome=g, tf=r.tf, input=INPUTS[r.input], tier=r.tier, a16_tf_pick=r.a16_tf_pick,
                        **{f"serve_given_{x}": serve_flag(r, x) for x in SERVE_INPUTS})
            if r.status.startswith("fallback: untrained motif x signal"):
                kind, features = "fallback_motif_x_signal", []
            elif r.status.startswith("fallback: motif alone"):
                kind, features = "fallback_motif", []
            elif r.model_path and r.status.startswith("shipped"):
                kind = ""
            else:
                continue  # AlphaGenome 2 fallback (needs a key) and rows without a model are not served in v1
            if kind:
                src, mats = mo.get(r.tf)
                if not mats:
                    print(f"skip {g} {r.tf} {r.input}: no motif", file=sys.stderr)
                    continue
                motif_tfs.add(r.tf)
                # the fallback scores the library matrix on the input's own part (A = ATAC / DNase, K = H3K27ac)
                unit = "K" if r.input == "H3K27ac" else "A"
                lib = library_cand(src, mats)
                reg.append(dict(base, kind=kind, model_set="", features="", prior_features="", scoring="",
                                prior_experiments=0, motif=r.tf, archive="", sha256="", bytes=0,
                                motif_A=lib if unit == "A" else "", motif_K=lib if unit == "K" else "",
                                motif_flags=""))
                continue
            extra = {INPUT_UNITS[x]: other_used.get((r.tf, INPUT_UNITS[x]), "") for x in SERVE_INPUTS
                     if serve_flag(r, x) == "b" and INPUT_UNITS[x] not in INPUT_UNITS[INPUTS[r.input]]}
            card = build_model(r, out, g, mo, scan, extra)
            for u, cand in card.get("motif_used", {}).items():
                if INPUTS[r.input] == {"A": "ATAC", "K": "H3K27ac"}[u]:
                    other_used[(r.tf, u)] = cand
            need = "f_pwm" in card["features"] + card["prior_features"]
            if need:
                _, mats = mo.get(r.tf)
                if not mats:
                    raise ValueError(f"{g} {r.tf}: model needs a motif, none resolved")
                motif_tfs.add(r.tf)
            used = dict(card.get("motif_used", {}))
            if "f_dn" in card["features"]:  # de novo matrix learned from the training ChIP, shipped in the archive
                used["K" if r.input == "H3K27ac" else "A"] = "de novo"
            reg.append(dict(base, kind="model", model_set=card["model_set"], features=";".join(card["features"]),
                            prior_features=";".join(card["prior_features"]), scoring=card["scoring"],
                            prior_experiments=card["prior_experiments"], motif=r.tf if need else
                            ("denovo" if "f_dn" in card["features"] else ""), archive=card["archive"],
                            sha256=card["sha256"], bytes=card["bytes"],
                            motif_A=used.get("A", ""), motif_K=used.get("K", ""),
                            motif_flags="; ".join(card.get("motif_flags", []))))
        rg = pd.DataFrame(reg).sort_values(["tf", "input"], kind="stable")
        for c in CUTOFF_COLUMNS:  # filled by dev/apply_cutoffs.py from the calibration run
            rg[c] = np.nan
        rg["cutoff_note"] = "not yet calibrated"
        sh = REPO / "shared"
        (sh / "models").mkdir(parents=True, exist_ok=True)
        (sh / "motifs").mkdir(parents=True, exist_ok=True)
        rg.to_csv(sh / "models" / f"registry_{g}.tsv", sep="\t", index=False)
        mats = []
        for tf in sorted(motif_tfs):
            src, mm = mo.get(tf)
            mats += [(mid, tf, c) for mid, c in mm]
        (sh / "motifs" / f"{g}.jaspar").write_text(jaspar_text(mats))
        print(g, "registry lines", len(rg), "models", int((rg.kind == "model").sum()), "motif TFs", len(motif_tfs),
              "archive MB", round(rg.bytes.sum() / 1e6, 1))


if __name__ == "__main__":
    main()
