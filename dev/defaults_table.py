"""Build the CraftGRN methods / default-parameters table from the code (R and Python) and check R-Python parity.

Outputs (default folder dev/defaults/):
  function_defaults.csv   one row per public function (R and Python) x argument: default, allowed values, description
  model_defaults.csv      model-side settings (features, label, LightGBM, tuning, cutoffs, motifs, evaluation, tiers)
  parity.csv              every R vs Python difference in names / defaults / constants, with a status
  DEFAULTS.md             the three tables as markdown
  craftgrn_defaults.xlsx  the same tables as one workbook (--xlsx PATH; needs openpyxl)

Rebuild after any change to a public function or a shipped default:
  python dev/defaults_table.py [--bundle-dir DIR] [--xlsx PATH]
--bundle-dir: folder with craftgrn-models-<version>-{hg38,mm10}.tar; adds the hyperparameters of the shipped models
(read from each LightGBM text model) to model_defaults.csv.
Needs Rscript with the R package's Imports (roxygen-generated man/*.Rd are read) and the Python package importable.
"""

from __future__ import annotations

import argparse
import inspect
import io
import json
import re
import subprocess
import sys
import tarfile
import typing
from collections import Counter
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python" / "src"))

import craftgrn as cg  # noqa: E402
from craftgrn.cli import main as cli  # noqa: E402
from craftgrn.core import genome as cg_genome  # noqa: E402
from craftgrn.core import object as cg_object  # noqa: E402
from craftgrn.tfbs import predict as cg_predict  # noqa: E402
from craftgrn.tfbs import registry as cg_registry  # noqa: E402
from craftgrn.tfbs import train as cg_train  # noqa: E402

# R name -> Python name of the same public function (None: no counterpart function)
R_TO_PY = {
    "create_craftgrn_object": "create_craftgrn_object",
    "load_craftgrn_object": "load_craftgrn_object",
    "list_tfbs_models": "list_tfbs_models",
    "download_tfbs_models": "download_tfbs_models",
    "remove_tfbs_model": "remove_tfbs_model",
    "predict_tfbs": "predict_tfbs",
    "train_local_tfbs_model": "train_local_tfbs_model",
    "training_config": "TrainingConfig",
    "evaluate_tfbs": "evaluate_tfbs",
    "export_tfbs": "export_tfbs",
    "summary.craftgrn": "summarize_object",
}
# R S3 print methods: Python shows the same text through repr() / print()
R_ONLY_FORM = {
    "print.craftgrn": "R print method; Python repr(CraftGRN) gives the same summary text",
    "print.summary.craftgrn": "R print method of summary(); Python summarize_object() prints",
    "print.craftgrn_tfbs_model": "R print method; Python dataclass repr of TFBSModel",
}
# documented equivalences of form (same behaviour, idiomatic per language)
FORM_NOTES = {
    ("training_config", "*"): "R constructor function training_config(); Python dataclass TrainingConfig (same fields)",
    ("train_local_tfbs_model", "config"): "R default training_config(); Python None -> TrainingConfig() (same settings)",
    ("predict_tfbs", "alphagenome_key"): "R default Sys.getenv(\"ALPHAGENOME_API_KEY\", \"\"); Python None -> the same "
    "environment variable (same behaviour)",
    (
        "export_tfbs",
        "format",
    ): "R match.arg(c('narrowPeak', 'bed')); Python str 'narrowPeak' checked against the same set",
    ("summary.craftgrn", "*"): "R S3 summary(obj) / print; Python summarize_object(obj, print_out=True)",
    (
        "training_config",
        "grid",
    ): "R NULL -> default grid; Python default_factory -> the same 4 settings in the same order",
}

R_SCRIPT = r"""
suppressPackageStartupMessages({library(jsonlite)})
root <- commandArgs(TRUE)[1]
env <- new.env()
for (f in list.files(file.path(root, "R", "R"), "[.]R$", full.names = TRUE)) sys.source(f, envir = env)
ns <- readLines(file.path(root, "R", "NAMESPACE"))
ex <- sub("^export[(](.*)[)]$", "\\1", grep("^export[(]", ns, value = TRUE))
s3 <- sub("^S3method[(]([^,]+),([^)]+)[)]$", "\\1.\\2", grep("^S3method[(]", ns, value = TRUE))
dep <- function(x) {
  if (is.symbol(x) && identical(as.character(x), "")) return(NA)
  paste(deparse(x, width.cutoff = 500L), collapse = " ")
}
canon <- function(x) {
  if (is.symbol(x) && identical(as.character(x), "")) return(NULL)
  v <- tryCatch(eval(x, env), error = function(e) NULL)
  if (is.call(x) && identical(x[[1]], as.name("c")) && is.character(v)) v <- v[1]  # match.arg: first element
  if (is.list(v)) v <- unclass(v)
  v
}
rd_args <- function(fun) {
  for (f in list.files(file.path(root, "R", "man"), "[.]Rd$", full.names = TRUE)) {
    rd <- tools::parse_Rd(f)
    tags <- vapply(rd, function(x) attr(x, "Rd_tag"), "")
    al <- unlist(lapply(rd[tags %in% c("\\alias", "\\name")], function(x) as.character(x)))
    if (!fun %in% al) next
    a <- rd[[which(tags == "\\arguments")[1]]]
    out <- list()
    for (it in a) if (identical(attr(it, "Rd_tag"), "\\item")) {
      nm <- trimws(paste(unlist(it[[1]]), collapse = ""))
      txt <- gsub("\\s+", " ", trimws(paste(unlist(it[[2]]), collapse = "")))
      for (n in trimws(strsplit(nm, ",")[[1]])) out[[n]] <- txt
    }
    return(out)
  }
  list()
}
funs <- list()
for (fn in c(ex, s3)) {
  f <- get(fn, env)
  fm <- formals(f)
  d <- rd_args(fn)
  funs[[fn]] <- lapply(names(fm), function(a) list(arg = a, default_r = dep(fm[[a]]), canon = canon(fm[[a]]),
                                                    desc = if (is.null(d[[a]])) NA else d[[a]]))
}
cfg <- env$training_config()
pr <- eval(body(env$.fit)[[2]][[3]], list(p = list(num_leaves = 15, learning_rate = 0.05), cfg = cfg))
const <- list(genomes = env$.genomes, input_keys = env$.input_keys, cutoff_cols = as.list(env$.cutoff_cols),
              features = env$.features, out_columns = env$.out_columns, input_assays = env$.input_assays,
              label_assays = env$.label_assays, kinds = as.list(env$.kinds), model_url = env$.model_url,
              training_config = unclass(cfg), lgb_params = pr, denovo_block = env$.denovo_block,
              version = read.dcf(file.path(root, "R", "DESCRIPTION"))[, "Version"])
cat(toJSON(list(functions = funs, constants = const), auto_unbox = TRUE, null = "null", na = "null", digits = NA))
"""


def run_r() -> dict:
    out = subprocess.run(["Rscript", "-e", R_SCRIPT, str(ROOT)], capture_output=True, text=True, check=False)
    if out.returncode:
        raise SystemExit(f"Rscript failed:\n{out.stderr}")
    return json.loads(out.stdout)


def py_doc_params(obj) -> dict[str, str]:
    """Parameters / Attributes section of a numpy-style docstring -> {name: text}."""
    doc = inspect.getdoc(obj) or ""
    out: dict[str, str] = {}
    sec = None
    cur: list[str] = []
    for line in doc.splitlines() + [""]:
        if re.match(r"^-{3,}$", line.strip()):
            continue
        if line.strip() in ("Parameters", "Attributes", "Returns", "Examples", "Raises"):
            sec = line.strip()
            cur = []
            continue
        if sec in ("Parameters", "Attributes"):
            m = re.match(r"^(\w[\w, ]*) : (.*)$", line)
            if m:
                cur = [n.strip() for n in m.group(1).split(",")]
                for n in cur:
                    out[n] = ""
            elif line.startswith("    ") and cur:
                for n in cur:
                    out[n] = (out[n] + " " + line.strip()).strip()
    return out


def py_obj(name: str):
    if name == "TFBSModel.save":
        return cg.TFBSModel.save
    return getattr(cg, name)


def py_params(name: str) -> list[dict]:
    obj = py_obj(name)
    docs = py_doc_params(cg.TrainingConfig if name == "TrainingConfig" else obj)
    rows = []
    if name == "TrainingConfig":
        d = cg.TrainingConfig()
        hints = typing.get_type_hints(cg.TrainingConfig)
        for f in cg.TrainingConfig.__dataclass_fields__:
            rows.append(dict(arg=f, default=getattr(d, f), annotation=str(hints[f]), desc=docs.get(f)))
        return rows
    for p in inspect.signature(obj).parameters.values():
        if p.name == "self":
            continue
        rows.append(
            dict(
                arg=p.name,
                default=None if p.default is inspect.Parameter.empty else p.default,
                required=p.default is inspect.Parameter.empty,
                annotation=str(p.annotation),
                desc=docs.get(p.name),
            )
        )
    return rows


def fmt(v) -> str:
    if v is None:
        return "None"
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, float) and v.is_integer():
        return str(int(v)) if abs(v) >= 1 else str(v)
    if isinstance(v, (list, dict)):
        return json.dumps(v)
    return str(v)


def norm(v):
    """Canonical comparable form of a default: R NULL / Python None -> None, integers as int, 0.6 as float."""
    if isinstance(v, bool) or v is None:
        return v
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, list) and len(v) == 0:
        return None
    if isinstance(v, dict):
        return {k: norm(x) for k, x in v.items()}
    if isinstance(v, list):
        return [norm(x) for x in v]
    return v


ALLOWED = {
    "genome": "hg38, mm10",
    "input": "ATAC, DNase, H3K27ac, ATAC+H3K27ac",
    "target_precision": "0.5, 0.6, 0.7",
    "format": "narrowPeak, bed",
}
BOOL_ARGS = {"evaluate", "verbose", "random_tf", "bound_only", "use_motif", "print_out"}


def function_table(r: dict) -> tuple[pd.DataFrame, list[dict]]:
    rows, parity = [], []
    rf = r["functions"]
    for rname, pname in R_TO_PY.items():
        if rname not in rf:
            parity.append(dict(item=rname, r="(missing)", python=pname, status="MISMATCH: R export missing"))
            continue
        rargs = {a["arg"]: a for a in rf[rname]}
        pargs = {a["arg"]: a for a in py_params(pname)}
        names = list(rargs) + [a for a in pargs if a not in rargs]
        for a in names:
            ra, pa = rargs.get(a), pargs.get(a)
            # R S3 summary(object, ...) is the object argument of summarize_object(obj, ...)
            if rname == "summary.craftgrn" and a == "object":
                pa = pargs.get("obj")
            if rname == "summary.craftgrn" and a == "obj":
                continue
            rd = None if ra is None else ra["default_r"]
            pd_ = None if pa is None else ("(required)" if pa.get("required") else fmt(pa["default"]))
            if rname == "training_config" and a == "grid" and pa is not None:
                pd_ = "default_grid() (4 settings)"
            status = "same"
            if ra is None or pa is None:
                key = (rname, a) if (rname, a) in FORM_NOTES else (rname, "*")
                status = (
                    "form: " + FORM_NOTES[key]
                    if key in FORM_NOTES and a in ("...", "print_out")
                    else ("MISMATCH: argument only in " + ("Python" if ra is None else "R"))
                )
                if rname == "summary.craftgrn" and a in ("...", "print_out", "x"):
                    status = "form: " + FORM_NOTES[("summary.craftgrn", "*")]
            else:
                rv = norm(ra["canon"]) if ra["default_r"] is not None else "(required)"
                pv = "(required)" if pa.get("required") else norm(pa["default"])
                if rname == "training_config" and a == "grid":
                    pv = None  # compared through constants (grid order / values)
                if (rname, a) in FORM_NOTES and rv != pv:
                    status = "form: " + FORM_NOTES[(rname, a)]
                elif rv != pv:
                    status = f"MISMATCH: default R {rv!r} vs Python {pv!r}"
            desc_r = None if ra is None else ra["desc"]
            desc_p = None if pa is None else pa.get("desc")
            rows.append(
                dict(
                    function_r=rname,
                    function_python=pname,
                    argument=a,
                    default_r=rd if rd is not None else "(none)",
                    default_python=pd_ if pd_ is not None else "(none)",
                    allowed_values=ALLOWED.get(a, "TRUE / FALSE" if a in BOOL_ARGS else ""),
                    description=desc_r or desc_p or "",
                    documented_r=bool(desc_r) if ra is not None else None,
                    documented_python=bool(desc_p) if pa is not None else None,
                    parity=status,
                )
            )
            if status != "same":
                parity.append(dict(item=f"{rname}({a})", r=rd, python=pd_, status=status))
            for side, ok in (("R", desc_r), ("Python", desc_p)):
                if (ra if side == "R" else pa) is not None and not ok and a not in ("...", "self"):
                    parity.append(dict(item=f"{rname}({a})", r="", python="", status=f"UNDOCUMENTED in {side}"))
    for rname, note in R_ONLY_FORM.items():
        for ra in rf.get(rname, []):
            rows.append(
                dict(
                    function_r=rname,
                    function_python="(repr / print)",
                    argument=ra["arg"],
                    default_r=ra["default_r"] or "(none)",
                    default_python="",
                    allowed_values="",
                    description=ra["desc"] or "",
                    documented_r=bool(ra["desc"]),
                    documented_python=None,
                    parity="form: " + note,
                )
            )
        if rname not in rf:
            parity.append(dict(item=rname, r="(missing)", python="", status="MISMATCH: R export missing"))
    # CLI options (Python only; mirror the library defaults)
    for cmd_name, fn in _cli_commands():
        for p in inspect.signature(fn).parameters.values():
            info = p.default
            default = getattr(info, "default", info)
            rows.append(
                dict(
                    function_r="(CLI)",
                    function_python=f"craftgrn {cmd_name}",
                    argument="/".join(getattr(info, "param_decls", None) or ["--" + p.name.replace("_", "-")]),
                    default_r="",
                    default_python="(required)" if default is ... else fmt(default),
                    allowed_values=ALLOWED.get(p.name, ""),
                    description=getattr(info, "help", "") or "",
                    documented_r=None,
                    documented_python=bool(getattr(info, "help", "")),
                    parity="CLI (Python package)",
                )
            )
    return pd.DataFrame(rows), parity


def _cli_commands():
    out = []
    for c in cli.app.registered_commands:
        out.append((c.name or c.callback.__name__, c.callback))
    for g in cli.app.registered_groups:
        for c in g.typer_instance.registered_commands:
            out.append((f"{g.name} {c.name or c.callback.__name__}", c.callback))
    return out


def constant_parity(r: dict) -> list[dict]:
    c = r["constants"]
    py = {
        "genomes": list(cg_genome.GENOMES),
        "input_keys": list(cg_registry.INPUT_KEYS),
        "cutoff_cols": {str(k): v for k, v in cg_registry.CUTOFF_COLUMNS.items()},
        "features": {k: list(v) for k, v in cg_train.FEATURES.items()},
        "out_columns": list(cg_predict.OUT_COLUMNS),
        "input_assays": list(cg_object.INPUT_ASSAYS),
        "label_assays": list(cg_object.LABEL_ASSAYS),
        "kinds": dict(cg_registry.KINDS),
        "model_url": cg_registry.MODEL_URL,
        "lgb_params": cg_train._params(dict(num_leaves=15, learning_rate=0.05), cg.TrainingConfig()),
        "grid": [dict(g) for g in cg.TrainingConfig().grid],
        "version": cg.__version__,
    }
    rc = dict(c)
    rc["grid"] = c["training_config"]["grid"]
    out = []
    for k, pv in py.items():
        rv = rc.get(k)
        if isinstance(rv, str) and isinstance(pv, list) and len(pv) == 1:
            rv = [rv]
        same = norm(rv) == norm(pv)
        if k == "lgb_params":
            same = {a: norm(b) for a, b in rv.items()} == {a: norm(b) for a, b in pv.items()}
        out.append(
            dict(
                item=f"constant {k}",
                r=json.dumps(rv),
                python=json.dumps(pv, default=str),
                status="same" if same else "MISMATCH",
            )
        )
    tc = c["training_config"]
    d = cg.TrainingConfig()
    for f in ("default_params", "n_bound", "n_unbound", "chip_top", "min_data_in_leaf", "use_motif", "threads", "seed"):
        same = norm(tc[f]) == norm(getattr(d, f))
        out.append(
            dict(
                item=f"training_config {f}",
                r=json.dumps(tc[f]),
                python=json.dumps(getattr(d, f)),
                status="same" if same else "MISMATCH",
            )
        )
    return out


def registry_counts() -> dict:
    res = {}
    for g in cg_genome.GENOMES:
        r = pd.read_csv(ROOT / "shared" / "models" / f"registry_{g}.tsv", sep="\t", dtype=str, keep_default_na=False)
        cut = {t: int((~r[c].isin(["", "NA"])).sum()) for t, c in cg_registry.CUTOFF_COLUMNS.items()}
        motif = Counter()
        for col in ("motif_A", "motif_K"):
            for v in r.loc[r.kind == "model", col]:
                if v:
                    motif[(col, v.split(":")[0])] += 1
        res[g] = dict(
            n=len(r),
            kind=Counter(r.kind),
            tier=Counter(r.tier),
            scoring=Counter(r.loc[r.kind == "model", "scoring"]),
            input=Counter(r.input),
            cutoffs=cut,
            motif=motif,
        )
    return res


def _c(counter: Counter) -> str:
    return "; ".join(f"{k} {v:,}" for k, v in sorted(counter.items(), key=lambda kv: (-kv[1], str(kv[0]))))


def bundle_params(bundle_dir: Path) -> dict:
    out = {}
    for tarp in sorted(bundle_dir.glob("craftgrn-models-*-*.tar")):
        g = tarp.stem.rsplit("-", 1)[1]
        cnt: Counter = Counter()
        with tarfile.open(tarp) as outer:
            for m in outer:
                if not m.name.endswith(".tar.gz"):
                    continue
                inner = tarfile.open(fileobj=io.BytesIO(outer.extractfile(m).read()), mode="r:gz")
                for im in inner:
                    if not im.name.endswith("_model.txt"):
                        continue
                    txt = inner.extractfile(im).read().decode()
                    p = dict(
                        re.findall(r"^\[(num_leaves|learning_rate|min_data_in_leaf|objective): ([^\]]+)\]", txt, re.M)
                    )
                    nt = len(re.findall(r"^Tree=", txt, re.M))
                    cnt[
                        (p.get("num_leaves"), p.get("learning_rate"), nt, p.get("min_data_in_leaf"), p.get("objective"))
                    ] += 1
        out[g] = cnt
    return out


def model_table(r: dict, reg: dict, bparams: dict | None) -> pd.DataFrame:
    tc = r["constants"]["training_config"]
    lp = r["constants"]["lgb_params"]
    R, P = "R/R/", "python/src/craftgrn/"
    rows = [
        (
            "Input",
            "Region set",
            "union of the sample's peak files per assay (bedtools-merge -d 0 semantics); ATAC + H3K27ac "
            "input = merge of the two unions",
            "",
            f"{R}features.R; {P}tfbs/features.py",
        ),
        (
            "Input",
            "Peak signal column",
            "narrowPeak column 7 (signalValue); bed column 5 (score)",
            "",
            f"{P}core/io.py SIGNAL_COLUMN",
        ),
        (
            "Input",
            "Signal of a region",
            "ATAC / DNase: sum over overlapping peaks; H3K27ac: max",
            "",
            f"{P}tfbs/features.py",
        ),
        (
            "Features",
            "Feature transform",
            "within-sample percentile = average rank / n",
            "",
            f"{P}tfbs/features.py pct",
        ),
        (
            "Features",
            "Features per input",
            "; ".join(f"{k}: {', '.join(v)}" for k, v in r["constants"]["features"].items()),
            "",
            f"{R}train.R .features; {P}tfbs/train.py FEATURES",
        ),
        (
            "Features",
            "Motif score (f_pwm)",
            "max log-odds over positions, both strands and the TF's matrices; "
            "log-odds = log2(((count + 0.2) / (column total + 0.8)) / 0.25); N bases -1000",
            "",
            f"{R}motifs.R; {P}tfbs/motifs.py",
        ),
        (
            "Features",
            "De novo motif feature (f_dn)",
            f"de novo matrix scored in blocks of {r['constants']['denovo_block']} positions",
            "",
            f"{R}features.R .denovo_block; {P}tfbs/motifs.py DENOVO_BLOCK",
        ),
        (
            "Features",
            "TF prior feature (f_prior)",
            "number of training experiments bound in the region's 200 bp bin "
            "(bin = chromosome index x 2e6 + midpoint %/% 200), shipped prior / blend models only",
            "",
            f"{R}features.R; {P}tfbs/features.py",
        ),
        (
            "Label",
            "Training label",
            "within-sample percentile of the ChIP signal among bound regions; 0 for unbound (ranked ChIP label)",
            "",
            f"{P}tfbs/train.py",
        ),
        (
            "Label",
            "ChIP peaks used (chip_top)",
            f"{tc['chip_top']:,} strongest per sample",
            "train_local_tfbs_model, evaluate_tfbs",
            "TrainingConfig.chip_top",
        ),
        (
            "Sampling",
            "Regions per training sample",
            f"{tc['n_bound']:,} bound + {tc['n_unbound']:,} unbound, drawn in sha256('sample_id|region') order",
            "",
            "TrainingConfig.n_bound / n_unbound",
        ),
        (
            "LightGBM",
            "Fixed parameters",
            "; ".join(f"{k} = {v}" for k, v in lp.items() if k not in ("num_leaves", "learning_rate")),
            "",
            f"{R}train.R .fit; {P}tfbs/train.py _params",
        ),
        (
            "LightGBM",
            "Search grid",
            "num_leaves 7 / 31 x learning_rate 0.05 x n_estimators 100 / 300 (4 settings; the grid the shipped "
            "models were tuned on)",
            "",
            "TrainingConfig.grid",
        ),
        (
            "LightGBM",
            "Shipped-model search grid",
            "num_leaves 7 / 31 x n_estimators 100 / 300, learning_rate 0.05 (4 "
            "settings), same inner CV; equal to the local default grid since 0.2.2",
            "",
            "benchmark recipe (Step 1c / Step 2b DESIGN.md); verified with --bundle-dir",
        ),
        (
            "LightGBM",
            "Parameters without tuning",
            ", ".join(f"{k} = {v}" for k, v in tc["default_params"].items()) + " (fewer than 2 training samples)",
            "",
            "TrainingConfig.default_params",
        ),
        (
            "Tuning",
            "Inner cross-validation",
            "2 folds over training samples (fold order = sha256 of sample_id); score = mean over "
            "folds of the median per-sample AUROC; highest score wins",
            "",
            f"{P}tfbs/train.py _tune",
        ),
        (
            "Evaluation",
            "Held-out scheme",
            "leave-one-cell-type-out with >= 2 training cell types, else chromosome split "
            "(train odd, test even chromosomes)",
            "train_local_tfbs_model(evaluate = TRUE)",
            f"{P}tfbs/train.py _heldout",
        ),
        (
            "Evaluation",
            "Metrics",
            "TF-specific AUROC / AUPRC (bound vs unbound regions of equal openness; 0.5 AUROC = no better "
            "than openness), all-region AUROC / AUPRC, random-TF control",
            "evaluate_tfbs",
            f"{P}tfbs/metrics.py",
        ),
        (
            "Calls",
            "binding_call cutoff",
            "lowest score with precision >= target and >= 50 called peaks on pooled held-out "
            "(leave-one-cell-type-out) scores of the model's training rows; partial input reuses the native cutoff",
            "predict_tfbs(target_precision = 0.6); 0.5 / 0.7 also shipped",
            "dev/SPEC.md; dev/apply_cutoffs.py",
        ),
        (
            "Model choice",
            "Auto pick in predict_tfbs",
            "per TF and input: with evaluation rows every candidate (craftgrn, alphagenome with a key, your "
            "models) is scored on them, highest TF-specific AUPRC wins; otherwise highest stored held-out "
            "TF-specific AUPRC ('different tests'); models argument > metadata assay = model rows > auto",
            "predict_tfbs(models = NULL)",
            f"{R}choose.R; {P}tfbs/choose.py",
        ),
        (
            "Model store",
            "Where your models are kept",
            "tools::R_user_dir('craftgrn', 'data')/models (same folder in Python; CRAFTGRN_MODEL_STORE "
            "moves it); names <TF>_<name>; craftgrn / alphagenome / fallback reserved",
            "train_local_tfbs_model(overwrite = FALSE)",
            f"{R}store.R; {P}tfbs/store.py",
        ),
        (
            "Tiers",
            "Training data tier",
            "registry tier A = >= 3 training cell types (tier 1), B = 2 (tier 2), C = 1 (tier 3, "
            "chromosome split), F = fallback (no per-TF model)",
            "list_tfbs_models()",
            "shared/models/registry_*.tsv",
        ),
        (
            "Tiers",
            "Performance tier",
            "median TF-specific AUPRC of the shipped model on held-out cell lines: tier 1 >= 0.65 and "
            "better than random TF (exact Wilcoxon p < 0.05, >= 6 paired cell lines), tier 2 0.55-0.65 "
            "(or >= 0.65 without the test), tier 3 < 0.55; needs >= 3 held-out cell lines, "
            "else chromosome-split value (starred)",
            "",
            "benchmark rule (Step 2b addenda 17-19)",
        ),
        (
            "Tiers",
            "MIN_BOUND",
            "50 bound regions per held-out unit for a performance value; 71 flagged tier-3 TFs ship without "
            "a performance tier",
            "",
            "dev/MODEL_CARD.md; dev/fx_tier3_no_performance_tier.csv",
        ),
        (
            "Motifs",
            "Motif collection",
            "HOCOMOCO v13 primary matrix where a TF has HOCOMOCO and JASPAR; JASPAR 2024 otherwise; "
            "de novo matrix (learned from training ChIP) for TFs without a database motif; some H3K27ac models "
            "keep the JASPAR matrix they were trained with",
            "",
            "shared/motifs; dev/k_jaspar_trained_lines.tsv",
        ),
        (
            "Licence",
            "Model files / code",
            "models CC BY 4.0 (doi:10.5281/zenodo.25209877); code GPL (>= 3)",
            "",
            "dev/MODEL_CARD.md",
        ),
    ]
    for g, d in reg.items():
        rows += [
            ("Registry", f"{g} lines", f"{d['n']:,}; kind: {_c(d['kind'])}", "", f"shared/models/registry_{g}.tsv"),
            ("Registry", f"{g} training data tier", _c(d["tier"]), "", f"shared/models/registry_{g}.tsv"),
            ("Registry", f"{g} scoring (models)", _c(d["scoring"]), "", f"shared/models/registry_{g}.tsv"),
            ("Registry", f"{g} input", _c(d["input"]), "", f"shared/models/registry_{g}.tsv"),
            (
                "Registry",
                f"{g} motif collection (models)",
                "; ".join(
                    f"{col} {k} {v:,}" for (col, k), v in sorted(d["motif"].items(), key=lambda kv: (kv[0][0], -kv[1]))
                ),
                "",
                f"shared/models/registry_{g}.tsv",
            ),
            (
                "Registry",
                f"{g} lines with a binding_call cutoff",
                "; ".join(f"target {t}: {n:,}" for t, n in d["cutoffs"].items()),
                "",
                f"shared/models/registry_{g}.tsv",
            ),
        ]
    for g, cnt in (bparams or {}).items():
        tot = sum(cnt.values())
        txt = "; ".join(
            f"num_leaves {nl}, learning_rate {lr}, trees {nt}: {n:,}" for (nl, lr, nt, _, _), n in cnt.most_common()
        )
        other = {(md, ob) for (_, _, _, md, ob) in cnt}
        rows.append(
            (
                "Shipped models",
                f"{g} chosen LightGBM settings ({tot:,} model files)",
                txt,
                f"min_data_in_leaf / objective: {sorted(other)}",
                "model bundle start_model.txt / prior_model.txt",
            )
        )
    return pd.DataFrame(rows, columns=["section", "item", "value", "user_setting", "source"])


def to_md(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    esc = lambda x: "" if pd.isna(x) else str(x).replace("|", "\\|").replace("\n", " ")  # noqa: E731
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(esc(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(lines)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=ROOT / "dev" / "defaults")
    ap.add_argument("--bundle-dir", type=Path)
    ap.add_argument("--xlsx", type=Path)
    a = ap.parse_args()
    r = run_r()
    fdf, parity = function_table(r)
    parity = constant_parity(r) + parity
    pdf = pd.DataFrame(parity, columns=["item", "r", "python", "status"])
    mdf = model_table(r, registry_counts(), bundle_params(a.bundle_dir) if a.bundle_dir else None)
    a.out.mkdir(parents=True, exist_ok=True)
    fdf.to_csv(a.out / "function_defaults.csv", index=False)
    mdf.to_csv(a.out / "model_defaults.csv", index=False)
    pdf.to_csv(a.out / "parity.csv", index=False)
    n_mis = int(pdf.status.str.startswith(("MISMATCH", "UNDOCUMENTED")).sum())
    md = [
        "# CraftGRN defaults (generated)",
        "",
        f"Built by `dev/defaults_table.py` from the code of R craftgrn {r['constants']['version']} and Python craftgrn "
        f"{cg.__version__}. Do not edit by hand. R-Python mismatches / undocumented arguments: {n_mis}.",
        "",
        "## Public functions",
        "",
        to_md(fdf.drop(columns=["documented_r", "documented_python"])),
        "",
        "## Model-side defaults",
        "",
        to_md(mdf),
        "",
        "## R vs Python parity (non-identical items)",
        "",
        to_md(pdf[pdf.status != "same"]) if (pdf.status != "same").any() else "All items identical.",
        "",
    ]
    (a.out / "DEFAULTS.md").write_text("\n".join(md))
    if a.xlsx:
        a.xlsx.parent.mkdir(parents=True, exist_ok=True)
        with pd.ExcelWriter(a.xlsx, engine="openpyxl") as xw:
            for name, df in (("Functions", fdf), ("Model defaults", mdf), ("R vs Python", pdf)):
                df.to_excel(xw, sheet_name=name, index=False)
                ws = xw.sheets[name]
                for i, col in enumerate(df.columns, 1):
                    w = min(
                        80, max(10, int(df[col].astype(str).str.len().quantile(0.9)) if len(df) else 10, len(col) + 2)
                    )
                    ws.column_dimensions[ws.cell(1, i).column_letter].width = w
                ws.freeze_panes = "A2"
    print(
        f"{len(fdf)} function rows, {len(mdf)} model rows, parity items {len(pdf)} ({n_mis} mismatches / undocumented)"
    )
    for row in pdf[pdf.status != "same"].itertuples():
        print(f"  {row.status}: {row.item}  R={row.r}  Py={row.python}")


if __name__ == "__main__":
    main()
