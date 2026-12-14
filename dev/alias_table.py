"""Build shared/models/aliases_<genome>.tsv (other names of the TFs CraftGRN supports) and tf_list_<genome>.txt.

tf_list_<genome>.txt = the CraftGRN TF list (TF_simplified.txt, 1,639 human TFs; mouse = MGI orthologs) minus the
genes the user removed as non-TFs on 2026-12-09; supported_tfs() marks each supported factor in_tf_list yes / no.

supported_tfs() shows them, and predict_tfbs() / train_tfbs_model() turn an alias into the official name.
Sources: human = HGNC complete set (alias_symbol + prev_symbol); mouse = org.Mm.eg.db ALIAS table.
Kept: aliases of a supported TF (registry or AlphaGenome table) that are not the current symbol of any gene and not
the name of another supported TF. An alias of several supported TFs is kept once per TF (it is then ambiguous and
the package asks the user to choose).

Usage: python dev/alias_table.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
M1 = Path("/data/homes/yl814/craftgrn-test/module1")
HGNC = M1 / "figure1_coverage/motif_recount_20261214/downloads_20261214/hgnc_complete_set.txt"
MGI = M1 / "step1f_more_chip/inventory/alias_org.Mm.eg.db.tsv"
TF_LIST = M1 / "chip_library_and_raw_reads/master/tf_list_resolved.csv"
NON_TF = Path("/data/homes/yl814/episcope_test/tfbs_chip_catalogue/non_tf_removal_2026-12-09/non_tf_exclusions.csv")


def _tf_list(genome: str) -> list[str]:
    t = pd.read_csv(TF_LIST, dtype=str, keep_default_na=False)
    t = t[(t.genome == genome) & (t.symbol != "")]
    ex = pd.read_csv(NON_TF, dtype=str, keep_default_na=False)
    ex = set(ex.symbol[ex.genome == genome].str.upper())
    syms = {x for s in t.symbol for x in s.split(";") if x}
    return sorted({s for s in syms if s.upper() not in ex}, key=str.upper)


def _official(genome: str) -> dict[str, str]:
    """Upper-case name -> official spelling of every supported TF (mouse: MGI case when a variant has it)."""
    names: set[str] = set()
    for f in (f"registry_{genome}.tsv", f"alphagenome_{genome}.tsv"):
        names |= set(pd.read_csv(ROOT / "shared/models" / f, sep="\t", dtype=str, keep_default_na=False).tf)
    out: dict[str, str] = {}
    for n in sorted(names):
        k = n.upper()
        if k not in out or (out[k] == out[k].upper() and n != n.upper()):
            out[k] = n
    return out


def _pairs(genome: str) -> tuple[pd.DataFrame, set[str]]:
    """(symbol, alias) pairs and the set of all current gene symbols (upper case)."""
    if genome == "hg38":
        h = pd.read_csv(HGNC, sep="\t", dtype=str, keep_default_na=False)
        h = h[h.status == "Approved"]
        rows = []
        for sym, a, p in zip(h.symbol, h.alias_symbol, h.prev_symbol):
            for x in (a + "|" + p).split("|"):
                if x.strip('"').strip():
                    rows.append((sym, x.strip('"').strip()))
        return pd.DataFrame(rows, columns=["symbol", "alias"]), set(h.symbol.str.upper())
    m = pd.read_csv(MGI, sep="\t", dtype=str, keep_default_na=False)
    return m.rename(columns={"SYMBOL": "symbol", "ALIAS": "alias"}), set(m.SYMBOL.str.upper())


def main() -> None:
    for g in ("hg38", "mm10"):
        off = _official(g)
        pairs, symbols = _pairs(g)
        pairs = pairs[pairs.symbol.str.upper().isin(off)].copy()
        pairs["tf"] = pairs.symbol.str.upper().map(off)
        au = pairs.alias.str.upper()
        pairs = pairs[~au.isin(symbols) & ~au.isin(off) & (au != pairs.symbol.str.upper())]
        pairs = pairs[pairs.alias.map(str.isascii)]  # shipped tables stay ASCII (HNF1alpha-style names dropped)
        out = pairs[["alias", "tf"]].drop_duplicates()
        out = out.assign(k=out.alias.str.upper()).drop_duplicates(["k", "tf"]).drop(columns="k")
        out = out.sort_values(["tf", "alias"], key=lambda s: s.str.upper(), kind="stable")
        out.insert(0, "genome", g)
        path = ROOT / "shared/models" / f"aliases_{g}.tsv"
        out.to_csv(path, sep="\t", index=False)
        tl = _tf_list(g)
        # a supported TF whose other name is on the list (e.g. mouse T -> TBXT) counts as on the list
        tu = {x.upper() for x in tl}
        tl = sorted(set(tl) | set(out.tf[out.alias.str.upper().isin(tu) & ~out.tf.str.upper().isin(tu)]), key=str.upper)
        (ROOT / "shared/models" / f"tf_list_{g}.txt").write_text("\n".join(tl) + "\n")
        print(f"tf_list_{g}.txt: {len(tl)} TFs")
        amb = out.alias.str.upper().duplicated(keep=False).sum()
        print(f"{path.name}: {len(out)} aliases of {out.tf.nunique()} TFs ({amb} lines ambiguous)")


if __name__ == "__main__":
    main()
