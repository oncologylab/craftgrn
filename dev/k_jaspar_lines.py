"""List H3K27ac-part (K) model lines trained with a JASPAR matrix although the motif library has a HOCOMOCO matrix
for the TF (user decision 2026-12-10, option b: serve the trained matrix, no retrain), and add the registry note.

Usage: python -I dev/k_jaspar_lines.py <repo dir>   (idempotent; writes dev/k_jaspar_trained_lines.tsv)
"""

import csv
import sys
from pathlib import Path

NOTE = "K: trained with JASPAR matrix; HOCOMOCO retrain planned for a later release"


def main(repo: Path) -> None:
    out = []
    for g in ("hg38", "mm10"):
        hoc = set()
        for line in open(repo / "shared" / "motifs" / f"{g}.jaspar"):
            if line.startswith(">"):
                mid, tf = line[1:].rstrip("\n").split("\t")
                if ".H13" in mid:
                    hoc.add(tf.upper())
        p = repo / "shared" / "models" / f"registry_{g}.tsv"
        with open(p, newline="") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            cols, rows = rd.fieldnames, list(rd)
        n = 0
        for r in rows:
            if r["kind"] == "model" and r["motif_K"].startswith("JASPAR:") and r["tf"].upper() in hoc:
                n += 1
                out.append(dict(genome=g, tf=r["tf"], input=r["input"], model_set=r["model_set"], motif_K=r["motif_K"]))
                if NOTE not in r["motif_flags"]:
                    r["motif_flags"] = f"{r['motif_flags']}; {NOTE}" if r["motif_flags"] else NOTE
        with open(p, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(g, n)
    with open(repo / "dev" / "k_jaspar_trained_lines.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, ["genome", "tf", "input", "model_set", "motif_K"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
