"""Make the GATA1 and TAL1 peak files of the example data (shared/example/cell{A,B}_{gata1,tal1}_chip.narrowPeak).

Made-up peaks, like the CTCF ones: each TF binds about a quarter of the ATAC peaks of each cell (TAL1 shares most of
its sites with GATA1), plus a few peaks outside open chromatin. Seeded, so the files are reproducible. They give the
multi-TF training example (metadata_training.tsv) enough bound and unbound regions per TF.

Usage: python dev/make_example_tfs.py
"""

from __future__ import annotations

import random
from pathlib import Path

EX = Path(__file__).resolve().parents[1] / "shared" / "example"


def _peaks(path: Path) -> list[tuple[str, int, int]]:
    return [(f[0], int(f[1]), int(f[2])) for f in (line.split("\t") for line in path.read_text().splitlines())]


def _write(path: Path, sites: list[tuple[str, int, int]], rng: random.Random) -> None:
    order = {"chr1": 1, "chr2": 2, "chr3": 3}
    rows = []
    for c, s, e in sorted(sites, key=lambda x: (order[x[0]], x[1])):
        mid = (s + e) // 2
        w = rng.randint(140, 260)
        rows.append((c, max(0, mid - w // 2), mid + w // 2, round(rng.uniform(8, 80), 3)))
    path.write_text("".join(f"{c}\t{s}\t{e}\tpeak{i}\t0\t.\t{v}\t-1\t-1\t-1\n" for i, (c, s, e, v) in enumerate(rows)))


def main() -> None:
    for cell, seed in (("A", 11), ("B", 12)):
        rng = random.Random(seed)
        atac = _peaks(EX / f"cell{cell}_atac.narrowPeak")
        gata1 = rng.sample(atac, 100)
        tal1 = rng.sample(gata1, 70) + rng.sample([p for p in atac if p not in gata1], 30)
        closed = [(c, s + 5000, e + 5000) for c, s, e in rng.sample(atac, 20)]
        _write(EX / f"cell{cell}_gata1_chip.narrowPeak", gata1 + closed[:10], rng)
        _write(EX / f"cell{cell}_tal1_chip.narrowPeak", tal1 + closed[10:], rng)


if __name__ == "__main__":
    main()
