"""Speed test: one ATAC sample (~100k peaks) x 50 TFs with shipped models (maintainer tool).

usage: python dev/speed.py PEAKS.bed FASTA BUNDLE_DIR OUT_DIR [N_TFS] [THREADS]
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import pandas as pd

import craftgrn as cg


def main() -> None:
    bed, fasta, bundle, out = sys.argv[1:5]
    n = int(sys.argv[5]) if len(sys.argv) > 5 else 50
    th = int(sys.argv[6]) if len(sys.argv) > 6 else 1
    md = pd.DataFrame(
        [
            dict(sample_id="S", condition="", cell_type="", replicate="", genome="hg38", assay="ATAC", tf="",
                 file_type="bed", path=bed, role="input"),
            dict(sample_id="ref", condition="", cell_type="", replicate="", genome="hg38", assay="reference", tf="",
                 file_type="fasta", path=fasta, role="input"),
        ]
    )
    reg = cg.list_tfbs_models("hg38", "ATAC")
    tfs = sorted(reg[reg.model == "craftgrn"].tf)[:: max(1, len(reg) // n)][:n]
    t0 = time.perf_counter()
    obj = cg.create_craftgrn_object(md, out)
    obj = cg.predict_tfbs(obj, tfs, model_dir=bundle, cache=Path(out) / "cache", threads=th, verbose=False)
    dt = time.perf_counter() - t0
    assert obj.tfbs is not None
    print(f"regions {obj.tfbs.groupby('tf').size().iloc[0]} TFs {obj.tfbs.tf.nunique()} seconds {dt:.1f}")
    obj.tfbs[["tf", "chrom", "start", "end", "binding_score"]].to_csv(Path(out) / "speed_py.tsv.gz", sep="\t",
                                                                       index=False)
    Path(out, "tfs.txt").write_text("\n".join(tfs) + "\n")


if __name__ == "__main__":
    main()
