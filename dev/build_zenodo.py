"""Build the Zenodo upload folder for the shipped models (one uncompressed tar per genome) and shared/models/bundles.tsv.

Usage: python -I dev/build_zenodo.py <archive dir> <out dir> <repo dir>
<archive dir> holds <genome>/<set>/<TF>.tar.gz exactly as listed in shared/models/registry_<genome>.tsv. Every archive is
checked against its registry SHA-256 before it is packed. The tars are deterministic (sorted members, mtime 0, uid / gid 0),
so a rebuild from the same archives gives the same bundle checksum. Nothing is uploaded.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
import tarfile
from pathlib import Path

VERSION = "0.2.3"
GENOMES = ("hg38", "mm10")


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def registry(repo: Path, g: str) -> list[dict[str, str]]:
    with open(repo / "shared" / "models" / f"registry_{g}.tsv", newline="") as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if r["kind"] == "model"]


def main(src: Path, out: Path, repo: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    rows, manifest, n = [], [], {}
    for g in GENOMES:
        reg = sorted(registry(repo, g), key=lambda r: r["archive"])
        name = f"craftgrn-models-{VERSION}-{g}.tar"
        tmp = out / (name + ".tmp")
        with tarfile.open(tmp, "w", format=tarfile.PAX_FORMAT) as t:
            for r in reg:
                f = src / r["archive"]
                got = sha256(f)
                if got != r["sha256"] or f.stat().st_size != int(r["bytes"]):
                    raise SystemExit(f"{r['archive']}: sha256 / size differ from the registry")
                ti = t.gettarinfo(str(f), arcname=r["archive"])
                ti.mtime, ti.uid, ti.gid, ti.uname, ti.gname, ti.mode = 0, 0, 0, "", "", 0o644
                with open(f, "rb") as fh:
                    t.addfile(ti, fh)
                manifest.append((md5(f), r["sha256"], r["archive"]))
        tmp.replace(out / name)
        n[g] = len(reg)
        rows.append(dict(file=name, genome=g, sha256=sha256(out / name), bytes=str((out / name).stat().st_size)))
    with open(repo / "shared" / "models" / "bundles.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, ["file", "genome", "sha256", "bytes"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(out / "MANIFEST.md5", "w") as fh:
        fh.write("# md5  sha256  path (bundles first, then every model archive inside them)\n")
        for r in rows:
            fh.write(f"{md5(out / r['file'])}  {r['sha256']}  {r['file']}\n")
        for m, s, a in manifest:
            fh.write(f"{m}  {s}  {a}\n")
    meta = {
        "metadata": {
            "title": f"CraftGRN Module 1 (CraftTFBS) per-TF binding models, version {VERSION}",
            "upload_type": "dataset",
            "version": VERSION,
            "creators": [{"name": "Li, Yaoxiang"}],
            "license": "cc-by-4.0",
            "description": (
                "Pre-trained per-TF transcription factor binding-site models (LightGBM, text format) used by the craftgrn "
                "R and Python packages (predict_tfbs). One uncompressed tar per genome holds one .tar.gz per model "
                "(model.json card, model text, optional TF prior table and motif matrix); the packages download a "
                "genome's bundle on first use and verify it and every model by SHA-256. "
                f"Models: hg38 {n['hg38']}, mm10 {n['mm10']}. Motif matrices come from JASPAR 2024 (CC BY 4.0) and "
                "HOCOMOCO v13 (WTFPL); see MODEL_CARD.md. Citation: Manuscript in preparation."
            ),
            "keywords": ["transcription factor binding", "ATAC-seq", "ChIP-seq", "gene regulatory network"],
        }
    }
    (out / "zenodo_metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    for r in rows:
        print(r["file"], r["bytes"], r["sha256"])


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
