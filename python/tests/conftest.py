from __future__ import annotations

import os
import random
import shutil
import tempfile
from pathlib import Path

import pandas as pd
import pytest

from craftgrn.core.resources import shared_path

# Tests (and docstring examples run by them) never touch the user's real model store.
os.environ["CRAFTGRN_MODEL_STORE"] = tempfile.mkdtemp(prefix="craftgrn_store_")


@pytest.fixture(autouse=True)
def clean_store(monkeypatch: pytest.MonkeyPatch, tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Each test starts with an empty model store of its own."""
    d = tmp_path_factory.mktemp("store")
    monkeypatch.setenv("CRAFTGRN_MODEL_STORE", str(d))
    return d


@pytest.fixture(scope="session")
def example() -> Path:
    return shared_path("example")


@pytest.fixture(scope="session")
def fasta(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Random 1 Mb sequences for chr1-chr3 (seeded), enough for the example peaks."""
    rng = random.Random(7)
    p = tmp_path_factory.mktemp("genome") / "toy.fa"
    with open(p, "w") as fh:
        for c in ("chr1", "chr2", "chr3"):
            s = "".join(rng.choice("ACGT") for _ in range(1_000_000))
            fh.write(f">{c}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i : i + 60] + "\n")
    return p


@pytest.fixture()
def training_metadata(tmp_path: Path, example: Path, fasta: Path) -> Path:
    md = pd.read_csv(example / "metadata_training.tsv", sep="\t", dtype=str, keep_default_na=False)
    for f in md.path:
        shutil.copy(example / f, tmp_path / f)
    md.loc[md.assay == "TF_ChIP", "role"] = "training_label"
    md.loc[len(md)] = ["ref", "", "", "", "hg38", "reference", "", "fasta", str(fasta), "input"]
    out = tmp_path / "metadata.tsv"
    md.to_csv(out, sep="\t", index=False)
    return out
