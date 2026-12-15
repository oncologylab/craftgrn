from pathlib import Path

import pandas as pd
import pytest

import craftgrn as cg


def test_create_and_reload(example: Path, tmp_path: Path) -> None:
    obj = cg.create_craftgrn_object(example / "metadata.tsv", tmp_path / "p")
    assert obj.genome == "hg38" and obj.fasta is None
    assert (tmp_path / "p" / "craftgrn.json").exists()
    again = cg.load_craftgrn_object(tmp_path / "p")
    pd.testing.assert_frame_equal(obj.metadata, again.metadata)
    assert "Module 1 inputs: ATAC 2, H3K27ac 1" in cg.summarize_object(obj, print_out=False)


def test_bad_metadata(example: Path) -> None:
    md = pd.read_csv(example / "metadata.tsv", sep="\t", dtype=str, keep_default_na=False)
    bad = md.assign(assay=md.assay.replace("ATAC", "atac"))
    with pytest.raises(ValueError, match="unknown value"):
        cg.create_craftgrn_object(bad, "unused", base_dir=example)
    with pytest.raises(ValueError, match="missing required"):
        cg.create_craftgrn_object(md.drop(columns="genome"), "unused", base_dir=example)
    mixed = md.copy()
    mixed.loc[0, "genome"] = "mm10"
    with pytest.raises(ValueError, match="one genome"):
        cg.create_craftgrn_object(mixed, "unused", base_dir=example)
    with pytest.raises(FileNotFoundError):
        cg.create_craftgrn_object(md.assign(path="nope.bed"), "unused", base_dir=example)


def test_list_tfbs_models() -> None:
    m = cg.list_tfbs_models("hg38", "ATAC")
    assert len(m) > 0 and set(m.input) == {"ATAC"}
    assert list(m.columns) == [
        "tf", "input", "model", "training_tier", "held_out_auprc", "held_out_test", "auto_pick",
        "features", "cutoff_p50", "cutoff_p60", "cutoff_p70", "cutoff_note", "bytes",
    ]  # fmt: skip
    assert set(m.model) <= {"craftgrn", "alphagenome", "fallback"}  # empty model store
    # one auto pick per TF; it is never AlphaGenome (that needs a key)
    picks = m[m.auto_pick]
    assert not picks.tf.duplicated().any() and set(picks.tf) == set(m.tf)
    assert "alphagenome" not in set(picks.model)
    # within a TF, scored rows come first, best first
    for _, g in m[m.model == "craftgrn"].groupby("tf"):
        assert len(g) == 1
    c = m[m.tf == "CTCF"]
    assert c.model.iloc[0] == "craftgrn" and c.auto_pick.iloc[0] and c.held_out_auprc.notna().iloc[0]
    # empty note = cutoffs at every target precision; a missing cutoff always carries a note
    mod = m[m.model == "craftgrn"]
    full = mod[["cutoff_p50", "cutoff_p60", "cutoff_p70"]].notna().all(axis=1)
    assert ((mod.cutoff_note == "") == full).all()
    with pytest.raises(ValueError):
        cg.list_tfbs_models("hg19")


def test_motif_feature_lines_name_their_matrix() -> None:
    from craftgrn.tfbs.registry import registry

    parts = {"ATAC": "A", "DNase": "A", "H3K27ac": "K", "ATAC+H3K27ac": "AK"}
    for g in ("hg38", "mm10"):
        r = registry(g)
        model = r.kind == "model"
        need = ~model | (r.features + ";" + r.prior_features).str.contains("f_pwm|f_dn")
        for u in "AK":
            miss = need & model & r.input.map(parts).str.contains(u) & (r[f"motif_{u}"] == "")
            assert not miss.any(), (g, u, (r.tf[miss] + " " + r.input[miss]).tolist())
        fb = ~model & (r.motif_A == "") & (r.motif_K == "")
        assert not fb.any(), (g, (r.tf[fb] + " " + r.input[fb]).tolist())
