from pathlib import Path

import pandas as pd
import pytest
from scipy.stats import wilcoxon

import craftgrn as cg
from craftgrn.tfbs.model_folder import wilcox_exact
from craftgrn.tfbs.registry import TFBSModel, load_model_dir
from craftgrn.tfbs.tf_names import check_tf_names

P = dict(num_leaves=7, learning_rate=0.1, n_estimators=30)
MULTI = cg.TrainingConfig(grid=[P], default_params=P, use_motif=False)


def test_several_tfs_folder(example: Path, tmp_path: Path) -> None:
    obj = cg.create_craftgrn_object(example / "metadata_training.tsv", tmp_path / "proj")
    out = tmp_path / "my_models"
    s = cg.train_tfbs_model(obj, ["GATA1", "SCL", "CTCF", "NOPE"], config=MULTI, out_dir=out)
    assert list(s.tf) == ["GATA1", "TAL1", "CTCF", "NOPE"]
    assert list(s.status) == ["trained", "trained", "no model", "error"]
    assert list(s.beats_random_tf[:2]) == ["n too small (n = 2; needs 6)"] * 2
    assert "not enough data" in s.reason[2]
    assert "TFs with training files: CTCF, GATA1, TAL1" in s.reason[3]
    assert (out / "summary.tsv").exists()
    assert (out / "GATA1" / "model.json").exists() and (out / "TAL1" / "model.json").exists()
    assert not (out / "CTCF" / "model.json").exists()
    ck = pd.read_csv(out / "GATA1" / "checks.tsv", sep="\t")
    assert list(ck.check) == ["enough data", "beats random TF", "same genome and data type", "ready-made model"]
    assert list(ck.result[[0, 2, 3]]) == ["yes", "yes", "shown"]
    assert sorted(load_model_dir(out, "hg38")) == ["GATA1", "TAL1"]
    pr = cg.predict_tfbs(obj, models=out, tfs=["GATA1", "TAL1"], verbose=False)
    assert set(pr.tfbs.tf) == {"GATA1", "TAL1"}
    with pytest.raises(ValueError, match="hg38"):
        load_model_dir(out, "mm10")


def test_one_tf_returns_model(example: Path, tmp_path: Path) -> None:
    obj = cg.create_craftgrn_object(example / "metadata_training.tsv", tmp_path / "proj")
    m = cg.train_tfbs_model(obj, "GATA1", config=MULTI, evaluate=False)
    assert isinstance(m, TFBSModel)


def test_wilcox_exact_matches_scipy() -> None:
    d = [1.5, -0.3, 2.1, 2.2, 0.7, 0.1, -1]
    assert wilcox_exact(d) == pytest.approx(wilcoxon(d, method="exact").pvalue)


def test_supported_tfs() -> None:
    s = cg.supported_tfs("hg38")
    assert list(s.columns) == [
        "tf", "aliases", "source", "model_inputs", "fallback_inputs", "alphagenome_default",
        "alphagenome_fallback", "training_tier", "performance_tier",
    ]  # fmt: skip
    assert not s.tf.str.upper().duplicated().any()
    assert "ARNTL" in s.aliases[s.tf == "BMAL1"].item()
    assert set(s.training_tier) <= {1, 2, 3, 4}
    a = cg.supported_tfs("hg38", input="ATAC")
    assert (a.model_inputs.str.contains("ATAC") | a.fallback_inputs.str.contains("ATAC")).all()
    m = cg.supported_tfs("mm10")
    assert m.tf[m.tf.str.upper() == "AHR"].item() == "Ahr"
    with pytest.raises(ValueError, match="input"):
        cg.supported_tfs("hg38", input="RNA")


def test_tf_names(example: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    assert check_tf_names(["ARNTL", "ctcf"], "hg38") == ["BMAL1", "CTCF"]
    assert "ARNTL is another name of BMAL1" in capsys.readouterr().out
    with pytest.raises(ValueError, match="did you mean CTCF"):
        check_tf_names(["CTFC"], "hg38")
    assert check_tf_names(["MYTF"], "hg38", extra=["MYTF"]) == ["MYTF"]
    obj = cg.create_craftgrn_object(example / "metadata.tsv", tmp_path / "proj")
    assert check_tf_names(["CTFC"], "hg38", unknown="keep") == ["CTFC"]
    assert "not in the CraftGRN TF list" in capsys.readouterr().out
    assert "EP300" not in set(cg.supported_tfs("hg38").tf)
    with pytest.raises(ValueError, match="EP300 is not in the CraftGRN TF list"):
        check_tf_names(["EP300"], "hg38")
    assert "supported TFs: 1471 of 1471 for ATAC / ATAC+H3K27ac" in cg.summarize_object(obj, print_out=False)
