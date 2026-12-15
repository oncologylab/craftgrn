import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from scipy.stats import wilcoxon
from typer.testing import CliRunner

import craftgrn as cg
from craftgrn.cli.main import app
from craftgrn.tfbs import choose
from craftgrn.tfbs.model_folder import wilcox_exact
from craftgrn.tfbs.tf_names import check_tf_names

P = dict(num_leaves=7, learning_rate=0.1, n_estimators=30)
MULTI = cg.TrainingConfig(grid=[P], default_params=P, use_motif=False)
P2 = dict(num_leaves=3, learning_rate=0.05, n_estimators=5)
OTHER = cg.TrainingConfig(grid=[P2], default_params=P2, use_motif=False)


def _store() -> Path:
    return Path(os.environ["CRAFTGRN_MODEL_STORE"]) / "hg38"


@pytest.fixture()
def no_ready_made(monkeypatch: pytest.MonkeyPatch) -> None:
    """Offline: only your models are candidates (the ready-made ones would need the model download)."""
    monkeypatch.setattr(choose, "ready_made", lambda *a, **k: [])


def test_several_tfs_into_the_store(example: Path, tmp_path: Path, no_ready_made: None) -> None:
    table = example / "metadata_training.tsv"
    s = cg.train_local_tfbs_model(table, ["GATA1", "SCL", "CTCF", "NOPE"], "two", config=MULTI)
    assert list(s.tf) == ["GATA1", "TAL1", "CTCF", "NOPE"]
    assert list(s.model) == ["GATA1_two", "TAL1_two", "", ""]
    assert list(s.status) == ["trained", "trained", "no model", "error"]
    assert list(s.beats_random_tf[:2]) == ["n too small (n = 2; needs 6)"] * 2
    assert "not enough data" in s.reason[2] and "nothing stored" in s.reason[2]
    assert "TFs with training files: CTCF, GATA1, TAL1" in s.reason[3]
    assert sorted(p.name for p in _store().iterdir()) == ["GATA1_two", "TAL1_two"]
    ck = pd.read_csv(_store() / "GATA1_two" / "checks.tsv", sep="\t")
    assert list(ck.check) == ["enough data", "beats random TF", "same genome and data type", "ready-made model"]
    assert list(ck.result[[0, 2, 3]]) == ["yes", "yes", "shown"]
    one = pd.read_csv(_store() / "GATA1_two" / "summary.tsv", sep="\t", keep_default_na=False)
    assert list(one.model) == ["GATA1_two"]
    obj = cg.create_craftgrn_object(table, tmp_path / "proj")
    pr = cg.predict_tfbs(obj, tfs=["GATA1", "TAL1"], verbose=False).tfbs
    assert set(pr.tf) == {"GATA1", "TAL1"} and set(pr.source) == {"GATA1_two", "TAL1_two"}
    assert set(pr.chosen_by) == {"auto"}
    with pytest.raises(ValueError, match="already exists"):  # stops before training anything
        cg.train_local_tfbs_model(table, ["TAL1", "GATA1"], "two", config=MULTI)


def test_one_tf_errors_are_raised(example: Path) -> None:
    with pytest.raises(ValueError, match="not enough data"):
        cg.train_local_tfbs_model(example / "metadata_training.tsv", "CTCF", "one", config=MULTI)
    assert not _store().exists() or not any(_store().iterdir())


def _two_models(example: Path) -> dict[str, float]:
    table = example / "metadata_training.tsv"
    cg.train_local_tfbs_model(table, "GATA1", "a", config=MULTI)
    cg.train_local_tfbs_model(table, "GATA1", "b", config=OTHER)
    return {n: json.loads((_store() / n / "model.json").read_text())["held_out_auprc"] for n in ("GATA1_a", "GATA1_b")}


def test_auto_pick_by_held_out_score(example: Path, tmp_path: Path, no_ready_made: None, capsys) -> None:  # type: ignore[no-untyped-def]
    ho = _two_models(example)
    best = max(ho, key=lambda k: ho[k])
    m = cg.list_tfbs_models("hg38", tfs=["GATA1"])
    assert (m.groupby("input").auto_pick.sum() == 1).all()
    mine = m[(m.input == "ATAC") & m.model.str.startswith("GATA1_")]
    assert list(mine.model) == sorted(ho, key=lambda k: -ho[k])
    obj = cg.create_craftgrn_object(example / "metadata_training.tsv", tmp_path / "proj")
    capsys.readouterr()
    t = cg.predict_tfbs(obj, tfs=["GATA1"]).tfbs
    out = capsys.readouterr().out
    assert f"{best} picked by held-out TF-specific AUPRC" in out and "different tests" in out
    assert set(t.source) == {best} and set(t.chosen_by) == {"auto"}


def test_auto_pick_on_evaluation_rows(example: Path, tmp_path: Path, no_ready_made: None, capsys) -> None:  # type: ignore[no-untyped-def]
    _two_models(example)
    md = pd.read_csv(example / "metadata_training.tsv", sep="\t", dtype=str, keep_default_na=False)
    md.loc[(md.tf == "GATA1") & (md.sample_id == "B"), "role"] = "evaluation"
    obj = cg.create_craftgrn_object(md, tmp_path / "proj", base_dir=example)
    ev = {n: cg.evaluate_tfbs(obj, ["GATA1"], models={"GATA1": n}, random_tf=False) for n in ("GATA1_a", "GATA1_b")}
    auprc = {n: float(r.tf_specific_auprc[r.sample_id == "B"].item()) for n, r in ev.items()}
    best = max(auprc, key=lambda k: auprc[k])
    capsys.readouterr()
    t = cg.predict_tfbs(obj, tfs=["GATA1"]).tfbs
    out = capsys.readouterr().out
    assert f"GATA1 (ATAC+H3K27ac): {best} picked, TF-specific AUPRC" in out
    assert "on your evaluation data (n = 1" in out
    b = t[t.sample_id == "B"]  # sample B is ATAC+H3K27ac, the data type of the evaluation rows
    assert set(b.source) == {best} and set(t.chosen_by) == {"auto"}


def test_preference_order(example: Path, tmp_path: Path, no_ready_made: None) -> None:
    _two_models(example)
    md = pd.read_csv(example / "metadata_training.tsv", sep="\t", dtype=str, keep_default_na=False)
    md.loc[len(md)] = ["models", "", "", "", "hg38", "model", "GATA1", "model", "GATA1_a", ""]
    obj = cg.create_craftgrn_object(md, tmp_path / "proj", base_dir=example)
    assert "samples: 2;" in cg.summarize_object(obj, print_out=False)
    row = cg.predict_tfbs(obj, tfs=["GATA1"], verbose=False).tfbs
    assert set(row.source) == {"GATA1_a"} and set(row.chosen_by) == {"user"}
    arg = cg.predict_tfbs(obj, tfs=["GATA1"], models={"GATA1": "GATA1_b"}, verbose=False).tfbs
    assert set(arg.source) == {"GATA1_b"} and set(arg.chosen_by) == {"user"}
    with pytest.raises(ValueError, match="AlphaGenome"):
        cg.predict_tfbs(obj, tfs=["GATA1"], models={"GATA1": "alphagenome"}, verbose=False)
    with pytest.raises(ValueError, match="give them by TF"):
        cg.predict_tfbs(obj, tfs=["GATA1"], models="GATA1_a", verbose=False)
    with pytest.raises(ValueError, match="a model row's file_type"):
        bad = md.copy()
        bad.loc[len(bad) - 1, "file_type"] = "bed"
        cg.create_craftgrn_object(bad, tmp_path / "bad", base_dir=example)


def test_cli_train_list_predict_remove(training_metadata: Path, tmp_path: Path, no_ready_made: None) -> None:
    run = CliRunner()
    table = str(training_metadata)
    r = run.invoke(app, ["tfbs", "train", "--table", table, "--tfs", "GATA1", "--name", "cli"])
    assert r.exit_code == 0, r.output
    assert "GATA1: trained -> GATA1_cli" in r.output
    r = run.invoke(app, ["tfbs", "train", "--table", table, "--tfs", "GATA1", "--name", "cli"])
    assert r.exit_code != 0 and "already exists" in str(r.exception)
    r = run.invoke(app, ["models", "list", "--genome", "hg38", "--input", "ATAC"])
    assert r.exit_code == 0 and "GATA1_cli" in r.output and r.output.startswith("tf\tinput\tmodel")
    proj = tmp_path / "proj"
    assert run.invoke(app, ["init", "--metadata", table, "--output", str(proj)]).exit_code == 0
    r = run.invoke(app, ["tfbs", "predict", "-p", str(proj), "--tfs", "GATA1", "--models", "GATA1=GATA1_cli"])
    assert r.exit_code == 0, r.output
    t = pd.read_csv(proj / "tfbs_predictions.tsv.gz", sep="\t")
    assert set(t.source) == {"GATA1_cli"} and set(t.chosen_by) == {"user"}
    r = run.invoke(app, ["tfbs", "predict", "-p", str(proj), "--models", "GATA1"])
    assert r.exit_code != 0 and "TF=MODEL" in r.output
    r = run.invoke(app, ["models", "remove", "GATA1_cli"])
    assert r.exit_code == 0 and not (_store() / "GATA1_cli").exists()
    assert "combine" not in run.invoke(app, ["tfbs", "--help"]).output


def test_load_question_is_silent(tmp_path: Path) -> None:
    from craftgrn.core import prompt

    asked: list[str] = []
    assert prompt.ask_download(ask=asked.append) == {} and asked == []  # pytest is running
    env = {**os.environ, "HOME": str(tmp_path), "XDG_DATA_HOME": str(tmp_path / "d"), "CRAFTGRN_CACHE": str(tmp_path)}
    env.pop("CRAFTGRN_NO_PROMPT", None)
    code = "import craftgrn, sys; sys.stdout.write('ok')"
    r = subprocess.run([sys.executable, "-c", code], env=env, input="y\n", capture_output=True, text=True, timeout=120)
    assert r.stdout == "ok" and "Download" not in r.stdout + r.stderr  # a script is never asked
    assert not (tmp_path / "d" / "R" / "craftgrn" / "download_prompt.tsv").exists()


def test_load_question_once(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    from craftgrn.core import prompt
    from craftgrn.tfbs import registry

    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "d"))
    monkeypatch.setenv("CRAFTGRN_CACHE", str(tmp_path / "c"))
    got: list[str] = []
    monkeypatch.setattr(registry, "download_tfbs_models", lambda g: got.append(g))
    asked: list[str] = []
    answers = iter(["y", ""])

    def ask(q: str) -> str:
        asked.append(q)
        return next(answers)

    assert prompt.ask_download(ask=ask, force=True) == {"hg38": "yes", "mm10": "no"}
    assert "human models (352 MB)" in asked[0] and "mouse models (92 MB)" in asked[1] and got == ["hg38"]
    assert prompt.ask_download(ask=ask, force=True) == {} and len(asked) == 2  # never asked again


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


def test_model_row_for_one_data_type(example: Path, tmp_path: Path, no_ready_made: None) -> None:
    ho = _two_models(example)
    auto = max(ho, key=lambda k: ho[k])
    md = pd.read_csv(example / "metadata_training.tsv", sep="\t", dtype=str, keep_default_na=False)
    md.loc[len(md)] = ["models", "", "", "", "hg38", "model", "GATA1", "ATAC", "GATA1_a", ""]
    obj = cg.create_craftgrn_object(md, tmp_path / "proj", base_dir=example)
    t = cg.predict_tfbs(obj, tfs=["GATA1"], verbose=False).tfbs
    a = t[t.sample_id == "A"]  # ATAC: the row applies
    b = t[t.sample_id == "B"]  # ATAC+H3K27ac: picked automatically
    assert set(a.source) == {"GATA1_a"} and set(a.chosen_by) == {"user"}
    assert set(b.source) == {auto} and set(b.chosen_by) == {"auto"}


def test_model_rows_may_not_choose_per_sample(example: Path, tmp_path: Path, no_ready_made: None) -> None:
    _two_models(example)
    md = pd.read_csv(example / "metadata_training.tsv", sep="\t", dtype=str, keep_default_na=False)
    md.loc[len(md)] = ["A", "", "", "", "hg38", "model", "GATA1", "model", "GATA1_a", ""]
    md.loc[len(md)] = ["B", "", "", "", "hg38", "model", "GATA1", "model", "GATA1_b", ""]
    with pytest.raises(ValueError, match="not per sample"):
        cg.create_craftgrn_object(md, tmp_path / "proj", base_dir=example)
    ok = md.copy()  # the same two rows for different data types are fine
    ok.loc[len(ok) - 2, "file_type"] = "ATAC"
    ok.loc[len(ok) - 1, "file_type"] = "ATAC+H3K27ac"
    obj = cg.create_craftgrn_object(ok, tmp_path / "ok", base_dir=example)
    t = cg.predict_tfbs(obj, tfs=["GATA1"], verbose=False).tfbs
    assert set(t.source[t.sample_id == "A"]) == {"GATA1_a"}
    assert set(t.source[t.sample_id == "B"]) == {"GATA1_b"} and set(t.chosen_by) == {"user"}
