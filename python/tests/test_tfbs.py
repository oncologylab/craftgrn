import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import craftgrn as cg

SMALL = cg.TrainingConfig(grid=[dict(num_leaves=7, learning_rate=0.1, n_estimators=30)])


def _model(name: str, genome: str = "hg38") -> Path:
    return Path(os.environ["CRAFTGRN_MODEL_STORE"]) / genome / name


def test_train_store_predict_evaluate_export(training_metadata: Path, tmp_path: Path) -> None:
    s = cg.train_local_tfbs_model(training_metadata, "GATA1", "t1", SMALL)
    assert list(s.model) == ["GATA1_t1"] and list(s.status) == ["trained"]
    d = _model("GATA1_t1")
    card = json.loads((d / "model.json").read_text())
    assert card["source"] == "local" and card["features"] == ["f_atac", "f_pwm"] and card["name"] == "GATA1_t1"
    assert card["params"] == SMALL.grid[0] and len(card["held_out"]) == 2 and card["held_out_auprc"] is not None
    assert {"checks.tsv", "held_out.tsv", "summary.tsv", "start_model.txt"} <= {f.name for f in d.iterdir()}
    m = cg.list_tfbs_models("hg38", tfs=["GATA1"])
    mine = m[m.model == "GATA1_t1"]
    assert len(mine) == 1 and mine.training_tier.item() == 2 and mine.held_out_auprc.item() == card["held_out_auprc"]
    obj = cg.create_craftgrn_object(training_metadata, tmp_path / "proj")
    obj = cg.predict_tfbs(obj, ["GATA1"], models={"GATA1": "GATA1_t1"}, verbose=False)
    t = obj.tfbs
    assert list(t.columns) == [
        "sample_id", "tf", "chrom", "start", "end", "binding_score", "binding_call",
        "model", "input", "source", "chosen_by",
    ]  # fmt: skip
    assert set(t.source) == {"GATA1_t1"} and set(t.chosen_by) == {"user"}
    assert set(t.sample_id) == {"A", "B"} and set(t.input) == {"ATAC", "ATAC+H3K27ac"}
    assert t.binding_call.isna().all() and np.isfinite(t.binding_score).all()
    again = cg.load_craftgrn_object(tmp_path / "proj")
    assert again.tfbs is not None and np.allclose(again.tfbs.binding_score, t.binding_score)
    files = cg.export_tfbs(obj, tmp_path / "bed")
    assert len(files) == 2 and json.loads((tmp_path / "bed" / "tfbs_export.json").read_text())["files"]
    by_path = cg.predict_tfbs(obj, ["GATA1"], models={"GATA1": d}, verbose=False).tfbs
    assert np.array_equal(by_path.binding_score.to_numpy(), t.binding_score.to_numpy())
    card["cutoff_p70"] = float(np.median(t.binding_score))
    (d / "model.json").write_text(json.dumps(card))
    t7 = cg.predict_tfbs(obj, ["GATA1"], models={"GATA1": "gata1_T1"}, target_precision=0.7, verbose=False).tfbs
    want = np.where(t7.binding_score >= card["cutoff_p70"], "bound", "unbound")
    assert (t7.binding_call.to_numpy() == want).all()
    with pytest.raises(ValueError, match="target_precision"):
        cg.predict_tfbs(obj, ["GATA1"], models={"GATA1": "GATA1_t1"}, target_precision=0.65)
    with pytest.raises(ValueError, match="GATA1_t1"):  # an unknown name lists your models
        cg.predict_tfbs(obj, ["GATA1"], models={"GATA1": "GATA1_nope"}, verbose=False)


def test_names_overwrite_and_remove(training_metadata: Path) -> None:
    a = cg.train_local_tfbs_model(training_metadata, "GATA1", "dup", SMALL, evaluate=False)
    first = (_model("GATA1_dup") / "start_model.txt").read_text()
    with pytest.raises(ValueError, match="GATA1_dup already exists"):
        cg.train_local_tfbs_model(training_metadata, "GATA1", "dup", SMALL, evaluate=False)
    b = cg.train_local_tfbs_model(training_metadata, "GATA1", "dup", SMALL, evaluate=False, overwrite=True)
    assert list(a.model) == list(b.model) == ["GATA1_dup"]
    assert (_model("GATA1_dup") / "start_model.txt").read_text() == first  # training is deterministic
    assert not [p for p in _model("GATA1_dup").parent.iterdir() if p.name.startswith(".tmp_")]
    for bad in ("craftgrn", "AlphaGenome", "fallback", "has space", "", "_x"):
        with pytest.raises(ValueError, match="name"):
            cg.train_local_tfbs_model(training_metadata, "GATA1", bad, SMALL, evaluate=False)
    with pytest.raises(ValueError, match="cannot be deleted"):
        cg.remove_tfbs_model("craftgrn")
    assert cg.remove_tfbs_model("gata1_dup") == _model("GATA1_dup")
    assert not _model("GATA1_dup").exists()
    with pytest.raises(ValueError, match="no model named GATA1_dup"):
        cg.remove_tfbs_model("GATA1_dup")


def test_table_as_data_frame(training_metadata: Path) -> None:
    md = pd.read_csv(training_metadata, sep="\t", dtype=str, keep_default_na=False)
    s = cg.train_local_tfbs_model(md, ["GATA1"], "df", SMALL, evaluate=False, base_dir=training_metadata.parent)
    assert list(s.model) == ["GATA1_df"] and _model("GATA1_df").is_dir()


def test_evaluate_with_local_model(training_metadata: Path, tmp_path: Path) -> None:
    md = pd.read_csv(training_metadata, sep="\t", dtype=str, keep_default_na=False)
    cg.train_local_tfbs_model(training_metadata, "GATA1", "ev", SMALL, evaluate=False)
    md.loc[md.assay == "TF_ChIP", "role"] = "evaluation"
    md.to_csv(tmp_path / "ev.tsv", sep="\t", index=False)
    ev = cg.create_craftgrn_object(tmp_path / "ev.tsv", tmp_path / "ev")
    r = cg.evaluate_tfbs(ev, ["GATA1"], models={"GATA1": "GATA1_ev"})
    assert len(r) == 2 and r.tf_specific_auroc.between(0, 1).all() and set(r.model) == {"GATA1_ev"}


def test_motif_needs_fasta(example: Path, tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="training_label"):
        cg.train_local_tfbs_model(example / "metadata.tsv", "CTCF", "x", SMALL)


def test_bundle_url(monkeypatch: pytest.MonkeyPatch) -> None:
    from craftgrn.tfbs import registry as R

    monkeypatch.delenv("CRAFTGRN_MODEL_URL", raising=False)
    assert R.bundle_url("b.tar") == "https://zenodo.org/records/25209877/files/b.tar?download=1"
    monkeypatch.setenv("CRAFTGRN_MODEL_URL", "https://example.org/m/")
    assert R.bundle_url("b.tar") == "https://example.org/m/b.tar"


def _fake_bundle(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, good: bool) -> Path:
    """A one-model bundle served from a file:// URL; `good=False` lists a wrong bundle checksum."""
    import hashlib
    import io
    import tarfile

    from craftgrn.tfbs import registry as R

    card = io.BytesIO()
    with tarfile.open(fileobj=card, mode="w:gz") as t:
        data = b"{}"
        ti = tarfile.TarInfo("M1/model.json")
        ti.size = len(data)
        t.addfile(ti, io.BytesIO(data))
    srv = tmp_path / "srv"
    srv.mkdir()
    with tarfile.open(srv / "b.tar", "w") as t:
        ti = tarfile.TarInfo("gx/M1.tar.gz")
        ti.size = len(card.getvalue())
        t.addfile(ti, io.BytesIO(card.getvalue()))
    sha = hashlib.sha256((srv / "b.tar").read_bytes()).hexdigest()
    row = pd.DataFrame(dict(file=["b.tar"], genome=["gx"], sha256=[sha if good else "0" * 64], bytes=[1]))
    monkeypatch.setattr(R, "bundles", lambda: row)
    monkeypatch.delenv("CRAFTGRN_MODEL_DIR", raising=False)
    monkeypatch.setenv("CRAFTGRN_MODEL_URL", srv.as_uri())
    entry = pd.Series(dict(archive="gx/M1.tar.gz", sha256=hashlib.sha256(card.getvalue()).hexdigest()))
    return R.fetch_model(entry, tmp_path / "cache")


def test_bundle_download_and_unpack(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    d = _fake_bundle(tmp_path, monkeypatch, good=True)
    assert (d / "model.json").exists() and (tmp_path / "cache" / "bundles" / "b.tar").exists()


def test_corrupted_bundle(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    with pytest.raises(RuntimeError, match="checksum mismatch for model bundle b.tar.*run the call again"):
        _fake_bundle(tmp_path, monkeypatch, good=False)
    left = list((tmp_path / "cache").rglob("*"))
    assert not [p for p in left if p.is_file()], left


def test_dnase_input_serving_order(monkeypatch: pytest.MonkeyPatch) -> None:
    from craftgrn.tfbs import predict as P

    hit = P.resolve("hg38", "MAZ", "DNase")  # serve_given_DNase = b: the ATAC pick model given DNase
    assert hit is not None and (hit[0].input, hit[1]) == ("ATAC", "partial")
    hit = P.resolve("hg38", "E2F6", "DNase")  # serve_given_DNase = c: the line trained on DNase
    assert hit is not None and (hit[0].input, hit[1]) == ("DNase", "native")
    hit = P.resolve("hg38", "ATF3", "ATAC")  # serve_given_ATAC = b on a DNase pick
    assert hit is not None and (hit[0].input, hit[1]) == ("DNase", "partial")
    old = P.registry("hg38").drop(columns="serve_given_DNase")  # a registry from before 0.2.1
    monkeypatch.setattr(P, "registry", lambda genome: old)
    hit = P.resolve("hg38", "MAZ", "DNase")
    assert hit is not None and (hit[0].input, hit[1]) == ("DNase", "native")


def test_atac_model_scores_dnase_input(training_metadata: Path, tmp_path: Path) -> None:
    cg.train_local_tfbs_model(training_metadata, "GATA1", "dn", SMALL, evaluate=False)
    obj = cg.create_craftgrn_object(training_metadata, tmp_path / "proj")
    a = cg.predict_tfbs(obj, ["GATA1"], samples=["A"], models={"GATA1": "GATA1_dn"}, verbose=False).tfbs
    md = pd.read_csv(training_metadata, sep="\t", dtype=str, keep_default_na=False)
    md.loc[(md.sample_id == "A") & (md.assay == "ATAC"), "assay"] = "DNase"
    md.to_csv(tmp_path / "dn.tsv", sep="\t", index=False)
    dn = cg.create_craftgrn_object(tmp_path / "dn.tsv", tmp_path / "dn")
    d = cg.predict_tfbs(dn, ["GATA1"], samples=["A"], models={"GATA1": "GATA1_dn"}, verbose=False).tfbs
    assert set(a.input) == {"ATAC"} and set(d.input) == {"DNase"}
    assert np.array_equal(a.binding_score.to_numpy(), d.binding_score.to_numpy())
