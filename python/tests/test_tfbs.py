import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import craftgrn as cg

SMALL = cg.TrainingConfig(grid=[dict(num_leaves=7, learning_rate=0.1, n_estimators=30)])


def test_train_predict_evaluate_export(training_metadata: Path, tmp_path: Path) -> None:
    obj = cg.create_craftgrn_object(training_metadata, tmp_path / "proj")
    m = cg.train_tfbs_model(obj, "CTCF", SMALL)
    assert m.card["source"] == "local" and m.features == ["f_atac", "f_pwm"]
    assert m.card["params"] == SMALL.grid[0] and len(m.card["held_out"]) == 2
    m2 = cg.load_model(m.save(tmp_path / "m"))
    assert m2.start_model == m.start_model
    obj = cg.predict_tfbs(obj, ["CTCF"], models={"CTCF": m2}, verbose=False)
    t = obj.tfbs
    assert list(t.columns) == [
        "sample_id",
        "tf",
        "chrom",
        "start",
        "end",
        "binding_score",
        "binding_call",
        "model",
        "input",
        "source",
    ]
    assert set(t.source) == {"model"}
    assert set(t.sample_id) == {"A", "B"} and set(t.input) == {"ATAC", "ATAC+H3K27ac"}
    assert t.binding_call.isna().all() and np.isfinite(t.binding_score).all()
    again = cg.load_craftgrn_object(tmp_path / "proj")
    assert again.tfbs is not None and np.allclose(again.tfbs.binding_score, t.binding_score)
    files = cg.export_tfbs(obj, tmp_path / "bed")
    assert len(files) == 2 and json.loads((tmp_path / "bed" / "tfbs_export.json").read_text())["files"]
    m2.card["cutoff_p70"] = float(np.median(t.binding_score))
    t7 = cg.predict_tfbs(obj, ["CTCF"], models={"CTCF": m2}, target_precision=0.7, verbose=False).tfbs
    want = np.where(t7.binding_score >= m2.card["cutoff_p70"], "bound", "unbound")
    assert (t7.binding_call.to_numpy() == want).all()
    with pytest.raises(ValueError, match="target_precision"):
        cg.predict_tfbs(obj, ["CTCF"], models={"CTCF": m2}, target_precision=0.65)


def test_training_is_deterministic(training_metadata: Path, tmp_path: Path) -> None:
    obj = cg.create_craftgrn_object(training_metadata, tmp_path / "proj")
    a = cg.train_tfbs_model(obj, "CTCF", SMALL, evaluate=False)
    b = cg.train_tfbs_model(obj, "CTCF", SMALL, evaluate=False)
    assert a.start_model == b.start_model


def test_evaluate_with_local_model(training_metadata: Path, tmp_path: Path) -> None:
    md = pd.read_csv(training_metadata, sep="\t", dtype=str, keep_default_na=False)
    obj = cg.create_craftgrn_object(training_metadata, tmp_path / "proj")
    m = cg.train_tfbs_model(obj, "CTCF", SMALL, evaluate=False)
    md.loc[md.assay == "TF_ChIP", "role"] = "evaluation"
    md.to_csv(tmp_path / "ev.tsv", sep="\t", index=False)
    ev = cg.create_craftgrn_object(tmp_path / "ev.tsv", tmp_path / "ev")
    r = cg.evaluate_tfbs(ev, models={"CTCF": m})
    assert len(r) == 2 and r.tf_specific_auroc.between(0, 1).all()


def test_motif_needs_fasta(example: Path, tmp_path: Path) -> None:
    obj = cg.create_craftgrn_object(example / "metadata.tsv", tmp_path / "p")
    with pytest.raises(ValueError, match="training_label"):
        cg.train_tfbs_model(obj, "CTCF", SMALL)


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
    obj = cg.create_craftgrn_object(training_metadata, tmp_path / "proj")
    m = cg.train_tfbs_model(obj, "CTCF", SMALL, evaluate=False)
    a = cg.predict_tfbs(obj, ["CTCF"], samples=["A"], models={"CTCF": m}, verbose=False).tfbs
    md = pd.read_csv(training_metadata, sep="\t", dtype=str, keep_default_na=False)
    md.loc[(md.sample_id == "A") & (md.assay == "ATAC"), "assay"] = "DNase"
    md.to_csv(tmp_path / "dn.tsv", sep="\t", index=False)
    dn = cg.create_craftgrn_object(tmp_path / "dn.tsv", tmp_path / "dn")
    d = cg.predict_tfbs(dn, ["CTCF"], samples=["A"], models={"CTCF": m}, verbose=False).tfbs
    assert set(a.input) == {"ATAC"} and set(d.input) == {"DNase"}
    assert np.array_equal(a.binding_score.to_numpy(), d.binding_score.to_numpy())
