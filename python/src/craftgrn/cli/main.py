"""craftgrn command line: craftgrn init / models / tfbs."""

from __future__ import annotations

from pathlib import Path

import typer

import craftgrn as cg

app = typer.Typer(
    help="CraftGRN: predict where transcription factors (TFs) bind in your samples (Module 1, CraftTFBS).",
    no_args_is_help=True,
)
models_app = typer.Typer(
    help="See the models for each TF (ready-made, AlphaGenome and your own), download or delete them.",
    no_args_is_help=True,
)
tfbs_app = typer.Typer(help="Predict binding sites, train your own models, and test them.", no_args_is_help=True)
app.add_typer(models_app, name="models")
app.add_typer(tfbs_app, name="tfbs")

PROJECT = typer.Option(..., "--project", "-p", help="Your project folder, made by 'craftgrn init'.")


def _tfs(x: str | None) -> list[str] | None:
    return [t.strip() for t in x.split(",") if t.strip()] if x else None


def _pairs(x: str | None) -> dict[str, str] | None:
    """'GATA1=GATA1_nutrient,TAL1=craftgrn' -> {'GATA1': 'GATA1_nutrient', 'TAL1': 'craftgrn'}."""
    if not x:
        return None
    out = {}
    for item in (t.strip() for t in x.split(",") if t.strip()):
        tf, sep, name = item.partition("=")
        if not sep or not tf.strip() or not name.strip():
            raise typer.BadParameter(f"give TF=MODEL pairs, for example GATA1=GATA1_nutrient (got '{item}')")
        out[tf.strip()] = name.strip()
    return out


@app.callback()
def _main(version: bool = typer.Option(False, "--version", help="Print the version and exit.")) -> None:
    if version:
        typer.echo(cg.__version__)
        raise typer.Exit()


@app.command()
def init(
    metadata: Path = typer.Option(..., "--metadata", "-m", help="Your file table (TSV or CSV), one row per file."),
    output: Path = typer.Option(..., "--output", "-o", help="Folder for the project's results (created if needed)."),
) -> None:
    """Start a project: check your file table and make a project folder."""
    obj = cg.create_craftgrn_object(metadata, output)
    typer.echo(cg.summarize_object(obj, print_out=False))


@models_app.command("list")
def models_list(
    genome: str = typer.Option(..., help="Genome: hg38 (human) or mm10 (mouse)"),
    input: str | None = typer.Option(None, help="Data type: ATAC, DNase, H3K27ac or ATAC+H3K27ac (default: all)"),
) -> None:
    """Show the models for each TF, best first, and which one is picked (nothing is downloaded)."""
    typer.echo(cg.list_tfbs_models(genome, input).to_csv(sep="\t", index=False), nl=False)


@models_app.command("download")
def models_download(
    genome: str = typer.Option(..., help="Genome: hg38 (human) or mm10 (mouse)"),
    tfs: str | None = typer.Option(None, help="TFs, separated by commas, for example CTCF,FOXA1 (default: all)"),
    input: str | None = typer.Option(None, help="Data type: ATAC, DNase, H3K27ac or ATAC+H3K27ac (default: all)"),
    cache_dir: Path | None = typer.Option(
        None, help="Folder to keep downloaded models in (default: the standard place on your computer)"
    ),
) -> None:
    """Download ready-made models in advance, for example before working offline."""
    r = cg.download_tfbs_models(genome, _tfs(tfs), input, cache_dir)
    typer.echo(f"{len(r)} model(s) ready")


@models_app.command("remove")
def models_remove(
    name: str = typer.Argument(..., help="Name of your model, for example GATA1_nutrient"),
    genome: str | None = typer.Option(None, help="hg38 or mm10; needed only when both genomes have this name"),
) -> None:
    """Delete one of your models from your model store."""
    d = cg.remove_tfbs_model(name, genome)
    typer.echo(f"deleted {d}")


@tfbs_app.command("predict")
def tfbs_predict(
    project: Path = PROJECT,
    tfs: str | None = typer.Option(None, help="TFs, separated by commas, for example CTCF,FOXA1 (default: all)"),
    threads: int = typer.Option(1, help="CPU cores to use; more is faster, results are the same"),
    cache_dir: Path | None = typer.Option(
        None, help="Folder to keep downloaded models in (default: the standard place on your computer)"
    ),
    model_dir: Path | None = typer.Option(
        None, help="Folder with model files you downloaded yourself (default: download them)"
    ),
    target_precision: float = typer.Option(
        0.6, help="How strict the bound / unbound call is: 0.5, 0.6 or 0.7 (higher = fewer, surer calls)"
    ),
    models: str | None = typer.Option(
        None,
        help="Choose models yourself, as TF=MODEL pairs, for example GATA1=GATA1_nutrient,TAL1=craftgrn "
        "(default: picked automatically)",
    ),
) -> None:
    """Predict where TFs bind; saves the table <project>/tfbs_predictions.tsv.gz."""
    obj = cg.predict_tfbs(
        cg.load_craftgrn_object(project),
        _tfs(tfs),
        models=_pairs(models),
        threads=threads,
        cache=cache_dir,
        model_dir=model_dir,
        target_precision=target_precision,
    )
    n = 0 if obj.tfbs is None else len(obj.tfbs)
    typer.echo(f"{n} rows -> {project / 'tfbs_predictions.tsv.gz'}")


@tfbs_app.command("train")
def tfbs_train(
    table: Path = typer.Option(..., "--table", "-t", help="Your training table (TSV or CSV), one row per file"),
    tfs: str = typer.Option(..., help="TFs to train, separated by commas, for example GATA1,TAL1"),
    name: str = typer.Option(..., help="Short name for the models, for example nutrient (kept as GATA1_nutrient)"),
    overwrite: bool = typer.Option(False, "--overwrite", help="Replace models that already have this name"),
    threads: int = typer.Option(1, help="CPU cores to use; more is faster, results are the same"),
) -> None:
    """Train models on your ChIP peaks (role training_label) and keep them in your model store."""
    names = _tfs(tfs) or []
    s = cg.train_local_tfbs_model(table, names, name, cg.TrainingConfig(threads=threads), overwrite=overwrite)
    for t, m, st, why in zip(s["tf"], s["model"], s["status"], s["reason"]):
        typer.echo(f"{t}: {st}" + (f" -> {m}" if m else "") + (f" ({why})" if isinstance(why, str) else ""))


@tfbs_app.command("evaluate")
def tfbs_evaluate(
    project: Path = PROJECT,
    tfs: str | None = typer.Option(None, help="TFs, separated by commas, for example CTCF,FOXA1 (default: all)"),
    cache_dir: Path | None = typer.Option(
        None, help="Folder to keep downloaded models in (default: the standard place on your computer)"
    ),
    model_dir: Path | None = typer.Option(
        None, help="Folder with model files you downloaded yourself (default: download them)"
    ),
    models: str | None = typer.Option(
        None, help="Models to test, as TF=MODEL pairs, for example GATA1=GATA1_nutrient (default: ready-made)"
    ),
) -> None:
    """Test how well models find your ChIP peaks (role evaluation); saves <project>/tfbs_evaluation.tsv."""
    r = cg.evaluate_tfbs(
        cg.load_craftgrn_object(project), _tfs(tfs), models=_pairs(models), cache=cache_dir, model_dir=model_dir
    )
    r.to_csv(project / "tfbs_evaluation.tsv", sep="\t", index=False)
    typer.echo(r.to_csv(sep="\t", index=False), nl=False)
