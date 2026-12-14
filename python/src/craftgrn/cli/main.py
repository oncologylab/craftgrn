"""craftgrn command line: craftgrn init / models / tfbs."""

from __future__ import annotations

from pathlib import Path

import typer

import craftgrn as cg

app = typer.Typer(help="CraftGRN: TF binding-site prediction (Module 1, CraftTFBS).", no_args_is_help=True)
models_app = typer.Typer(help="Shipped per-TF models.", no_args_is_help=True)
tfbs_app = typer.Typer(help="Predict, train, combine and evaluate TF binding models.", no_args_is_help=True)
app.add_typer(models_app, name="models")
app.add_typer(tfbs_app, name="tfbs")

PROJECT = typer.Option(..., "--project", "-p", help="Project folder made by 'craftgrn init'.")


def _tfs(x: str | None) -> list[str] | None:
    return [t.strip() for t in x.split(",") if t.strip()] if x else None


@app.callback()
def _main(version: bool = typer.Option(False, "--version", help="Print the version and exit.")) -> None:
    if version:
        typer.echo(cg.__version__)
        raise typer.Exit()


@app.command()
def init(
    metadata: Path = typer.Option(..., "--metadata", "-m", help="Metadata table (TSV / CSV), one row per file."),
    output: Path = typer.Option(..., "--output", "-o", help="Project folder to create."),
) -> None:
    """Validate the metadata table and create a project folder."""
    obj = cg.create_craftgrn_object(metadata, output)
    typer.echo(cg.summarize_object(obj, print_out=False))


@models_app.command("list")
def models_list(
    genome: str = typer.Option(..., help="hg38 or mm10"),
    input: str | None = typer.Option(None, help="ATAC, DNase, H3K27ac or ATAC+H3K27ac (default: all)"),
) -> None:
    """List shipped models and fallbacks."""
    typer.echo(cg.list_models(genome, input).to_csv(sep="\t", index=False), nl=False)


@models_app.command("download")
def models_download(
    genome: str = typer.Option(..., help="hg38 or mm10"),
    tfs: str | None = typer.Option(None, help="Comma-separated TFs (default: all)"),
    input: str | None = typer.Option(None, help="ATAC, DNase, H3K27ac or ATAC+H3K27ac (default: all)"),
    cache_dir: Path | None = typer.Option(
        None, help="Model cache folder (default: CRAFTGRN_CACHE or the user cache folder)"
    ),
) -> None:
    """Download and verify model archives into the cache."""
    r = cg.download_models(genome, _tfs(tfs), input, cache_dir)
    typer.echo(f"{len(r)} model(s) ready")


@tfbs_app.command("predict")
def tfbs_predict(
    project: Path = PROJECT,
    tfs: str | None = typer.Option(None, help="Comma-separated TFs (default: all)"),
    threads: int = typer.Option(1, help="Threads (results do not depend on it)"),
    cache_dir: Path | None = typer.Option(
        None, help="Model cache folder (default: CRAFTGRN_CACHE or the user cache folder)"
    ),
    model_dir: Path | None = typer.Option(None, help="Local copy of the model bundle"),
    target_precision: float = typer.Option(0.6, help="binding_call cutoff: 0.5, 0.6 or 0.7"),
) -> None:
    """Predict binding sites; writes <project>/tfbs_predictions.tsv.gz."""
    obj = cg.predict_tfbs(
        cg.load_craftgrn_object(project),
        _tfs(tfs),
        threads=threads,
        cache=cache_dir,
        model_dir=model_dir,
        target_precision=target_precision,
    )
    n = 0 if obj.tfbs is None else len(obj.tfbs)
    typer.echo(f"{n} rows -> {project / 'tfbs_predictions.tsv.gz'}")


@tfbs_app.command("train")
def tfbs_train(
    project: Path = PROJECT,
    tf: str = typer.Option(..., help="TF symbol"),
    out: Path | None = typer.Option(None, help="Model folder (default: <project>/models/<tf>)"),
    threads: int = typer.Option(1, help="Threads (results do not depend on it)"),
) -> None:
    """Train a local model for one TF (rows with role training_label); saves <project>/models/<tf>/."""
    m = cg.train_tfbs_model(cg.load_craftgrn_object(project), tf, cg.TrainingConfig(threads=threads))
    d = m.save(out or project / "models" / tf)
    typer.echo(f"model saved to {d}")


@tfbs_app.command("combine")
def tfbs_combine(
    project: Path = PROJECT,
    tf: str = typer.Option(..., help="TF symbol (local model in <project>/models/<tf>)"),
    cache_dir: Path | None = typer.Option(
        None, help="Model cache folder (default: CRAFTGRN_CACHE or the user cache folder)"
    ),
    model_dir: Path | None = typer.Option(None, help="Local copy of the model bundle"),
) -> None:
    """Blend the local model of a TF with its shipped model; saves <project>/models/<tf>_combined/."""
    local = cg.load_model(project / "models" / tf)
    d = cg.combine_with_pretrained(local, cache_dir, model_dir).save(project / "models" / f"{tf}_combined")
    typer.echo(f"combined model saved to {d}")


@tfbs_app.command("evaluate")
def tfbs_evaluate(
    project: Path = PROJECT,
    tfs: str | None = typer.Option(None, help="Comma-separated TFs (default: all)"),
    cache_dir: Path | None = typer.Option(
        None, help="Model cache folder (default: CRAFTGRN_CACHE or the user cache folder)"
    ),
    model_dir: Path | None = typer.Option(None, help="Local copy of the model bundle"),
) -> None:
    """TF-specific AUROC / AUPRC on rows with role evaluation; writes <project>/tfbs_evaluation.tsv."""
    r = cg.evaluate_tfbs(cg.load_craftgrn_object(project), _tfs(tfs), cache=cache_dir, model_dir=model_dir)
    r.to_csv(project / "tfbs_evaluation.tsv", sep="\t", index=False)
    typer.echo(r.to_csv(sep="\t", index=False), nl=False)
