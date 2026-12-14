"""craftgrn command line: craftgrn init / models / tfbs."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import typer

import craftgrn as cg

app = typer.Typer(
    help="CraftGRN: predict where transcription factors (TFs) bind in your samples (Module 1, CraftTFBS).",
    no_args_is_help=True,
)
models_app = typer.Typer(help="See or download the ready-made models (one per TF).", no_args_is_help=True)
tfbs_app = typer.Typer(
    help="Predict binding sites, train your own models, combine them with the ready-made ones, and test them.",
    no_args_is_help=True,
)
app.add_typer(models_app, name="models")
app.add_typer(tfbs_app, name="tfbs")

PROJECT = typer.Option(..., "--project", "-p", help="Your project folder, made by 'craftgrn init'.")


def _tfs(x: str | None) -> list[str] | None:
    return [t.strip() for t in x.split(",") if t.strip()] if x else None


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
    """Show which ready-made model each TF uses (nothing is downloaded)."""
    typer.echo(cg.list_models(genome, input).to_csv(sep="\t", index=False), nl=False)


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
    r = cg.download_models(genome, _tfs(tfs), input, cache_dir)
    typer.echo(f"{len(r)} model(s) ready")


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
    my_models: Path | None = typer.Option(
        None, help="Folder of your own models from 'craftgrn tfbs train --tfs' (used for their TFs)"
    ),
) -> None:
    """Predict where TFs bind; saves the table <project>/tfbs_predictions.tsv.gz."""
    obj = cg.predict_tfbs(
        cg.load_craftgrn_object(project),
        _tfs(tfs),
        models=my_models,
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
    tf: str | None = typer.Option(None, help="One TF, for example CTCF"),
    tfs: str | None = typer.Option(None, help="Several TFs, comma-separated, for example GATA1,TAL1"),
    out: Path | None = typer.Option(
        None, help="Folder to save in (default: <project>/models/<tf>, or <project>/models with --tfs)"
    ),
    threads: int = typer.Option(1, help="CPU cores to use; more is faster, results are the same"),
) -> None:
    """Train models on your ChIP peaks (role training_label). With --tfs: one folder per TF plus summary.tsv."""
    if (tf is None) == (tfs is None):
        raise typer.BadParameter("give either --tf or --tfs")
    obj = cg.load_craftgrn_object(project)
    cfg = cg.TrainingConfig(threads=threads)
    if tfs is not None:
        names = [t.strip() for t in tfs.split(",") if t.strip()]
        d = out or project / "models"
        s = cg.train_tfbs_model(obj, names, cfg, out_dir=d)
        assert isinstance(s, pd.DataFrame)
        for t, st, why in zip(s["tf"], s["status"], s["reason"]):
            typer.echo(f"{t}: {st}" + (f" ({why})" if isinstance(why, str) else ""))
        typer.echo(f"summary saved to {Path(d) / 'summary.tsv'}")
        return
    assert tf is not None
    m = cg.train_tfbs_model(obj, tf, cfg)
    assert not isinstance(m, pd.DataFrame)
    d = m.save(out or project / "models" / tf)
    typer.echo(f"model saved to {d}")


@tfbs_app.command("combine")
def tfbs_combine(
    project: Path = PROJECT,
    tf: str = typer.Option(..., help="The TF, for example CTCF; your model must be in <project>/models/<tf>"),
    cache_dir: Path | None = typer.Option(
        None, help="Folder to keep downloaded models in (default: the standard place on your computer)"
    ),
    model_dir: Path | None = typer.Option(
        None, help="Folder with model files you downloaded yourself (default: download them)"
    ),
) -> None:
    """Combine your model of a TF with its ready-made model; saves <project>/models/<tf>_combined/."""
    local = cg.load_model(project / "models" / tf)
    d = cg.combine_with_pretrained(local, cache_dir, model_dir).save(project / "models" / f"{tf}_combined")
    typer.echo(f"combined model saved to {d}")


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
) -> None:
    """Test how well models find your ChIP peaks (role evaluation); saves <project>/tfbs_evaluation.tsv."""
    r = cg.evaluate_tfbs(cg.load_craftgrn_object(project), _tfs(tfs), cache=cache_dir, model_dir=model_dir)
    r.to_csv(project / "tfbs_evaluation.tsv", sep="\t", index=False)
    typer.echo(r.to_csv(sep="\t", index=False), nl=False)
