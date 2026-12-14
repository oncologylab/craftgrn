"""The CraftGRN object: validated metadata + project folder + results. Every module function takes it."""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from craftgrn import __version__
from craftgrn.core.genome import check_genome
from craftgrn.core.metadata import read_metadata

INPUT_ASSAYS = ("ATAC", "DNase", "H3K27ac")
LABEL_ASSAYS = ("TF_ChIP", "CUT&Tag", "CUT&RUN")


@dataclass
class CraftGRN:
    """A CraftGRN project: the validated metadata table, the project folder and the Module 1 predictions.

    Attributes
    ----------
    metadata : pandas.DataFrame
        One row per file (sample_id, condition, cell_type, replicate, genome, assay, tf, file_type, path, role); the
        genome FASTA row is moved to ``fasta``.
    project : pathlib.Path
        Project folder (metadata.tsv, craftgrn.json, tfbs_predictions.tsv.gz).
    genome : str
        ``"hg38"`` or ``"mm10"``.
    fasta : str or None
        Genome FASTA path (metadata row with assay ``reference``); needed for motif scores.
    tfbs : pandas.DataFrame or None
        Predictions from :func:`predict_tfbs`.

    The R package returns the same content as a list of class ``craftgrn``.

    Examples
    --------
    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> obj = cg.create_craftgrn_object(shared_path("example", "metadata.tsv"), tempfile.mkdtemp())
    >>> obj.genome, len(obj.metadata), obj.fasta is None
    ('hg38', 5, True)
    """

    metadata: pd.DataFrame
    project: Path
    genome: str
    fasta: str | None = None
    tfbs: pd.DataFrame | None = field(default=None, repr=False)

    def __repr__(self) -> str:
        return summarize_object(self, print_out=False)

    def save(self) -> Path:
        """Write metadata.tsv, craftgrn.json and (with predictions) tfbs_predictions.tsv.gz; return the folder."""
        self.project.mkdir(parents=True, exist_ok=True)
        self.metadata.to_csv(self.project / "metadata.tsv", sep="\t", index=False)
        info = {"craftgrn_version": __version__, "genome": self.genome, "fasta": self.fasta}
        (self.project / "craftgrn.json").write_text(json.dumps(info, indent=1) + "\n")
        if self.tfbs is not None:
            # %.17g: round-trip precision, same text as R's sprintf("%.17g")
            self.tfbs.to_csv(self.project / "tfbs_predictions.tsv.gz", sep="\t", index=False, float_format="%.17g")
        return self.project


def create_craftgrn_object(
    metadata: str | os.PathLike[str] | pd.DataFrame,
    output_dir: str | os.PathLike[str],
    base_dir: str | os.PathLike[str] | None = None,
) -> CraftGRN:
    """Validate a metadata table (one row per file) and create the project folder.

    Module 1 reads ATAC / DNase / H3K27ac peak files (narrowPeak signal = column 7, bed signal = column 5) with role
    ``input``; TF ChIP / CUT&Tag / CUT&RUN peak files with role ``training_label`` (local training) or ``evaluation``;
    an optional genome FASTA (assay ``reference``, file_type ``fasta``) is needed for motif scores.

    Parameters
    ----------
    metadata : str, os.PathLike or pandas.DataFrame
        Path to a TSV / CSV metadata table, or a data frame. Columns: sample_id, condition, cell_type, replicate,
        genome, assay, tf, file_type, path, role (schema: ``shared/metadata_schema.json``).
    output_dir : str or os.PathLike
        Project folder to create.
    base_dir : str, os.PathLike or None, default None
        Folder that relative paths of a data-frame ``metadata`` refer to (None: working directory; a metadata file's
        relative paths refer to its own folder).

    Returns
    -------
    CraftGRN
        The project object (also written to ``output_dir``).

    Examples
    --------
    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> obj = cg.create_craftgrn_object(shared_path("example", "metadata.tsv"), tempfile.mkdtemp())
    >>> obj.genome
    'hg38'
    """
    md = read_metadata(metadata, base_dir)
    genome = check_genome(md.genome.iloc[0])
    ref = md[(md.assay == "reference") & (md.file_type == "fasta")]
    if len(ref) > 1:
        raise ValueError("give at most one genome FASTA (assay 'reference', file_type 'fasta')")
    obj = CraftGRN(
        md[md.assay != "reference"].reset_index(drop=True),
        Path(output_dir),
        genome,
        ref.path.iloc[0] if len(ref) else None,
    )
    obj.save()
    return obj


def load_craftgrn_object(project: str | os.PathLike[str]) -> CraftGRN:
    """Re-open a project folder written by :func:`create_craftgrn_object`.

    Parameters
    ----------
    project : str or os.PathLike
        Project folder (must contain craftgrn.json).

    Returns
    -------
    CraftGRN
        The object, with ``tfbs`` when predictions exist.

    Examples
    --------
    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> obj = cg.create_craftgrn_object(shared_path("example", "metadata.tsv"), tempfile.mkdtemp())
    >>> cg.load_craftgrn_object(obj.project).genome
    'hg38'
    """
    p = Path(project)
    if not (p / "craftgrn.json").exists():
        raise FileNotFoundError(f"{p} is not a CraftGRN project folder (no craftgrn.json)")
    info = json.loads((p / "craftgrn.json").read_text())
    md = pd.read_csv(p / "metadata.tsv", sep="\t", dtype=str, keep_default_na=False)
    tf = p / "tfbs_predictions.tsv.gz"
    tfbs = pd.read_csv(tf, sep="\t", keep_default_na=False, na_values=["NA", ""]) if tf.exists() else None
    return CraftGRN(md, p, info["genome"], info.get("fasta"), tfbs)


def summarize_object(obj: CraftGRN, print_out: bool = True) -> str:
    """Summarise a CraftGRN object: samples, Module 1 inputs, ChIP files, FASTA and which steps can run.

    The R package gives the same lines through ``summary(obj)``.

    Parameters
    ----------
    obj : CraftGRN
        The object.
    print_out : bool, default True
        Print the summary.

    Returns
    -------
    str
        The summary lines.

    Examples
    --------
    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> obj = cg.create_craftgrn_object(shared_path("example", "metadata.tsv"), tempfile.mkdtemp())
    >>> print(cg.summarize_object(obj, print_out=False).splitlines()[1])
      samples: 2; cell types: 2; conditions: 1
    """
    md = obj.metadata
    inp = md[md.assay.isin(INPUT_ASSAYS) & (md.role == "input")]
    lab = md[md.assay.isin(LABEL_ASSAYS)]
    lines = [
        f"CraftGRN object ({obj.genome}), project {obj.project}",
        f"  samples: {md.sample_id.nunique()}; cell types: {md.cell_type.nunique()}; "
        f"conditions: {md.condition.nunique()}",
        "  Module 1 inputs: "
        + (", ".join(f"{a} {n}" for a, n in inp.assay.value_counts().sort_index().items()) or "none"),
        f"  TF ChIP / CUT&Tag / CUT&RUN files: {len(lab)} ({lab.tf.nunique()} TFs; "
        f"training {int((lab.role == 'training_label').sum())}, evaluation {int((lab.role == 'evaluation').sum())})",
        f"  genome FASTA: {obj.fasta or 'not given (needed for motif scores)'}",
        f"  can run: predict_tfbs {'yes' if len(inp) else 'no (no ATAC / DNase / H3K27ac peaks)'}; "
        f"train_tfbs_model {'yes' if (lab.role == 'training_label').any() and len(inp) else 'no'}; "
        f"evaluate_tfbs {'yes' if (lab.role == 'evaluation').any() else 'no'}",
    ]
    if obj.tfbs is not None:
        lines.append(f"  TFBS predictions: {len(obj.tfbs)} rows, {obj.tfbs.tf.nunique()} TFs")
    s = "\n".join(lines)
    if print_out:
        print(s)
    return s
