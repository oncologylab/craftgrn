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
    """A CraftGRN project: the checked metadata table, the project folder and the Module 1 predictions.

    R returns the same content as a list of class ``craftgrn``.

    Attributes
    ----------
    metadata : pandas.DataFrame
        One row per file (sample_id, condition, cell_type, replicate, genome, assay, tf, file_type, path, role). The
        genome FASTA row moves to ``fasta``.
    project : pathlib.Path
        Project folder (metadata.tsv, craftgrn.json, tfbs_predictions.tsv.gz).
    genome : str
        ``"hg38"`` or ``"mm10"``.
    fasta : str or None
        Genome FASTA path (metadata row with assay ``reference``), needed for motif scores.
    tfbs : pandas.DataFrame or None
        Predictions from :func:`predict_tfbs`.

    Examples
    --------
    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> example_dir = shared_path("example")
    >>> obj = cg.create_craftgrn_object(example_dir / "metadata.tsv", tempfile.mkdtemp())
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
    """Create a CraftGRN object from a metadata table.

    Every module starts from one metadata table with one row per file. Its columns are sample_id, condition,
    cell_type, replicate, genome, assay, tf, file_type, path and role (schema: ``shared/metadata_schema.json``). The
    object holds the checked table and a project folder for results.

    Module 1 uses three kinds of files:

    * input peaks: ATAC, DNase or H3K27ac, role ``input`` (signal in narrowPeak column 7 or bed column 5);
    * TF ChIP, CUT&Tag or CUT&RUN peaks, role ``training_label`` (training) or ``evaluation``;
    * an optional genome FASTA (assay ``reference``, file_type ``fasta``), needed for motif scores.

    Parameters
    ----------
    metadata : str, os.PathLike or pandas.DataFrame
        Metadata table: a TSV / CSV path or a data frame. Relative paths in a file refer to its folder.
    output_dir : str or os.PathLike
        Project folder to create.
    base_dir : str, os.PathLike or None, default None
        Folder that relative paths in a data-frame ``metadata`` refer to (None: the working directory).

    Returns
    -------
    CraftGRN
        The object (also written to ``output_dir``).

    Examples
    --------
    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> example_dir = shared_path("example")
    >>> obj = cg.create_craftgrn_object(example_dir / "metadata.tsv", tempfile.mkdtemp())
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
    """Re-open a CraftGRN project.

    Parameters
    ----------
    project : str or os.PathLike
        Project folder written by :func:`create_craftgrn_object`.

    Returns
    -------
    CraftGRN
        The object, with ``tfbs`` when predictions exist.

    Examples
    --------
    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> example_dir = shared_path("example")
    >>> obj = cg.create_craftgrn_object(example_dir / "metadata.tsv", tempfile.mkdtemp())
    >>> obj = cg.load_craftgrn_object(obj.project)
    >>> obj.genome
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
    """Summarise a CraftGRN object.

    Lists the samples, Module 1 inputs, ChIP files and FASTA, and which steps can run. R gives the same lines with
    ``summary(obj)``.

    Parameters
    ----------
    obj : CraftGRN
        A CraftGRN object.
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
    >>> example_dir = shared_path("example")
    >>> obj = cg.create_craftgrn_object(example_dir / "metadata.tsv", tempfile.mkdtemp())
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
