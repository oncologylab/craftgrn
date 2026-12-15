"""The CraftGRN object: validated metadata + project folder + Module 1 predictions. Module 1 functions take it."""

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
    """A CraftGRN project: your file table, the project folder and the predictions.

    Make one with :func:`create_craftgrn_object`. In R the same object is a list of class ``craftgrn``.

    Attributes
    ----------
    metadata : pandas.DataFrame
        Your file table, one row per file (sample_id, condition, cell_type, replicate, genome, assay, tf, file_type,
        path, role). The genome FASTA row is kept in ``fasta`` instead.
    project : pathlib.Path
        The project folder, where the table and the predictions are saved.
    genome : str
        ``"hg38"`` (human) or ``"mm10"`` (mouse).
    fasta : str or None
        Path of the genome sequence (FASTA file), needed to score DNA motifs; None if not given.
    tfbs : pandas.DataFrame or None
        The predictions, after :func:`predict_tfbs`; None before.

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
    """Start a CraftGRN project from a metadata table.

    CraftGRN starts every analysis from one table that lists your files, one row per file. This function checks the
    table, finds the files and makes a project folder where results are saved. It returns a CraftGRN object that you
    pass to the other functions.

    The table needs these columns: sample_id, condition, cell_type, replicate, genome (``hg38`` or ``mm10``), assay,
    tf, file_type, path and role. Module 1 uses these rows:

    * open-chromatin peaks of your samples (ATAC-seq, DNase-seq or H3K27ac), with role ``input``. The signal is read
      from column 7 of a narrowPeak file or column 5 of a bed file;
    * optionally, peaks from ChIP-seq, CUT&Tag or CUT&RUN of a transcription factor (TF), to test models: role
      ``evaluation``. (To train your own models, list such peaks with role ``training_label`` in a separate table for
      :func:`train_local_tfbs_model`.);
    * optionally the genome sequence as a FASTA file (assay ``reference``, file_type ``fasta``). It is needed to score
      the DNA motif of each TF;
    * optionally, rows that choose the model of a TF: assay ``model``, file_type ``model``, tf = the TF and path = the
      model name, for example ``GATA1_nutrient`` (see :func:`predict_tfbs`). To choose a model for one data type
      only, put that data type in file_type (``ATAC``, ``DNase``, ``H3K27ac`` or ``ATAC+H3K27ac``) instead of
      ``model``. A model is chosen per TF and data type, not per sample: the sample_id of a model row is ignored.

    Parameters
    ----------
    metadata : str, os.PathLike or pandas.DataFrame
        Your file table: the path of a TSV or CSV file, or a data frame. File paths in the table may be relative to the
        table's own folder.
    output_dir : str or os.PathLike
        Folder for the project's results, for example ``"my_project"``. It is created if needed.
    base_dir : str, os.PathLike or None, default None
        Only used when ``metadata`` is a data frame: the folder that relative file paths start from. None uses the
        current working folder.

    Returns
    -------
    CraftGRN
        The CraftGRN object. Call :func:`summarize_object` to see what it holds and which steps can run.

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
    """Re-open a saved CraftGRN project.

    Loads a project made earlier, so you can continue where you stopped.

    Parameters
    ----------
    project : str or os.PathLike
        The project folder, the same one you gave to :func:`create_craftgrn_object`.

    Returns
    -------
    CraftGRN
        The CraftGRN object, including any predictions saved in the project (in ``tfbs``).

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
    """Show what a CraftGRN object holds.

    Lists the samples, the peak files, the TF ChIP files and the genome FASTA, and says which steps can run. In R,
    ``summary(obj)`` gives the same lines.

    Parameters
    ----------
    obj : CraftGRN
        A CraftGRN object, made by :func:`create_craftgrn_object`.
    print_out : bool, default True
        Print the summary (True) or only return it (False).

    Returns
    -------
    str
        The summary as text lines.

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
    md = obj.metadata[obj.metadata.assay != "model"]  # model rows choose models, they are not samples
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
        f"evaluate_tfbs {'yes' if (lab.role == 'evaluation').any() else 'no'}",
    ]
    from craftgrn.tfbs.tf_names import supported_counts

    sc = supported_counts(obj)
    lines.append(
        f"  supported TFs: {sc['scored']} of {sc['total']} for {' / '.join(sc['keys']) or 'no input'}; "
        "see supported_tfs(obj)"
    )
    lines.append(
        f"    {sc['model']} with a ready-made model"
        + (f"; {sc['ag_more']} more with an AlphaGenome key" if sc["ag_more"] else "")
    )
    if obj.tfbs is not None:
        lines.append(f"  TFBS predictions: {len(obj.tfbs)} rows, {obj.tfbs.tf.nunique()} TFs")
    s = "\n".join(lines)
    if print_out:
        print(s)
    return s
