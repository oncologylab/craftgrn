"""Your model store: one folder per user that keeps the models you trained, by name (same layout as R store.R).

Layout: <store>/<genome>/<TF>_<name>/ with model.json, start_model.txt, held_out.tsv and checks.tsv. The store is
the folder in CRAFTGRN_MODEL_STORE, else <user data folder>/models, where the user data folder is the one R's
tools::R_user_dir("craftgrn", "data") gives, so R and Python share one store.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

from craftgrn.core.genome import check_genome

READY_MADE = "craftgrn"
ALPHAGENOME = "alphagenome"
RESERVED = (READY_MADE, ALPHAGENOME, "fallback")
_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def user_dir() -> Path:
    """CraftGRN's user data folder, the same folder as R's tools::R_user_dir("craftgrn", "data")."""
    for v in ("R_USER_DATA_DIR", "XDG_DATA_HOME"):
        if os.environ.get(v):
            return Path(os.environ[v]) / "R" / "craftgrn"
    if sys.platform == "win32":
        base = Path(os.environ.get("APPDATA", Path.home())) / "R" / "data"
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Application Support" / "org.R-project.R"
    else:
        base = Path.home() / ".local" / "share"
    return base / "R" / "craftgrn"


def store_dir() -> Path:
    """The model store folder (CRAFTGRN_MODEL_STORE, else <user data folder>/models)."""
    if os.environ.get("CRAFTGRN_MODEL_STORE"):
        return Path(os.environ["CRAFTGRN_MODEL_STORE"])
    return user_dir() / "models"


def check_name(name: str) -> str:
    if not isinstance(name, str) or not _NAME.match(name):
        raise ValueError(
            f"name must be a short word of letters, digits, '.', '-' or '_' (for example 'nutrient'), got {name!r}"
        )
    if name.lower() in RESERVED:
        raise ValueError(f"name '{name}' is kept for CraftGRN's own models; choose another name")
    return name


def full_name(tf: str, name: str) -> str:
    return f"{tf}_{name}"


def stored(genome: str) -> dict[str, Path]:
    """Folders of the stored models of one genome, keyed by model name (sorted)."""
    d = store_dir() / check_genome(genome)
    if not d.is_dir():
        return {}
    subs = [x for x in d.iterdir() if (x / "model.json").exists()]
    return {x.name: x for x in sorted(subs, key=lambda x: x.name.encode())}


def stored_cards(genome: str) -> dict[str, dict[str, Any]]:
    return {k: json.loads((p / "model.json").read_text()) for k, p in stored(genome).items()}


def find(genome: str, name: str) -> Path | None:
    hit = {k.upper(): p for k, p in stored(genome).items()}
    return hit.get(name.upper())


def write(save: Any, genome: str, full: str, overwrite: bool) -> Path:
    """Save a model folder into the store in one step (write to a temporary folder, then move it into place).

    `save` is a function that writes the model files into a given folder."""
    d = store_dir() / check_genome(genome)
    d.mkdir(parents=True, exist_ok=True)
    dst = d / full
    old = find(genome, full)
    if old is not None and not overwrite:
        raise ValueError(f"a model named {old.name} already exists; choose another name or set overwrite=True")
    tmp = Path(tempfile.mkdtemp(prefix=".tmp_", dir=d))
    try:
        save(tmp)
        if old is not None:
            shutil.rmtree(old)
        os.replace(tmp, dst)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return dst


def remove_tfbs_model(name: str, genome: str | None = None) -> Path:
    """Delete one of your models.

    Deletes a model you trained with :func:`train_local_tfbs_model` from your model store. The ready-made CraftGRN
    models cannot be deleted. :func:`list_tfbs_models` shows the names of your models.

    Parameters
    ----------
    name : str
        The model's name, as :func:`list_tfbs_models` shows it: the TF and the name you gave when training, for
        example ``"GATA1_nutrient"``.
    genome : str or None, default None
        ``"hg38"`` (human) or ``"mm10"`` (mouse). Needed only when both genomes have a model with this name. None
        looks in both.

    Returns
    -------
    pathlib.Path
        The folder that was deleted.

    Examples
    --------
    >>> import craftgrn as cg
    >>> cg.remove_tfbs_model("GATA1_nutrient")  # doctest: +SKIP
    """
    if name.lower() in RESERVED:
        raise ValueError(f"'{name}' is a ready-made model and cannot be deleted")
    genomes = [check_genome(genome)] if genome is not None else ["hg38", "mm10"]
    hits = [p for g in genomes if (p := find(g, name)) is not None]
    if not hits:
        raise ValueError(f"no model named {name} in your model store ({store_dir()}); see list_tfbs_models()")
    if len(hits) > 1:
        raise ValueError(f"both genomes have a model named {name}; give genome='hg38' or genome='mm10'")
    shutil.rmtree(hits[0])
    return hits[0]
