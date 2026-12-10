"""Paths of the data files shared by the R and Python packages (the repository's shared/ folder)."""

from __future__ import annotations

from importlib.resources import files
from pathlib import Path

_PKG = Path(str(files("craftgrn"))) / "_shared"
_REPO = Path(__file__).resolve().parents[4] / "shared"  # source checkout


def shared_path(*parts: str) -> Path:
    return (_PKG if _PKG.is_dir() else _REPO).joinpath(*parts)
