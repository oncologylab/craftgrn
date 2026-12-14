"""The docstring examples and the tutorial run offline on the bundled example."""

import doctest
import importlib
import pkgutil
from pathlib import Path

import pytest

import craftgrn

FLAGS = doctest.NORMALIZE_WHITESPACE | doctest.ELLIPSIS
TUTORIAL = Path(__file__).resolve().parents[1] / "docs" / "tutorial.md"


def _modules() -> list[str]:
    return [m.name for m in pkgutil.walk_packages(craftgrn.__path__, "craftgrn.") if ".cli" not in m.name]


@pytest.mark.parametrize("name", _modules())
def test_docstring_examples(name: str) -> None:
    r = doctest.testmod(importlib.import_module(name), optionflags=FLAGS)
    assert r.failed == 0


@pytest.mark.skipif(not TUTORIAL.exists(), reason="tutorial not in this distribution")
def test_tutorial() -> None:
    r = doctest.testfile(str(TUTORIAL), module_relative=False, optionflags=FLAGS)
    assert r.attempted > 0 and r.failed == 0
