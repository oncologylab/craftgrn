"""Ask once, on the first import in an interactive session, whether to download the ready-made models.

Never asks in scripts, tests or non-interactive runs, nor when CRAFTGRN_NO_PROMPT is set. Answers are kept in
<user data folder>/download_prompt.tsv (one line per genome; R reads the same file), so each question is asked
only once.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

LABELS = (("hg38", "human"), ("mm10", "mouse"))


def interactive() -> bool:
    if os.environ.get("CRAFTGRN_NO_PROMPT") or "pytest" in sys.modules or os.environ.get("PYTEST_CURRENT_TEST"):
        return False
    try:
        tty = sys.stdin is not None and sys.stdin.isatty() and sys.stdout.isatty()
    except (AttributeError, ValueError):
        return False
    if not tty:
        return False
    if hasattr(sys, "ps1") or sys.flags.interactive:
        return True
    ip = sys.modules.get("IPython")
    return bool(ip is not None and getattr(ip, "get_ipython", lambda: None)() is not None)


def answers_file() -> Path:
    from craftgrn.tfbs.store import user_dir

    return user_dir() / "download_prompt.tsv"


def read_answers(p: Path) -> dict[str, str]:
    if not p.exists():
        return {}
    out = {}
    for line in p.read_text().splitlines():
        k, _, v = line.partition("\t")
        if k:
            out[k] = v
    return out


def ask_download(ask: object = input, force: bool = False) -> dict[str, str]:
    """The load question; returns the answers given now (genome -> 'yes' / 'no')."""
    if not force and not interactive():
        return {}
    from craftgrn.tfbs.registry import bundles, cache_dir, download_tfbs_models

    p = answers_file()
    old = read_answers(p)
    b = bundles()
    new: dict[str, str] = {}
    for g, label in LABELS:
        row = b[b.genome == g]
        if g in old or row.empty or (cache_dir() / "bundles" / row.file.iloc[0]).exists():
            continue
        mb = round(int(row.bytes.iloc[0]) / 1e6)
        try:
            a = str(ask(f"[craftgrn] Download the ready-made {label} models ({mb} MB)? [y/N] "))  # type: ignore[operator]
        except (EOFError, KeyboardInterrupt):
            a = ""
        new[g] = "yes" if a.strip().lower() in ("y", "yes") else "no"
        p.parent.mkdir(parents=True, exist_ok=True)
        with open(p, "a") as fh:
            fh.write(f"{g}\t{new[g]}\n")
        if new[g] == "yes":
            try:
                download_tfbs_models(g)
                print(f"[craftgrn] {label} models downloaded")
            except (OSError, RuntimeError) as e:
                print(f"[craftgrn] download failed ({e}); predict_tfbs() will try again when it needs the models")
    if new:
        print("[craftgrn] You will not be asked again; predict_tfbs() downloads models when it needs them.")
    return new
