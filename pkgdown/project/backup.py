"""Daily backup of the project page (https://craftgrn-setup.web.app) into pkgdown/project/content/.
Reads each page's latest snapshot (Modules 1-3, Manuscript) (Firestore, public read; no key needed): one Markdown file per section
+ sections.json (saved time, editor). usage: python pkgdown/project/backup.py"""
import json
import urllib.error
import urllib.request
from pathlib import Path

PROJECT = "craftgrn-setup"
BASE = f"https://firestore.googleapis.com/v1/projects/{PROJECT}/databases/(default)/documents/pages"
MODULE_SECTIONS = ["todo", "decisions", "results", "model_cards", "data_sources"]
PAGES = {"m1": MODULE_SECTIONS, "m2": MODULE_SECTIONS, "m3": MODULE_SECTIONS, "ms": ["figures", "results"]}  # ms = Manuscript
out = Path(__file__).resolve().parent / "content"
meta = {}
for m, sections in PAGES.items():
    try:
        with urllib.request.urlopen(f"{BASE}/{m}", timeout=60) as r:
            f = json.load(r)["fields"]
    except urllib.error.HTTPError as e:
        if e.code == 404:
            continue  # module never written
        raise
    md = {k: v.get("stringValue", "") for k, v in f["md"]["mapValue"].get("fields", {}).items()}
    (out / m).mkdir(parents=True, exist_ok=True)
    for s in sections:
        (out / m / f"{s}.md").write_text(md.get(s, ""), encoding="utf-8")
        meta[f"{m}__{s}"] = dict(saved=f["t"].get("timestampValue", ""), editor=f["by"].get("stringValue", ""))
out.mkdir(parents=True, exist_ok=True)
(out / "sections.json").write_text(json.dumps(meta, indent=1, sort_keys=True) + "\n", encoding="utf-8")
print(f"backed up {len(meta)} sections")
