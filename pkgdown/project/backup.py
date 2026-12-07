"""Daily backup of the project page (Firestore, public read) into pkgdown/project/content/.
One Markdown file per section (the current text) + sections.json (version, saved time, editor, note).
No key needed: the database rules allow public reads. usage: python pkgdown/project/backup.py"""
import json
import urllib.error
import urllib.request
from pathlib import Path

PROJECT = "craftgrn-setup"
BASE = f"https://firestore.googleapis.com/v1/projects/{PROJECT}/databases/(default)/documents/sections"
MODULES, SECTIONS = ["m1", "m2", "m3"], ["todo", "decisions", "model_cards", "data_sources"]
out = Path(__file__).resolve().parent / "content"
meta = {}
for m in MODULES:
    for s in SECTIONS:
        sid = f"{m}__{s}"
        try:
            with urllib.request.urlopen(f"{BASE}/{sid}", timeout=60) as r:
                f = json.load(r)["fields"]
        except urllib.error.HTTPError as e:
            if e.code == 404:
                continue  # section never written
            raise
        val = lambda k: next(iter(f.get(k, {"stringValue": ""}).values()))
        (out / m).mkdir(parents=True, exist_ok=True)
        (out / m / f"{s}.md").write_text(val("text"), encoding="utf-8")
        meta[sid] = dict(version=int(val("version") or 0), saved=val("updated"), editor=val("editor"), note=val("note"))
out.mkdir(parents=True, exist_ok=True)
(out / "sections.json").write_text(json.dumps(meta, indent=1, sort_keys=True) + "\n", encoding="utf-8")
print(f"backed up {len(meta)} sections")
