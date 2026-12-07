"""Fill the public Firebase web config into the project page template -> pkgdown/assets/project/index.html.
usage: python -I pkgdown/project/build_page.py   (reads pkgdown/project/firebase_web_config.json; the web config is public by design)"""
import json
from pathlib import Path
here = Path(__file__).resolve().parent
cfg = json.loads((here / "firebase_web_config.json").read_text())
keep = {k: cfg[k] for k in ("apiKey", "authDomain", "projectId", "storageBucket", "messagingSenderId", "appId")}
html = (here / "index.template.html").read_text()
assert html.count("__FIREBASE_CONFIG__") == 1
out = here.parent / "assets" / "project" / "index.html"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(html.replace("__FIREBASE_CONFIG__", json.dumps(keep)))
print("wrote", out)
