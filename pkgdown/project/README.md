# CraftGRN project page

Editable project page (to-do, agreed decisions, model cards, data sources per module) at
<https://oncologylab.github.io/craftgrn/project/>. Anyone with the link can read and edit; no sign-in.

| Path | What it is |
|---|---|
| `index.template.html` | The page (plain HTML + Firebase JS SDK + marked + DOMPurify from CDNs) |
| `build_page.py` | Fills the public Firebase web config into the template -> `pkgdown/assets/project/index.html` (pkgdown copies `pkgdown/assets/` to the site root) |
| `firebase_web_config.json` | Firebase web config of project `craftgrn-setup` (public by design; not a secret) |
| `firestore.rules` | Database rules (deployed to the live project) |
| `test_rules.mjs` | Rule tests for the Firestore emulator |
| `backup.py` | Daily export of every section into `content/` (run by `.github/workflows/project-backup.yml`) |
| `content/` | Backup copy: one Markdown file per section + `sections.json` (version, saved time, editor, note) |

## How editing is protected

- Section ids are fixed (`m1`-`m3` x `todo`, `decisions`, `model_cards`, `data_sources`); other writes are refused.
- Every save writes an immutable revision in the same batch; History in the page lists them and Restore saves an
  old version as a new one. Revisions and sections cannot be deleted.
- A save based on an outdated version is refused (the page warns before replacing someone else's newer text).
- Text <= 400,000 characters per section; at most one save per section every 2 seconds.
- Markdown is sanitised (no scripts or event handlers run).

## Maintenance

- Change the page: edit `index.template.html`, run `python -I pkgdown/project/build_page.py`, commit both files.
- Change the rules: edit `firestore.rules`, run the emulator tests
  (`firebase emulators:exec --only firestore --project demo-craftgrn "node test_rules.mjs"`), then deploy them
  (Firebase console > Firestore > Rules, or the Firebase rules API).
- Undo vandalism: open History on the section and Restore the last good version. If the database is ever lost,
  `content/` holds the last daily copy.
