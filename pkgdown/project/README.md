# CraftGRN project page

Shared to-do / agreed decisions / model cards / data sources for Modules 1-3, plus the Manuscript figure plan, at
<https://craftgrn-setup.web.app> and <https://oncologylab.github.io/craftgrn/project/> (same page).
Anyone with the link can read and edit; no sign-in. Editing works like Google Docs: a formatting toolbar, live
editing by several people at once (names and cursors shown), automatic saving, and Version history per section.

| Path | What it is |
|---|---|
| `src/app.js`, `src/shell.js` | The whole page: layout and styles (`shell.js`), TipTap editor + Yjs shared document synced through Firestore (`app.js`) |
| `src/index.html` | Minimal loader of `app.js` |
| `../assets/project/index.html` | The same loader on the GitHub site; it loads `app.js` from Firebase Hosting, so it never needs a site rebuild |
| `build.mjs`, `package.json` | Bundle into `public/` (`npm install && npm run build`) |
| `firebase.json` | Firebase Hosting config (serves `public/`) |
| `firebase_web_config.json` | Firebase web config of project `craftgrn-setup` (public by design; not a secret) |
| `firestore.rules` | Database rules (deployed to the live project) |
| `tests/` | Rule tests and a two-user browser test, run against the Firestore emulator |
| `backup.py`, `content/` | Daily Markdown copy of every section (`.github/workflows/project-backup.yml`) |

## How the data are stored

- `pages/{m1,m2,m3,ms}` (ms = Manuscript, one section `figures`): the page's shared document (Yjs state) + a Markdown copy of each section.
- `pages/{m}/updates`: every edit, append-only; each open page applies them in real time.
- `pages/{m}/versions`: saved versions (automatically every 10 minutes of editing, and before a restore); never
  changed or deleted. Version history shows them; Restore puts an old version back as a new edit.
- `pages/{m}/presence`: who has the page open and where their cursor is.
- `sections`, `revisions`: the earlier Markdown page (2026-12-07), read-only.

## Release a change to the page (about 10 s; both addresses show it at once)

```
cd pkgdown/project && npm install && npm run build
firebase deploy --only hosting --project craftgrn-setup     # Firebase login or a service-account key
```

Rules: edit `firestore.rules`, run `firebase emulators:exec --only firestore "node tests/test_rules.mjs"`, then
`firebase deploy --only firestore:rules --project craftgrn-setup`.

Undo vandalism: open Version history on the section and Restore the last good version. If the database is ever
lost, `content/` holds the last daily copy.

## Edit page content from a script (no rebuild)

Scripts edit the page the way a person does: a headless browser opens the page, applies the edit through
`window.craftgrnEdit`, and the change syncs live and shows up in Version history under the editor name.
No key is needed for content edits.

    node tools/page_edit.mjs --page m1|m2|m3|ms --op read --section todo
    node tools/page_edit.mjs --page m2 --op upsert_line --section results --heading "Benchmark" \
        --key "/r/m2/report.pdf" --md "[report.pdf](https://craftgrn-setup.web.app/r/m2/report.pdf) - what it shows"
    node tools/page_edit.mjs --page m2 --ops-file edits.json      # several edits in one session

Ops: `read`, `replace`, `append`, `replace_under` (text under a heading), `insert_before`, `upsert_line`
(replace or add one bullet found by key), `check` (tick a task). Sections: `todo`, `decisions`, `results`,
`model_cards`, `data_sources` (Module tabs); `figures`, `results` (Manuscript). Set `--name` to a neutral
editor name such as "Module 1 update". Needs `PLAYWRIGHT_MODULE` pointing at playwright's index.mjs.

## Host reports (Results section)

    tools/publish_report.sh m2 path/to/report.pdf "one-line description" "Heading in Results"
    tools/publish_reports.sh list.tsv     # page <TAB> file <TAB> heading <TAB> description, one deploy

The file is copied to `$CRAFTGRN_SITE_DIR/public/r/<page>/` (site dir
`/data/homes/yl814/episcope_test/craftgrn_project_site`), the site is deployed, and a link line is added or
updated in the page's Results section. Reports are public to anyone with the link (not indexed). Spark plan
limits: 10 GB hosted, 360 MB transfer per day, so host summary PDFs and HTML browsers rather than raw tables.
Deploy needs `FIREBASE_BIN` and `GOOGLE_APPLICATION_CREDENTIALS` (the setup key file).

When sections or page keys change, deploy `firestore.rules` BEFORE hosting, or new writes are refused.
