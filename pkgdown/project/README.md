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
