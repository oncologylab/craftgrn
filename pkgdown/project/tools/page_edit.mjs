#!/usr/bin/env node
// Edit the project page from a script, the same way a person edits it (live for everyone, kept in Version history).
// No key needed. Needs Playwright (env PLAYWRIGHT_MODULE = path to playwright/index.mjs, else the 'playwright' package).
//
//   node tools/page_edit.mjs --page m2 --op read [--section todo]          (reads the saved Markdown; no browser)
//   node tools/page_edit.mjs --page m2 --section todo --op append --md-file note.md --name "Module 2 update" --note "..."
//   ops: replace | append | replace_under --heading H | insert_before --heading H | upsert_line --key K [--heading H]
//        | check --text T [--checked false]        (pages m1 m2 m3 = modules, ms = Manuscript)
//   --ops-file ops.json : a JSON list of edits ({op, section, md, heading, key, text, level, note}) in one browser session
//   sections: todo decisions results model_cards data_sources (modules); figures results (ms)
import fs from "node:fs";

const a = {}; const argv = process.argv.slice(2);
for (let i = 0; i < argv.length; i++) { const k = argv[i].replace(/^--/, ""); const v = argv[i + 1]; if (v === undefined || v.startsWith("--")) a[k] = true; else { a[k] = v; i++; } }
const URL = a.url || process.env.CRAFTGRN_PAGE_URL || "https://craftgrn-setup.web.app/";
if (!/^(m[123]|ms)$/.test(a.page || "")) { console.error("--page m1|m2|m3|ms required"); process.exit(2); }

if (a.op === "read") {
  const r = await fetch(`https://firestore.googleapis.com/v1/projects/craftgrn-setup/databases/(default)/documents/pages/${a.page}?mask.fieldPaths=md&mask.fieldPaths=t&mask.fieldPaths=by`);
  if (!r.ok) { console.error("read failed", r.status); process.exit(1); }
  const f = (await r.json()).fields; const md = Object.fromEntries(Object.entries(f.md.mapValue.fields || {}).map(([k, v]) => [k, v.stringValue || ""]));
  if (a.section) process.stdout.write(md[a.section] || ""); else { console.log(`# saved ${f.t?.timestampValue} by ${f.by?.stringValue}`); for (const [k, v] of Object.entries(md)) console.log(`\n===== ${k} =====\n${v}`); }
  process.exit(0);
}

const ops = a["ops-file"] ? JSON.parse(fs.readFileSync(a["ops-file"], "utf8")) : null;
const o = { op: a.op, section: a.section, heading: a.heading, key: a.key, text: a.text, level: a.level, note: a.note,
  checked: a.checked === undefined ? undefined : a.checked !== "false",
  md: a["md-file"] ? fs.readFileSync(a["md-file"], "utf8") : (a.md === true ? "" : a.md) };
const { chromium } = await import(process.env.PLAYWRIGHT_MODULE || "playwright");
const b = await chromium.launch(); const c = await b.newContext();
const name = String(a.name || "CraftGRN update").slice(0, 40);
await c.addInitScript((n) => localStorage.setItem("craftgrn_name", n), name);
const p = await c.newPage(); const errs = []; p.on("pageerror", (e) => errs.push(e.message));
let code = 0;
try {
  await p.goto(URL + "#" + a.page); await p.waitForSelector(".ProseMirror", { timeout: 60000 });
  await p.waitForFunction(() => document.querySelector("#status")?.innerText.includes("saved"), null, { timeout: 60000 });
  await p.waitForTimeout(1500);   // let edits made in the last moments arrive first
  let md = "";
  for (const one of ops || [o]) { md = await p.evaluate((x) => window.craftgrnEdit(x), one); await p.waitForTimeout(300); }
  await p.waitForFunction(() => window.craftgrnSaved(), null, { timeout: 60000 });
  await p.waitForTimeout(1500);
  if (a.print) console.log(md);
  console.log(`ok: ${a.page} ${ops ? ops.length + " edits" : o.section + " " + o.op}${errs.length ? " (page errors: " + errs.join("; ") + ")" : ""}`);
} catch (e) { console.error("FAILED:", e.message.split("\n")[0]); code = 1; }
await p.close({ runBeforeUnload: false }); await b.close(); process.exit(code);
