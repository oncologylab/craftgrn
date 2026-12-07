import { chromium } from '/data/homes/yl814/.codex/browser-tools/node_modules/playwright/index.mjs';
import fs from 'node:fs';
const URL = 'http://127.0.0.1:8899/?emulator=8086';
const live = 'https://firestore.googleapis.com/v1/projects/craftgrn-setup/databases/(default)/documents/sections/';
const md = {};
for (const s of ['todo', 'decisions', 'model_cards', 'data_sources'])
  md[s] = (await (await fetch(live + 'm1__' + s)).json()).fields.text.stringValue;
const b = await chromium.launch();
const ctx = async (name) => { const c = await b.newContext({ viewport: { width: 1300, height: 900 } });
  await c.addInitScript((n) => { if (n) { localStorage.setItem('craftgrn_name', n); } }, name); return c; };
const errs = [];
const open = async (c, hash = '#m1') => { const p = await c.newPage(); p.on('pageerror', (e) => errs.push(e.message)); p.on('console', (m) => { if (m.type() === 'error') errs.push(m.text()); });
  await p.goto(URL + hash); await p.waitForSelector('.ProseMirror'); return p; };
const S = await ctx('Seeder'); const ps = await open(S);
const out = await ps.evaluate(async (md) => window.craftgrnSeed('m1', md, 'copied from the previous page'), md);
console.log('seeded md lengths', Object.fromEntries(Object.entries(out).map(([k, v]) => [k, v.length])), 'orig', Object.fromEntries(Object.entries(md).map(([k, v]) => [k, v.length])));
fs.writeFileSync('seed_md_decisions.md', out.decisions); fs.writeFileSync('seed_md_todo.md', out.todo);
await ps.close();
const A = await ctx('Alice'), B = await ctx('Bob');
const pa = await open(A), pb = await open(B);
await pa.waitForTimeout(1500);
console.log('A sections', await pa.locator('section.sec').count(), 'tables', await pa.locator('.ProseMirror table').count(), 'tasks', await pa.locator('ul[data-type=taskList] li').count());
// concurrent typing in To-do
const ta = pa.locator('#m1__todo .ProseMirror'), tb = pb.locator('#m1__todo .ProseMirror');
await ta.click(); await pa.keyboard.press('Control+Home'); await pa.keyboard.type('ALICE-LINE ');
await tb.click(); await pb.keyboard.press('Control+End'); await pb.keyboard.type(' BOB-END');
const t0 = Date.now();
await pb.waitForFunction(() => document.querySelector('#m1__todo').innerText.includes('ALICE-LINE'), null, { timeout: 10000 });
console.log('B saw Alice after', Date.now() - t0, 'ms');
await pa.waitForFunction(() => document.querySelector('#m1__todo').innerText.includes('BOB-END'), null, { timeout: 10000 });
await pa.waitForTimeout(1500);
console.log('cursor labels in B:', await pb.locator('.rlabel').allInnerTexts(), 'avatars in A:', await pa.locator('#people .avatar').count());
await pb.screenshot({ path: 'two_users_B.png' });
// bold via toolbar + checkbox toggle
await pa.keyboard.press('Control+Home'); await pa.keyboard.press('Shift+End');
await pa.click('#toolbar button[data-k=bold]');
const cb = pa.locator('#m1__todo ul[data-type=taskList] li input').first(); const was = await cb.isChecked(); await cb.click();
await pb.waitForTimeout(2000);
console.log('B bold count', await pb.locator('#m1__todo strong').count(), 'B first checkbox flipped', (await pb.locator('#m1__todo ul[data-type=taskList] li input').first().isChecked()) !== was);
// table insert in model cards
await pa.locator('#m1__model_cards .ProseMirror').click(); await pa.keyboard.press('Control+End');
await pa.click('#toolbar button[data-k=table]'); await pa.click('#tablemenu button[data-tm="0"]');
await pa.keyboard.type('cellA');
await pa.waitForTimeout(4000);
console.log('status A:', await pa.locator('#status').innerText(), '| last edit:', await pa.locator('#lastedit').innerText());
// fresh load sees everything
const C = await ctx('Carol'); const pc = await open(C); await pc.waitForTimeout(2500);
const txt = await pc.locator('#main').innerText();
console.log('fresh load has ALICE / BOB / cellA:', txt.includes('ALICE-LINE'), txt.includes('BOB-END'), txt.includes('cellA'));
const grab = (p) => p.evaluate(() => { const m = document.querySelector('#main').cloneNode(true); m.querySelectorAll('.rcursor').forEach((x) => x.remove()); return m.innerText; });
const same = (await grab(pc)) === (await grab(pa));
console.log('C text == A text:', same);
// history + restore
await pc.click('#m1__todo [data-hist]'); await pc.waitForSelector('.hv');
console.log('versions listed', await pc.locator('.hv').count());
await pc.locator('.hv').last().click(); await pc.screenshot({ path: 'history.png' });
pc.on('dialog', (d) => d.accept());
await pc.click('#restore'); await pc.waitForTimeout(3000);
const ta2 = await pa.evaluate(() => document.querySelector('#m1__todo').innerText);
console.log('after restore, A has ALICE-LINE:', ta2.includes('ALICE-LINE'));
await pa.screenshot({ path: 'page_A.png' });
await pa.screenshot({ path: 'page_A_full.png', fullPage: true });
console.log('errors:', errs.slice(0, 8));
await b.close();
