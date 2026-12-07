import { initializeTestEnvironment, assertFails, assertSucceeds } from "@firebase/rules-unit-testing";
import { readFileSync } from "fs";
import { doc, getDoc, setDoc, deleteDoc, updateDoc, writeBatch, serverTimestamp, getDocs, collection } from "firebase/firestore";
const env = await initializeTestEnvironment({ projectId: "demo-craftgrn",
  firestore: { rules: readFileSync("/data/homes/yl814/package/episcope/.claude/worktrees/project-page/pkgdown/project/firestore.rules", "utf8"), host: "127.0.0.1", port: 8085 } });
const db = env.unauthenticatedContext().firestore();
const pad = (v) => String(v).padStart(6, "0");
const rec = (text, version, extra = {}) => ({ text, editor: "tester", note: "", version, vkey: pad(version), updated: serverTimestamp(), ...extra });
function batch(sid, text, version, { rev = true, revText = text, extra = {} } = {}) {
  const b = writeBatch(db);
  b.set(doc(db, "sections", sid), rec(text, version, extra));
  if (rev) b.set(doc(db, "revisions", `${sid}__${pad(version)}`), { section: sid, ...rec(revText, version) });
  return b.commit();
}
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
let n = 0, bad = 0;
async function t(name, p, ok) { n++; try { await (ok ? assertSucceeds(p) : assertFails(p)); console.log("PASS", name); } catch (e) { bad++; console.log("FAIL", name, e.message); } }
await t("read empty section", getDoc(doc(db, "sections", "m2__todo")), true);
await t("create v1 with revision", batch("m2__todo", "- [ ] a", 1), true);
await t("section save without revision", batch("m2__decisions", "x", 1, { rev: false }), false);
await t("unknown section id", batch("m4__todo", "x", 1), false);
await t("extra field", batch("m2__decisions", "x", 1, { extra: { evil: 1 } }), false);
await t("revision text differs from section", batch("m2__decisions", "x", 1, { revText: "y" }), false);
await t("text over 400k", batch("m2__model_cards", "a".repeat(400001), 1), false);
await t("save within 2 s", batch("m2__todo", "- [x] a", 2), false);
await sleep(2200);
await t("stale version (v1 again)", batch("m2__todo", "b", 1), false);
await t("skip version (v3)", batch("m2__todo", "b", 3), false);
await t("next version v2", batch("m2__todo", "- [x] a", 2), true);
await t("overwrite existing revision", setDoc(doc(db, "revisions", "m2__todo__000001"), { section: "m2__todo", ...rec("hacked", 1) }), false);
await t("delete revision", deleteDoc(doc(db, "revisions", "m2__todo__000001")), false);
await t("delete section", deleteDoc(doc(db, "sections", "m2__todo")), false);
await t("other collection write", setDoc(doc(db, "spam", "x"), { a: 1 }), false);
await t("read revisions", getDocs(collection(db, "revisions")), true);
const s = (await getDoc(doc(db, "sections", "m2__todo"))).data();
console.log("final section version", s.version, JSON.stringify(s.text));
console.log(`${n - bad} / ${n} passed`);
await env.cleanup(); process.exit(bad ? 1 : 0);
