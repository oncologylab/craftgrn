// CraftGRN project page: Google-Docs-like collaborative editor.
// One Yjs document per module (fields = sections), synced through Firestore:
//   pages/{m}            latest snapshot (Yjs state, base64) + Markdown copy of every section (for the daily backup)
//   pages/{m}/updates    append-only incremental edits (applied by every open page in real time)
//   pages/{m}/versions   immutable saved versions (History -> Preview / Restore)
//   pages/{m}/presence   who is here + live cursors (Yjs awareness)
import { initializeApp } from "firebase/app";
import {
  getFirestore, connectFirestoreEmulator, doc, collection, onSnapshot, addDoc, setDoc, deleteDoc, getDoc, getDocs,
  query, where, orderBy, limit, serverTimestamp, Timestamp, runTransaction,
} from "firebase/firestore";
import * as Y from "yjs";
import { Awareness, encodeAwarenessUpdate, applyAwarenessUpdate, removeAwarenessStates } from "y-protocols/awareness";
import { yCursorPlugin, yXmlFragmentToProseMirrorRootNode } from "y-prosemirror";
import { Editor, Extension } from "@tiptap/core";
import StarterKit from "@tiptap/starter-kit";
import Collaboration from "@tiptap/extension-collaboration";
import TaskList from "@tiptap/extension-task-list";
import TaskItem from "@tiptap/extension-task-item";
import Table from "@tiptap/extension-table";
import TableRow from "@tiptap/extension-table-row";
import TableCell from "@tiptap/extension-table-cell";
import TableHeader from "@tiptap/extension-table-header";
import Link from "@tiptap/extension-link";
import Underline from "@tiptap/extension-underline";
import Highlight from "@tiptap/extension-highlight";
import Placeholder from "@tiptap/extension-placeholder";
import TurndownService from "turndown";
import { gfm } from "turndown-plugin-gfm";
import { marked } from "marked";
import { CSS, SHELL, ICONS } from "./shell.js";

// The page builds its own layout, so any address that loads app.js (Firebase Hosting, the GitHub site) shows the same page.
const CONFIG = typeof __FIREBASE_CONFIG__ !== "undefined" ? __FIREBASE_CONFIG__ : window.CRAFTGRN_FIREBASE;
{
  const st = document.createElement("style"); st.textContent = CSS; document.head.appendChild(st);
  if (!document.querySelector('meta[name="viewport"]')) document.head.insertAdjacentHTML("beforeend", '<meta name="viewport" content="width=device-width, initial-scale=1">');
  if (!document.title) document.title = "CraftGRN project notes";
  document.body.innerHTML = SHELL;
}
const MODULES = [
  { id: "m1", name: "Module 1 - CraftTFBS", sub: "TF binding sites" },
  { id: "m2", name: "Module 2 - CraftTFregulon", sub: "TF -> target genes" },
  { id: "m3", name: "Module 3 - CraftDiffNet", sub: "condition networks" },
  { id: "ms", name: "Manuscript", sub: "figures and text", sections: [{ id: "figures", name: "Figures" }, { id: "results", name: "Files" }] },
];
const MODULE_SECTIONS = [
  { id: "todo", name: "To-do" },
  { id: "decisions", name: "Agreed decisions" },
  { id: "results", name: "Results" },
  { id: "model_cards", name: "Model cards" },
  { id: "data_sources", name: "Data sources" },
];
const sectionsOf = (mid) => MODULES.find((m) => m.id === mid).sections || MODULE_SECTIONS;
const COLORS = ["#2f5bea", "#d64545", "#1e9e6a", "#7b4dff", "#e07a10", "#0f97b5", "#a0522d", "#d4458f"];
const VERSION_EVERY_MS = 10 * 60 * 1000;   // auto-save a History version at most every 10 min while editing
const SNAPSHOT_IDLE_MS = 2500;             // write the snapshot 2.5 s after the last local edit
const OVERLAP_MS = 120 * 1000;             // re-read edits this far before the snapshot time (edits are idempotent)

const params = new URLSearchParams(location.search);
const app = initializeApp(CONFIG);
const db = getFirestore(app);
if (params.get("emulator")) connectFirestoreEmulator(db, "127.0.0.1", Number(params.get("emulator")) || 8080);

const $ = (s, el = document) => el.querySelector(s);
const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const b64 = (u8) => { let s = ""; for (let i = 0; i < u8.length; i += 0x8000) s += String.fromCharCode.apply(null, u8.subarray(i, i + 0x8000)); return btoa(s); };
const unb64 = (s) => Uint8Array.from(atob(s), (c) => c.charCodeAt(0));
const when = (ts) => (ts && ts.toDate ? ts.toDate() : null);
const ago = (d) => {
  if (!d) return "";
  const s = (Date.now() - d.getTime()) / 1000;
  if (s < 60) return "just now"; if (s < 3600) return `${Math.round(s / 60)} min ago`;
  if (s < 86400) return `${Math.round(s / 3600)} h ago`;
  return d.toLocaleString([], { dateStyle: "medium", timeStyle: "short" });
};

// ---------- user name ----------
let me = { name: localStorage.getItem("craftgrn_name") || "", color: localStorage.getItem("craftgrn_color") || COLORS[Math.floor(Math.random() * COLORS.length)] };
localStorage.setItem("craftgrn_color", me.color);
function askName(force) {
  return new Promise((resolve) => {
    if (me.name && !force) return resolve(me.name);
    const dlg = $("#namedlg"); const inp = $("#nameinput");
    inp.value = me.name; dlg.showModal(); inp.focus();
    dlg.onclose = () => {
      const v = inp.value.trim().slice(0, 40);
      if (v) { me.name = v; localStorage.setItem("craftgrn_name", v); }
      if (!me.name) { me.name = "Guest"; }
      setMe();
      if (page) page.awareness.setLocalStateField("user", { name: me.name, color: me.color });
      resolve(me.name);
    };
  });
}

// ---------- Markdown copy (for the backup) ----------
const td = new TurndownService({ headingStyle: "atx", bulletListMarker: "*", codeBlockStyle: "fenced" });
td.use(gfm);
td.addRule("taskItem", {
  filter: (n) => n.nodeName === "LI" && n.getAttribute("data-type") === "taskItem",
  replacement: (content, n) => `* [${n.getAttribute("data-checked") === "true" ? "x" : " "}] ${content.replace(/^\s+|\s+$/g, "").replace(/\n+/g, "\n  ")}\n`,
});
td.addRule("taskCheckbox", { filter: (n) => n.nodeName === "LABEL" && n.parentNode && n.parentNode.getAttribute && n.parentNode.getAttribute("data-type") === "taskItem", replacement: () => "" });
td.addRule("cellParagraph", { filter: (n) => n.nodeName === "P" && n.parentNode && /^(TD|TH)$/.test(n.parentNode.nodeName), replacement: (c, n) => (n.previousElementSibling ? "<br>" : "") + c });
td.addRule("taskList", { filter: (n) => n.nodeName === "UL" && n.getAttribute("data-type") === "taskList", replacement: (c) => "\n\n" + c.replace(/\n+$/, "") + "\n\n" });
td.escape = (s) => s.replace(/\\/g, "\\\\").replace(/^(#{1,6} |>|[-+*] )/g, "\\$1");
// Editor HTML -> plain GitHub tables / tight lists before Turndown (cells and list items hold <p> in the editor).
function tidyHtml(html) {
  const d = document.createElement("div"); d.innerHTML = html;
  d.querySelectorAll("colgroup").forEach((x) => x.remove());
  d.querySelectorAll("table").forEach((tb) => {
    tb.removeAttribute("style");
    const rows = tb.querySelectorAll("tr"); if (!rows.length || tb.querySelector("thead")) return;
    const th = document.createElement("thead"); th.appendChild(rows[0]);
    rows[0].querySelectorAll("td").forEach((c) => { const h = document.createElement("th"); h.innerHTML = c.innerHTML; c.replaceWith(h); });
    tb.insertBefore(th, tb.firstChild);
  });
  d.querySelectorAll("td, th").forEach((c) => {
    c.removeAttribute("colspan"); c.removeAttribute("rowspan");
    c.innerHTML = [...c.children].filter((x) => x.nodeName === "P").length === c.children.length
      ? [...c.children].map((x) => x.innerHTML).join("<br>") : c.innerHTML;
  });
  d.querySelectorAll("li > p:only-child").forEach((p) => p.replaceWith(...p.childNodes));
  d.querySelectorAll('li[data-type="taskItem"] > div > p:only-child').forEach((p) => p.replaceWith(...p.childNodes));
  return d.innerHTML;
}
const toMarkdown = (html) => td.turndown(tidyHtml(html)).replace(/([^\n])\n(#{1,6} )/g, "$1\n\n$2").replace(/(^#{1,6} .*)\n(?=[^\n])/gm, "$1\n\n").replace(/\n{3,}/g, "\n\n").trim() + "\n";

// Markdown (old page) -> editor HTML: GitHub task items become editor checklists.
function markdownToHtml(md) {
  const tmp = document.createElement("div");
  tmp.innerHTML = marked.parse(md || "", { gfm: true });
  tmp.querySelectorAll("li").forEach((li) => {
    const cb = li.querySelector(":scope > input[type=checkbox], :scope > p > input[type=checkbox]");
    if (!cb) return;
    const checked = cb.checked || cb.hasAttribute("checked");
    cb.remove();
    li.setAttribute("data-type", "taskItem"); li.setAttribute("data-checked", checked ? "true" : "false");
    const ul = li.parentElement; if (ul) ul.setAttribute("data-type", "taskList");
  });
  return tmp.innerHTML;
}

// ---------- editor factory ----------
function makeEditor(el, ydoc, field, awareness) {
  const Cursors = Extension.create({
    name: "cursors_" + field,
    addProseMirrorPlugins() {
      return [yCursorPlugin(awareness, {
        cursorBuilder: (u) => {
          const c = document.createElement("span"); c.className = "rcursor"; c.style.borderColor = u.color;
          const l = document.createElement("span"); l.className = "rlabel"; l.style.background = u.color; l.textContent = u.name;
          c.appendChild(l); return c;
        },
        selectionBuilder: (u) => ({ style: `background-color: ${u.color}33`, class: "rsel" }),
      })];
    },
  });
  return new Editor({
    element: el,
    extensions: [
      StarterKit.configure({ history: false }),
      Collaboration.configure({ document: ydoc, field }),
      Cursors,
      Underline, Highlight,
      Link.configure({ openOnClick: false, autolink: true, HTMLAttributes: { target: "_blank", rel: "noopener noreferrer" } }),
      TaskList, TaskItem.configure({ nested: true }),
      Table.configure({ resizable: false }), TableRow, TableHeader, TableCell,
      Placeholder.configure({ placeholder: "Click here and start typing..." }),
    ],
  });
}

// ---------- one module page ----------
let page = null;
let activeEditor = null;

class ModulePage {
  constructor(mid) {
    this.mid = mid;
    this.ydoc = new Y.Doc();
    this.awareness = new Awareness(this.ydoc);
    this.awareness.setLocalStateField("user", { name: me.name || "Guest", color: me.color });
    this.editors = {};
    this.unsubs = [];
    this.pending = 0; this.outbox = []; this.flushTimer = null; this.snapTimer = null;
    this.dirtySinceSnap = false; this.lastVersionAt = 0; this.loaded = false; this.closed = false;
    this.base = doc(db, "pages", mid);
  }

  async open() {
    status("Loading...");
    let snap = null;
    try { snap = await getDoc(this.base); } catch (e) { status("Offline - cannot load", true); throw e; }
    let upTo = null;
    if (snap.exists()) {
      const d = snap.data();
      try { Y.applyUpdate(this.ydoc, unb64(d.state), "remote"); upTo = d.upTo; this.maxT = d.upTo; }
      catch (e) { await this.loadLatestVersion(); }
      this.lastVersionAt = when(d.versionAt)?.getTime() || 0;
      this.showSaved(when(d.t), d.by);
    }
    // all edits since the snapshot (with overlap), then live
    const since = upTo ? Timestamp.fromMillis(upTo.toMillis() - OVERLAP_MS) : Timestamp.fromMillis(0);
    const q = query(collection(this.base, "updates"), where("t", ">=", since), orderBy("t"));
    this.unsubs.push(onSnapshot(q, (qs) => {
      for (const ch of qs.docChanges()) {
        const dt = ch.doc.data().t;
        if (dt && (!this.maxT || dt.toMillis() > this.maxT.toMillis())) this.maxT = dt;
        if (ch.type !== "added" || ch.doc.metadata.hasPendingWrites) continue;
        try { Y.applyUpdate(this.ydoc, unb64(ch.doc.data().u), "remote"); } catch (e) { console.warn("bad update", ch.doc.id); }
      }
      this.loaded = true;
    }, () => status("Connection problem - retrying", true)));

    // presence + cursors
    const pres = collection(this.base, "presence");
    this.unsubs.push(onSnapshot(pres, (qs) => {
      for (const ch of qs.docChanges()) {
        const cid = Number(ch.doc.id);
        if (cid === this.ydoc.clientID) continue;
        if (ch.type === "removed") { removeAwarenessStates(this.awareness, [cid], "remote"); continue; }
        const d = ch.doc.data();
        if (!d.aw || !d.t || Date.now() - d.t.toMillis() > 60000) continue;
        try { applyAwarenessUpdate(this.awareness, unb64(d.aw), "remote"); } catch (e) { /* ignore */ }
      }
    }));
    // 'change' = a real state change (name, cursor); 'update' also fires for the 15 s keep-alive,
    // which is only sent while this person is active (keeps database writes low for idle tabs)
    this.awareness.on("change", ({ added, updated, removed }, origin) => {
      drawPeople();
      if (origin !== "remote" && [...added, ...updated, ...removed].includes(this.ydoc.clientID)) this.queuePresence(false);
    });
    this.awareness.on("update", ({ added, updated, removed }, origin) => {
      if (origin !== "remote" && [...added, ...updated, ...removed].includes(this.ydoc.clientID)) this.queuePresence(true);
    });

    // local edits -> Firestore
    this.ydoc.on("update", (u, origin) => {
      if (origin === "remote" || this.closed) return;
      this.outbox.push(u); this.dirtySinceSnap = true; this.lastLocalEdit = Date.now();
      this.status();
      clearTimeout(this.flushTimer);
      this.flushTimer = setTimeout(() => this.flush(), this.outbox.length > 40 ? 0 : 350);
      clearTimeout(this.snapTimer);
      this.snapTimer = setTimeout(() => this.writeSnapshot(), SNAPSHOT_IDLE_MS);
    });

    // editors
    const main = $("#main"); main.innerHTML = "";
    for (const s of sectionsOf(this.mid)) {
      const sec = document.createElement("section");
      sec.className = "sec"; sec.id = `${this.mid}__${s.id}`;
      sec.innerHTML = `<div class="sechead"><h2>${esc(s.name)}</h2><button class="lnk" data-hist="${s.id}" title="See and restore earlier versions of this section">${ICONS.history}<span>History</span></button></div><div class="ed"></div>`;
      main.appendChild(sec);
      const ed = makeEditor($(".ed", sec), this.ydoc, s.id, this.awareness);
      ed.on("focus", () => { activeEditor = ed; ensureName(); syncToolbar(); });
      ed.on("selectionUpdate", () => { if (ed === activeEditor) syncToolbar(); });
      ed.on("transaction", () => { if (ed === activeEditor) syncToolbar(); });
      ed.on("update", () => drawOutline());
      this.editors[s.id] = ed;
    }
    activeEditor = Object.values(this.editors)[0];
    syncToolbar();
    drawOutline();
    this.status();
    this.queuePresence(false);
  }

  async loadLatestVersion() {
    const qs = await getDocs(query(collection(this.base, "versions"), orderBy("t", "desc"), limit(1)));
    qs.forEach((d) => Y.applyUpdate(this.ydoc, unb64(d.data().state), "remote"));
  }

  async flush() {
    if (!this.outbox.length) return;
    const u = Y.mergeUpdates(this.outbox); this.outbox = [];
    this.pending++; this.status();
    try { await addDoc(collection(this.base, "updates"), { u: b64(u), t: serverTimestamp(), by: me.name || "Guest" }); }
    catch (e) { console.warn(e); this.outbox.unshift(u); setTimeout(() => this.flush(), 3000); status("Not saved - retrying", true); }
    finally { this.pending--; this.status(); }
  }

  markdownAll() {
    const md = {};
    for (const s of sectionsOf(this.mid)) md[s.id] = toMarkdown(this.editors[s.id].getHTML());
    return md;
  }

  async writeSnapshot(note) {
    if (this.closed || (!this.dirtySinceSnap && !note)) return;
    await this.flush();
    this.dirtySinceSnap = false;
    const state = b64(Y.encodeStateAsUpdate(this.ydoc));
    const md = this.markdownAll();
    const now = Date.now();
    const makeVersion = note || now - this.lastVersionAt > VERSION_EVERY_MS;
    const data = { state, md, upTo: this.maxT || serverTimestamp(), t: serverTimestamp(), by: me.name || "Guest",
                   versionAt: makeVersion ? serverTimestamp() : Timestamp.fromMillis(this.lastVersionAt || 0) };
    try {
      await setDoc(this.base, data);
      if (makeVersion) {
        this.lastVersionAt = now;
        await addDoc(collection(this.base, "versions"), { state, md, t: serverTimestamp(), by: me.name || "Guest", note: note || "" });
      }
      this.showSaved(new Date(), me.name);
    } catch (e) { console.warn(e); this.dirtySinceSnap = true; }
  }

  queuePresence(renew) {
    if (this.closed) return;
    if (renew && (document.hidden || Date.now() - (lastActivity || 0) > 5 * 60000)) return;
    if (this.presT) return;
    this.presT = setTimeout(async () => {
      this.presT = null;
      try {
        await setDoc(doc(this.base, "presence", String(this.ydoc.clientID)), {
          aw: b64(encodeAwarenessUpdate(this.awareness, [this.ydoc.clientID])), name: me.name || "Guest", t: serverTimestamp(),
        });
      } catch (e) { /* presence is best effort */ }
    }, 600);
  }

  status() {
    if (this.pending || this.outbox.length) status("Saving...");
    else if (!navigator.onLine) status("Offline - your edits will sync when you are back online", true);
    else status("All changes saved");
  }

  showSaved(d, by) { $("#lastedit").textContent = d ? `Last edit ${ago(d)}${by ? " by " + by : ""}` : ""; this.lastSaved = { d, by }; }

  async close() {
    this.closed = true;
    await this.flush();
    if (this.dirtySinceSnap) { this.closed = false; await this.writeSnapshot(); this.closed = true; }
    this.unsubs.forEach((u) => u());
    try { await deleteDoc(doc(this.base, "presence", String(this.ydoc.clientID))); } catch (e) { /* ignore */ }
    Object.values(this.editors).forEach((e) => e.destroy());
    this.awareness.destroy();
  }
}

// ---------- people bar ----------
function drawPeople() {
  if (!page) return;
  const seen = new Map();
  page.awareness.getStates().forEach((st, cid) => {
    if (!st.user) return;
    const key = cid === page.ydoc.clientID ? "me" : st.user.name + st.user.color;
    if (!seen.has(key)) seen.set(key, { ...st.user, me: cid === page.ydoc.clientID });
  });
  $("#people").innerHTML = [...seen.values()].sort((a, b) => b.me - a.me).map((u) =>
    `<span class="avatar" style="background:${esc(u.color)}" title="${esc(u.name)}${u.me ? " (you)" : ""}">${esc((u.name || "?").trim().slice(0, 1).toUpperCase())}</span>`).join("");
}

// ---------- toolbar ----------
const TB = [
  { k: "undo", t: "Undo (Ctrl+Z)", i: ICONS.undo, run: (e) => e.commands.undo() },
  { k: "redo", t: "Redo (Ctrl+Y)", i: ICONS.redo, run: (e) => e.commands.redo() },
  "|",
  { k: "style", select: true },
  "|",
  { k: "bold", t: "Bold (Ctrl+B)", i: ICONS.bold, run: (e) => e.chain().focus().toggleBold().run(), on: (e) => e.isActive("bold") },
  { k: "italic", t: "Italic (Ctrl+I)", i: ICONS.italic, run: (e) => e.chain().focus().toggleItalic().run(), on: (e) => e.isActive("italic") },
  { k: "underline", t: "Underline (Ctrl+U)", i: ICONS.underline, run: (e) => e.chain().focus().toggleUnderline().run(), on: (e) => e.isActive("underline") },
  { k: "strike", t: "Strikethrough", i: ICONS.strike, run: (e) => e.chain().focus().toggleStrike().run(), on: (e) => e.isActive("strike") },
  { k: "highlight", t: "Highlight", i: ICONS.highlight, run: (e) => e.chain().focus().toggleHighlight().run(), on: (e) => e.isActive("highlight") },
  { k: "link", t: "Insert link (Ctrl+K)", i: ICONS.link, run: (e) => doLink(e), on: (e) => e.isActive("link") },
  "|",
  { k: "bullet", t: "Bulleted list", i: ICONS.bullet, run: (e) => e.chain().focus().toggleBulletList().run(), on: (e) => e.isActive("bulletList") },
  { k: "ordered", t: "Numbered list", i: ICONS.ordered, run: (e) => e.chain().focus().toggleOrderedList().run(), on: (e) => e.isActive("orderedList") },
  { k: "task", t: "Checklist", i: ICONS.task, run: (e) => e.chain().focus().toggleTaskList().run(), on: (e) => e.isActive("taskList") },
  { k: "outdent", t: "Decrease indent (Shift+Tab)", i: ICONS.outdent, run: (e) => e.chain().focus().liftListItem(e.isActive("taskItem") ? "taskItem" : "listItem").run() },
  { k: "indent", t: "Increase indent (Tab)", i: ICONS.indent, run: (e) => e.chain().focus().sinkListItem(e.isActive("taskItem") ? "taskItem" : "listItem").run() },
  "|",
  { k: "table", t: "Table", i: ICONS.table + ICONS.chevron, menu: true },
  { k: "clear", t: "Clear formatting", i: ICONS.clear, run: (e) => e.chain().focus().unsetAllMarks().clearNodes().run() },
];
const TABLE_MENU = [
  ["Insert table (3 x 3)", (e) => e.chain().focus().insertTable({ rows: 3, cols: 3, withHeaderRow: true }).run()],
  ["Add row below", (e) => e.chain().focus().addRowAfter().run()],
  ["Add row above", (e) => e.chain().focus().addRowBefore().run()],
  ["Add column right", (e) => e.chain().focus().addColumnAfter().run()],
  ["Add column left", (e) => e.chain().focus().addColumnBefore().run()],
  ["Delete row", (e) => e.chain().focus().deleteRow().run()],
  ["Delete column", (e) => e.chain().focus().deleteColumn().run()],
  ["Delete table", (e) => e.chain().focus().deleteTable().run()],
];
function buildToolbar() {
  const bar = $("#toolbar");
  bar.innerHTML = TB.map((b) => {
    if (b === "|") return '<span class="sep"></span>';
    if (b.select) return `<select id="tbstyle" title="Text style"><option value="p">Normal text</option><option value="1">Title</option><option value="2">Heading</option><option value="3">Subheading</option></select>`;
    return `<button type="button" data-k="${b.k}" title="${b.t}">${b.i}</button>`;
  }).join("") + `<div id="tablemenu" class="menu" hidden>${TABLE_MENU.map((m, i) => `<button type="button" data-tm="${i}">${m[0]}</button>`).join("")}</div>`;
  bar.addEventListener("mousedown", (ev) => { if (ev.target.closest("button")) ev.preventDefault(); });
  bar.addEventListener("click", (ev) => {
    const btn = ev.target.closest("button"); if (!btn || !activeEditor) return;
    if (btn.dataset.tm) { TABLE_MENU[+btn.dataset.tm][1](activeEditor); $("#tablemenu").hidden = true; return; }
    const b = TB.find((x) => x.k === btn.dataset.k); if (!b) return;
    if (b.menu) { const m = $("#tablemenu"); m.hidden = !m.hidden; m.style.left = btn.offsetLeft + "px"; return; }
    b.run(activeEditor); syncToolbar();
  });
  $("#tbstyle").addEventListener("change", (ev) => {
    const v = ev.target.value; const e = activeEditor; if (!e) return;
    if (v === "p") e.chain().focus().setParagraph().run(); else e.chain().focus().setHeading({ level: +v }).run();
  });
  document.addEventListener("click", (ev) => { if (!ev.target.closest("#toolbar")) $("#tablemenu").hidden = true; });
}
function syncToolbar() {
  const e = activeEditor; if (!e) return;
  for (const b of TB) {
    if (b === "|" || !b.on) continue;
    const el = $(`#toolbar button[data-k="${b.k}"]`); if (el) el.classList.toggle("on", !!b.on(e));
  }
  const s = $("#tbstyle");
  s.value = e.isActive("heading", { level: 1 }) ? "1" : e.isActive("heading", { level: 2 }) ? "2" : e.isActive("heading", { level: 3 }) ? "3" : "p";
}
function doLink(e) {
  const prev = e.getAttributes("link").href || "";
  const url = prompt("Link address (leave empty to remove the link)", prev || "https://");
  if (url === null) return;
  if (!url.trim() || url.trim() === "https://") { e.chain().focus().extendMarkRange("link").unsetLink().run(); return; }
  if (e.state.selection.empty && !e.isActive("link")) e.chain().focus().insertContent(`<a href="${esc(url)}">${esc(url)}</a>`).run();
  else e.chain().focus().extendMarkRange("link").setLink({ href: url.trim() }).run();
}

// ---------- link bubble (click a link: Open / Edit / Remove; Ctrl or Cmd + click opens it) ----------
let linkBubble = null;
function hideLinkBubble() { if (linkBubble) { linkBubble.remove(); linkBubble = null; } }
function editorOf(node) { return page && Object.values(page.editors).find((ed) => ed.view.dom.contains(node)); }
function onLinkClick(ev) {
  if (ev.target.closest("#linkbubble")) return;
  const a = ev.target.closest(".ProseMirror a[href]");
  if (!a) { hideLinkBubble(); return; }
  const href = a.getAttribute("href");
  if (ev.ctrlKey || ev.metaKey) { ev.preventDefault(); window.open(href, "_blank", "noopener"); return; }
  ev.preventDefault();
  hideLinkBubble();
  const ed = editorOf(a);
  const b = document.createElement("div"); b.id = "linkbubble";
  const shown = href.replace(/^https?:\/\//, "");
  b.innerHTML = `<a class="lbopen" href="${esc(href)}" target="_blank" rel="noopener noreferrer">${ICONS.link || ""}<span>Open</span></a>
    <span class="lburl" title="${esc(href)}">${esc(shown.length > 60 ? shown.slice(0, 57) + "..." : shown)}</span>
    <button class="lbedit" title="Edit link">Edit</button><button class="lbdel" title="Remove link">Remove</button>`;
  document.body.appendChild(b); linkBubble = b;
  const r = a.getBoundingClientRect();
  const left = Math.max(8, Math.min(r.left + scrollX, scrollX + innerWidth - b.offsetWidth - 8));
  b.style.left = left + "px"; b.style.top = (r.bottom + scrollY + 6) + "px";
  b.querySelector(".lbopen").addEventListener("click", () => setTimeout(hideLinkBubble, 0));
  const select = () => { const pos = ed.view.posAtDOM(a, 0) + 1; ed.chain().focus().setTextSelection(pos).extendMarkRange("link").run(); };
  b.querySelector(".lbedit").addEventListener("click", () => { hideLinkBubble(); if (ed) { select(); doLink(ed); } });
  b.querySelector(".lbdel").addEventListener("click", () => { hideLinkBubble(); if (ed) { select(); ed.chain().focus().unsetLink().run(); } });
}

// ---------- version history ----------
async function showHistory(sid) {
  const dlg = $("#histdlg"); const box = $("#histbody");
  const sname = sectionsOf(page.mid).find((s) => s.id === sid).name;
  $("#histtitle").textContent = `Version history - ${sname}`;
  box.innerHTML = "<p>Loading...</p>"; dlg.showModal();
  const qs = await getDocs(query(collection(page.base, "versions"), orderBy("t", "desc"), limit(200)));
  const vers = []; qs.forEach((d) => vers.push({ id: d.id, ...d.data() }));
  if (!vers.length) { box.innerHTML = "<p>No saved versions yet. A version is kept automatically every 10 minutes while people edit.</p>"; return; }
  let prev = null; const rows = [];
  for (let i = vers.length - 1; i >= 0; i--) { const v = vers[i]; v.changed = !prev || (prev.md || {})[sid] !== (v.md || {})[sid]; prev = v; }
  box.innerHTML = `<div class="histgrid"><div class="histlist">${vers.map((v, i) =>
    `<button class="hv${v.changed ? "" : " same"}" data-i="${i}"><b>${esc(when(v.t)?.toLocaleString([], { dateStyle: "medium", timeStyle: "short" }) || "")}</b><br><span>${esc(v.by)}${v.note ? " - " + esc(v.note) : ""}${v.changed ? "" : " (this section unchanged)"}</span></button>`).join("")}</div>
    <div class="histprev"><p class="muted">Pick a version on the left to preview it.</p></div></div>`;
  box.querySelectorAll(".hv").forEach((b) => b.addEventListener("click", () => {
    box.querySelectorAll(".hv").forEach((x) => x.classList.remove("on")); b.classList.add("on");
    const v = vers[+b.dataset.i];
    const html = marked.parse((v.md || {})[sid] || "");
    $(".histprev", box).innerHTML = `<div class="prevbar"><span>${esc(when(v.t)?.toLocaleString() || "")} - ${esc(v.by)}</span>
      <button class="btn primary" id="restore">Restore this version</button></div><div class="prevdoc">${html}</div>`;
    $("#restore").onclick = async () => {
      if (!confirm(`Replace the current "${sname}" with this version? The current text stays in Version history.`)) return;
      await ensureName();
      const tmp = new Y.Doc(); Y.applyUpdate(tmp, unb64(v.state));
      const ed = page.editors[sid];
      const node = yXmlFragmentToProseMirrorRootNode(tmp.getXmlFragment(sid), ed.schema);
      ed.commands.setContent(node.toJSON());
      await page.writeSnapshot(`restored ${sname} from ${when(v.t)?.toLocaleString() || "an earlier version"}`);
      dlg.close();
    };
  }));
}

// ---------- seeding from the previous Markdown page (admin, one time) ----------
window.craftgrnSeed = async (mid, sectionsMd, note) => {
  if (!page || page.mid !== mid) throw new Error("open the module first");
  const exists = (await getDoc(page.base)).exists();
  if (exists) throw new Error("already seeded");
  me.name = "Project page"; page.awareness.setLocalStateField("user", { name: me.name, color: me.color });
  for (const s of sectionsOf(mid)) page.editors[s.id].commands.setContent(markdownToHtml(sectionsMd[s.id] || ""));
  await page.writeSnapshot(note);
  return page.markdownAll();
};

// ---------- scripted edits (tools/page_edit.mjs) ----------
// Same path as a person typing: the change goes through the editor, syncs live and is kept in Version history.
//   read                                   -> Markdown of every section
//   replace        section md              -> section text = md
//   append         section md              -> md added at the end of the section
//   replace_under  section heading md [level] -> text below the heading (to the next heading of the same or higher level) = md;
//                                             heading added at the end if missing
//   insert_before  section heading md      -> md inserted just above the heading
//   upsert_line    section heading key md  -> the bullet or checklist item whose own line contains `key` (text or link) gets md as
//                                             its line (sub-items kept; '[x] ' / '[ ] ' sets a checklist tick); else md is added under
//                                             the heading (a checklist line joins the checklist)
//   check          section text [checked]  -> tick (or untick) the checklist item containing text
window.craftgrnEdit = async (o) => {
  if (!page) throw new Error("page not open");
  if (o.op === "read") return page.markdownAll();
  const ed = page.editors[o.section]; if (!ed) throw new Error("no section " + o.section + " on " + page.mid);
  const html = o.md != null ? markdownToHtml(o.md) : "";
  const blocks = []; ed.state.doc.forEach((n, pos) => blocks.push({ n, pos }));
  const end = () => ed.state.doc.content.size;
  const findHeading = (t) => blocks.find((b) => b.n.type.name === "heading" && b.n.textContent.trim() === String(t).trim());
  const regionEnd = (h) => { const nx = blocks.find((b) => b.pos > h.pos && b.n.type.name === "heading" && b.n.attrs.level <= h.n.attrs.level); return nx ? nx.pos : end(); };
  const lvl = Math.min(Math.max(+(o.level || 2), 1), 3);
  const isEmptyDoc = () => ed.state.doc.childCount === 1 && ed.state.doc.firstChild.type.name === "paragraph" && !ed.state.doc.firstChild.textContent;
  const appendAtEnd = (h) => { if (isEmptyDoc()) ed.commands.setContent(h); else ed.commands.insertContentAt(end(), h); };
  if (o.op === "replace") ed.commands.setContent(html);
  else if (o.op === "append") appendAtEnd(html);
  else if (o.op === "insert_before") { const h = findHeading(o.heading); if (!h) throw new Error("heading not found: " + o.heading); ed.commands.insertContentAt(h.pos, html); }
  else if (o.op === "replace_under") {
    const h = findHeading(o.heading);
    if (!h) appendAtEnd(`<h${lvl}>${esc(o.heading)}</h${lvl}>` + html);
    else { const from = h.pos + h.n.nodeSize, to = regionEnd(h); ed.commands.insertContentAt(from === to ? from : { from, to }, html || "<p></p>"); }
  } else if (o.op === "upsert_line") {
    // md may be a checklist line ("[ ] text" / "[x] text", optional leading "* "); the item keeps its type and its sub-items
    const tm = /^\s*(?:[*+-]\s+)?\[([ xX])\]\s+/.exec(o.md || "");
    const body = tm ? (o.md || "").slice(tm[0].length) : (o.md || "").replace(/^\s*[*+-]\s+/, "");
    const inline = marked.parseInline(body); let hit = null;
    const hasKey = (n) => { if (n.textContent.includes(o.key)) return true; let f = false;
      n.descendants((t) => { if (t.marks.some((m) => m.type.name === "link" && String(m.attrs.href || "").includes(o.key))) f = true; return !f; }); return f; };
    const own = (n) => n.firstChild && n.firstChild.type.name === "paragraph" ? n.firstChild : null;
    ed.state.doc.descendants((n, pos) => {
      if (!hit && (n.type.name === "listItem" || n.type.name === "taskItem") && own(n) && hasKey(own(n))) hit = { n, pos };
      return !hit; });
    if (hit) {
      const p = own(hit.n), from = hit.pos + 1;
      ed.commands.insertContentAt({ from, to: from + p.nodeSize }, `<p>${inline}</p>`);
      const now = ed.state.doc.nodeAt(hit.pos);
      if (tm && now && now.type.name === "taskItem")
        ed.chain().command(({ tr }) => { tr.setNodeMarkup(hit.pos, null, { ...now.attrs, checked: tm[1] !== " " }); return true; }).run();
    } else {
      const li = tm ? `<li data-type="taskItem" data-checked="${tm[1] !== " "}"><p>${inline}</p></li>` : `<li><p>${inline}</p></li>`;
      const listName = tm ? "taskList" : "bulletList", wrap = tm ? `<ul data-type="taskList">${li}</ul>` : `<ul>${li}</ul>`;
      const h = o.heading ? findHeading(o.heading) : null;
      if (o.heading && !h) appendAtEnd(`<h${lvl}>${esc(o.heading)}</h${lvl}>` + wrap);
      else {
        const to = h ? regionEnd(h) : end();
        const last = blocks.filter((b) => b.pos < to && (!h || b.pos > h.pos)).pop();
        if (last && last.n.type.name === listName) ed.commands.insertContentAt(last.pos + last.n.nodeSize - 1, li);
        else if (!h) appendAtEnd(wrap);
        else ed.commands.insertContentAt(to, wrap);
      }
    }
  } else if (o.op === "check") {
    let hit = null;
    ed.state.doc.descendants((n, pos) => { if (!hit && n.type.name === "taskItem" && n.textContent.includes(o.text)) hit = { n, pos }; return !hit; });
    if (!hit) throw new Error("checklist item not found: " + o.text);
    ed.chain().command(({ tr }) => { tr.setNodeMarkup(hit.pos, null, { ...hit.n.attrs, checked: o.checked !== false }); return true; }).run();
  } else throw new Error("unknown op " + o.op);
  await page.writeSnapshot(o.note || "updated by script");
  await page.flush();
  return page.markdownAll()[o.section];
};
window.craftgrnOpen = (mid) => openModule(mid);
window.craftgrnSaved = () => !!page && !page.pending && !page.outbox.length;

// ---------- shell ----------
let lastActivity = Date.now();
["keydown", "mousedown", "touchstart", "mousemove", "scroll", "wheel"].forEach((t) => addEventListener(t, () => { lastActivity = Date.now(); }, { passive: true }));
let statusEl = null;
function status(t, warn) {
  statusEl ||= $("#status"); $("span", statusEl).textContent = t;
  statusEl.classList.toggle("warn", !!warn); statusEl.classList.toggle("saving", t.startsWith("Saving"));
}
function setMe() {
  $("#mename").textContent = me.name || "Set your name";
  const av = $("#meav"); av.textContent = (me.name || "?").trim().slice(0, 1).toUpperCase(); av.style.background = me.color;
}
// outline: sections and their headings, links scroll the document
let outlineT = null;
function drawOutline() {
  clearTimeout(outlineT);
  outlineT = setTimeout(() => {
    if (!page) return;
    const parts = ['<div class="oh">On this page</div>'];
    for (const s of sectionsOf(page.mid)) {
      parts.push(`<a class="s" href="#${page.mid}__${s.id}">${esc(s.name)}</a>`);
      const ed = page.editors[s.id]; if (!ed) continue;
      ed.state.doc.forEach((n, pos) => {
        if (n.type.name !== "heading" || n.attrs.level > 2 || !n.textContent.trim()) return;
        parts.push(`<a class="h l${n.attrs.level + 1}" href="#" data-sec="${s.id}" data-pos="${pos}">${esc(n.textContent.trim().slice(0, 60))}</a>`);
      });
    }
    $("#outline").innerHTML = parts.join("");
  }, 300);
}
async function ensureName() { if (!me.name) await askName(); }

async function openModule(mid) {
  if (page) await page.close();
  document.querySelectorAll("#modnav button").forEach((b) => b.classList.toggle("on", b.dataset.m === mid));
  page = new ModulePage(mid);
  await page.open();
  drawPeople();
}

function start() {
  $("#modnav").innerHTML = MODULES.map((m) => `<button data-m="${m.id}">${esc(m.name)}<span>${esc(m.sub)}</span></button>`).join("");
  $("#modnav").addEventListener("click", (ev) => {
    const b = ev.target.closest("button"); if (!b) return;
    history.replaceState(null, "", "#" + b.dataset.m); openModule(b.dataset.m);
  });
  $("#main").addEventListener("click", (ev) => { const h = ev.target.closest("[data-hist]"); if (h) showHistory(h.dataset.hist); });
  setMe();
  $("#outline").addEventListener("click", (ev) => {
    const a = ev.target.closest("a[data-pos]"); if (!a || !page) return;
    ev.preventDefault();
    const ed = page.editors[a.dataset.sec]; const dom = ed.view.nodeDOM(+a.dataset.pos);
    if (dom && dom.scrollIntoView) { const y = dom.getBoundingClientRect().top + scrollY - $(".top").offsetHeight - 16; scrollTo({ top: y, behavior: "smooth" }); }
  });
  $("#mebtn").addEventListener("click", () => askName(true));
  document.addEventListener("click", onLinkClick, true);
  document.addEventListener("keydown", (ev) => { if (ev.key === "Escape") hideLinkBubble(); });
  addEventListener("resize", hideLinkBubble);
  $("#histclose").addEventListener("click", () => $("#histdlg").close());
  buildToolbar();
  addEventListener("online", () => page && page.status());
  addEventListener("offline", () => page && page.status());
  addEventListener("beforeunload", (ev) => { if (page && (page.pending || page.outbox.length)) { page.flush(); ev.preventDefault(); } });
  addEventListener("pagehide", () => { if (page) { page.flush(); deleteDoc(doc(page.base, "presence", String(page.ydoc.clientID))).catch(() => {}); } });
  document.addEventListener("visibilitychange", () => { if (document.hidden && page) page.writeSnapshot(); });
  setInterval(() => page && page.lastSaved && page.showSaved(page.lastSaved.d, page.lastSaved.by), 30000);
  const mid = (location.hash.match(/^#(m[123]|ms)/) || [])[1] || "m1";
  openModule(mid).then(() => { const id = location.hash.slice(1); if (id.includes("__")) document.getElementById(id)?.scrollIntoView(); });
}
start();
