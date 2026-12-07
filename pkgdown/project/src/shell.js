// Page layout and styles. Kept in the script so every address that loads app.js shows the current design.
export const CSS = String.raw`
:root { --ink:#1d2433; --ink2:#4a5468; --muted:#7a8395; --line:#e4e7ec; --line2:#d3d8e0; --bg:#f5f6f8; --card:#fff;
  --accent:#2f5bea; --accent-soft:#eef2fe; --ok:#1e9e6a; --warn:#c77700; --bad:#d64545; --radius:10px;
  --font: Inter, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; }
* { box-sizing:border-box; }
html, body { margin:0; }
body { font-family:var(--font); color:var(--ink); background:var(--bg); font-size:15px; line-height:1.6; -webkit-font-smoothing:antialiased; }
button, select, input { font-family:inherit; }
.top { position:sticky; top:0; z-index:20; background:#fff; border-bottom:1px solid var(--line); }
.bar1 { display:flex; align-items:center; gap:16px; padding:10px 24px 0; }
.brand { display:flex; align-items:center; gap:10px; text-decoration:none; color:inherit; }
.logo { width:30px; height:30px; border-radius:8px; background:linear-gradient(135deg,#2f5bea,#7b4dff); color:#fff; font-weight:700; display:flex; align-items:center; justify-content:center; font-size:15px; letter-spacing:-.5px; }
.brand b { font-size:16.5px; letter-spacing:-.2px; }
.brand .sub { color:var(--muted); font-size:13px; margin-left:2px; }
.grow { flex:1 1 auto; }
.pill { display:inline-flex; align-items:center; gap:7px; font-size:12.5px; color:var(--ink2); padding:4px 10px; border-radius:999px; background:#f3f4f6; white-space:nowrap; }
.pill i { width:7px; height:7px; border-radius:50%; background:var(--ok); }
.pill.saving i { background:var(--warn); animation:pulse 1s infinite; } .pill.warn i { background:var(--bad); } .pill.warn { color:var(--bad); }
@keyframes pulse { 50% { opacity:.3; } }
#lastedit { font-size:12.5px; color:var(--muted); white-space:nowrap; }
#people { display:flex; }
.avatar { width:30px; height:30px; border-radius:50%; color:#fff; font-weight:600; font-size:12.5px; display:inline-flex; align-items:center; justify-content:center; border:2px solid #fff; margin-left:-6px; box-shadow:0 0 0 1px var(--line); }
#mebtn { border:1px solid var(--line2); background:#fff; border-radius:999px; padding:4px 12px 4px 6px; cursor:pointer; display:flex; align-items:center; gap:7px; font-size:13px; color:var(--ink); }
#mebtn:hover { border-color:var(--accent); }
#mebtn .avatar { width:22px; height:22px; font-size:11px; margin:0; border:0; box-shadow:none; }
#modnav { display:flex; gap:6px; padding:8px 24px 0; }
#modnav button { border:0; background:none; padding:8px 14px 10px; font-size:14px; font-weight:600; color:var(--muted); cursor:pointer; border-bottom:2px solid transparent; text-align:left; line-height:1.25; }
#modnav button span { display:block; font-weight:400; font-size:11.5px; color:var(--muted); }
#modnav button:hover { color:var(--ink); }
#modnav button.on { color:var(--ink); border-bottom-color:var(--accent); }
.tbwrap { display:flex; justify-content:center; padding:8px 24px; border-top:1px solid var(--line); background:#fafbfc; }
#toolbar { position:relative; display:flex; align-items:center; gap:2px; padding:3px 6px; background:#fff; border:1px solid var(--line); border-radius:999px; box-shadow:0 1px 2px rgba(16,24,40,.05); flex-wrap:wrap; justify-content:center; }
#toolbar button { border:0; background:none; border-radius:8px; height:32px; min-width:32px; padding:0 7px; cursor:pointer; color:var(--ink2); display:inline-flex; align-items:center; justify-content:center; gap:5px; font-size:13.5px; }
#toolbar button svg { width:18px; height:18px; }
#toolbar button:hover { background:#f0f2f5; color:var(--ink); }
#toolbar button.on { background:var(--accent-soft); color:var(--accent); }
#toolbar button:disabled { opacity:.35; cursor:default; }
#toolbar select { border:0; background:transparent; height:32px; padding:0 6px; border-radius:8px; cursor:pointer; font-size:13.5px; color:var(--ink); }
#toolbar select:hover { background:#f0f2f5; }
#toolbar .sep { width:1px; height:20px; background:var(--line); margin:0 5px; }
.menu { position:absolute; top:42px; z-index:30; background:#fff; border:1px solid var(--line); border-radius:10px; box-shadow:0 12px 32px rgba(16,24,40,.14); padding:6px; display:flex; flex-direction:column; min-width:190px; }
.menu[hidden] { display:none; }
.menu button { justify-content:flex-start !important; height:auto !important; padding:7px 12px !important; border-radius:6px !important; }
.layout { display:flex; gap:28px; max-width:1240px; margin:0 auto; padding:26px 24px 90px; }
#outline { position:sticky; top:178px; align-self:flex-start; width:230px; flex:0 0 230px; max-height:calc(100vh - 200px); overflow:auto; font-size:13px; padding-right:4px; }
#outline .oh { font-size:11px; font-weight:600; letter-spacing:.06em; text-transform:uppercase; color:var(--muted); margin:0 0 8px 10px; }
#outline a { display:block; color:var(--ink2); text-decoration:none; padding:4px 10px; border-radius:6px; line-height:1.35; }
#outline a:hover { background:#eceef2; color:var(--ink); }
#outline a.s { font-weight:600; color:var(--ink); margin-top:6px; }
#outline a.h { padding-left:22px; font-size:12.5px; }
#outline a.h.l3 { padding-left:34px; }
main { flex:1 1 auto; min-width:0; max-width:900px; }
section.sec { background:var(--card); border:1px solid var(--line); border-radius:var(--radius); margin:0 0 24px; padding:10px 48px 30px; scroll-margin-top:180px; box-shadow:0 1px 2px rgba(16,24,40,.04); }
.sechead { display:flex; align-items:center; gap:10px; padding:16px 0 10px; margin-bottom:6px; border-bottom:1px solid var(--line); }
.sechead h2 { font-size:24px; font-weight:700; letter-spacing:-.4px; margin:0; flex:1 1 auto; }
button.lnk { display:inline-flex; align-items:center; gap:6px; font-size:12.5px; color:var(--ink2); background:none; border:1px solid transparent; border-radius:8px; cursor:pointer; padding:5px 9px; }
button.lnk svg { width:15px; height:15px; }
button.lnk:hover { background:#f3f4f6; border-color:var(--line); color:var(--ink); }
.ed .ProseMirror { outline:none; min-height:60px; padding:6px 0; }
.ProseMirror h1 { font-size:20px; font-weight:700; letter-spacing:-.25px; margin:26px 0 8px; }
.ProseMirror h2 { font-size:17px; font-weight:700; margin:24px 0 6px; letter-spacing:-.15px; }
.ProseMirror h3 { font-size:15.5px; font-weight:600; margin:18px 0 4px; }
.ProseMirror p { margin:7px 0; }
.ProseMirror ul, .ProseMirror ol { padding-left:22px; }
.ProseMirror li > p { margin:3px 0; }
.ProseMirror a { color:var(--accent); text-decoration:none; border-bottom:1px solid rgba(47,91,234,.3); cursor:pointer; }
#linkbubble { position:absolute; z-index:40; display:flex; align-items:center; gap:4px; background:#fff; border:1px solid var(--line2); border-radius:10px; box-shadow:0 6px 24px rgba(20,30,60,.14); padding:5px 6px; font-size:13px; max-width:calc(100vw - 16px); }
#linkbubble .lbopen { display:inline-flex; align-items:center; gap:5px; background:var(--accent); color:#fff; text-decoration:none; border-radius:7px; padding:4px 11px; font-weight:600; }
#linkbubble .lbopen svg { width:14px; height:14px; }
#linkbubble .lburl { color:var(--muted); padding:0 8px; white-space:nowrap; overflow:hidden; text-overflow:ellipsis; max-width:340px; }
#linkbubble button { border:0; background:none; color:var(--ink2); border-radius:7px; padding:4px 9px; cursor:pointer; font-size:13px; }
#linkbubble button:hover { background:var(--bg); }
.ProseMirror code { font-family:var(--font); background:#f3f4f6; padding:1px 5px; border-radius:4px; font-size:.92em; }
.ProseMirror mark { background:#fff1a8; border-radius:2px; padding:0 1px; }
.ProseMirror hr { border:0; border-top:1px solid var(--line); margin:20px 0; }
.ProseMirror blockquote { margin:10px 0; padding:2px 14px; border-left:3px solid var(--line2); color:var(--ink2); }
.ProseMirror table { border-collapse:separate; border-spacing:0; width:100%; margin:14px 0; font-size:13.5px; line-height:1.45; border:1px solid var(--line); border-radius:8px; overflow:hidden; }
.ProseMirror th, .ProseMirror td { border-bottom:1px solid var(--line); border-right:1px solid var(--line); padding:7px 10px; vertical-align:top; text-align:left; position:relative; }
.ProseMirror tr > *:last-child { border-right:0; } .ProseMirror tr:last-child > * { border-bottom:0; }
.ProseMirror th { background:#f7f8fa; font-weight:600; color:var(--ink); }
.ProseMirror td p, .ProseMirror th p { margin:0; }
.ProseMirror .selectedCell:after { content:""; position:absolute; inset:0; background:rgba(47,91,234,.10); pointer-events:none; }
ul[data-type="taskList"] { list-style:none; padding-left:2px; }
ul[data-type="taskList"] li { display:flex; gap:10px; align-items:flex-start; margin:6px 0; }
ul[data-type="taskList"] li > label { margin-top:4px; user-select:none; flex:0 0 auto; }
ul[data-type="taskList"] li > label input { width:16px; height:16px; cursor:pointer; accent-color:var(--accent); margin:0; }
ul[data-type="taskList"] li > div { flex:1 1 auto; min-width:0; }
ul[data-type="taskList"] li > div > p { margin:2px 0; }
ul[data-type="taskList"] li[data-checked="true"] > div { color:var(--ink2); }
.ProseMirror p.is-editor-empty:first-child::before { content:attr(data-placeholder); color:#a6adbb; float:left; height:0; pointer-events:none; }
.rcursor { position:relative; margin-left:-1px; margin-right:-1px; border-left:2px solid; word-break:normal; pointer-events:none; }
.rlabel { position:absolute; top:-1.45em; left:-2px; font-size:11px; font-weight:600; line-height:1.3; color:#fff; padding:1px 6px; border-radius:4px 4px 4px 0; white-space:nowrap; user-select:none; }
.foot { text-align:center; font-size:12.5px; color:var(--muted); margin:-60px 0 40px; }
dialog { border:0; border-radius:14px; box-shadow:0 24px 64px rgba(16,24,40,.25); padding:26px 28px; color:var(--ink); }
dialog::backdrop { background:rgba(16,24,40,.35); backdrop-filter:blur(2px); }
#namedlg h3 { margin:0 0 4px; font-size:18px; }
#namedlg p { margin:0 0 16px; color:var(--ink2); font-size:13.5px; }
#namedlg input { font-size:15px; padding:9px 12px; border:1px solid var(--line2); border-radius:8px; width:300px; outline:none; }
#namedlg input:focus { border-color:var(--accent); box-shadow:0 0 0 3px var(--accent-soft); }
.btn { font-size:13.5px; border:1px solid var(--line2); background:#fff; border-radius:8px; padding:7px 16px; cursor:pointer; color:var(--ink); }
.btn:hover { border-color:var(--ink2); }
.btn.primary { background:var(--accent); color:#fff; border-color:var(--accent); }
.btn.primary:hover { background:#244ad0; }
#histdlg { width:min(1120px, 94vw); height:min(780px, 88vh); padding:0; overflow:hidden; }
#histdlg .hhead { display:flex; align-items:center; padding:14px 20px; border-bottom:1px solid var(--line); }
#histdlg .hhead h3 { margin:0; flex:1 1 auto; font-size:17px; }
#histbody { height:calc(100% - 62px); }
.histgrid { display:flex; height:100%; }
.histlist { flex:0 0 280px; border-right:1px solid var(--line); overflow:auto; background:#fafbfc; }
.hv { display:block; width:100%; text-align:left; border:0; border-bottom:1px solid var(--line); padding:10px 16px; background:none; cursor:pointer; font-size:13px; color:var(--ink); }
.hv span { color:var(--muted); font-size:12px; }
.hv.same { opacity:.55; }
.hv:hover { background:#f0f2f5; }
.hv.on { background:var(--accent-soft); box-shadow:inset 3px 0 0 var(--accent); }
.histprev { flex:1 1 auto; overflow:auto; padding:0 28px 24px; }
.prevbar { position:sticky; top:0; background:#fff; display:flex; align-items:center; gap:12px; padding:14px 0; border-bottom:1px solid var(--line); font-size:13px; color:var(--muted); }
.prevbar span { flex:1 1 auto; }
.prevdoc table { border-collapse:collapse; font-size:13px; margin:10px 0; } .prevdoc th, .prevdoc td { border:1px solid var(--line); padding:4px 8px; text-align:left; }
.prevdoc h1 { font-size:20px; } .prevdoc h2 { font-size:17px; } .prevdoc h3 { font-size:15.5px; }
.prevdoc li:has(> input[type=checkbox]) { list-style:none; margin-left:-1.2em; }
.muted { color:var(--muted); }
@media (max-width: 1180px) { #outline { display:none; } }
@media (max-width: 760px) {
  .bar1 { padding:10px 14px 0; gap:10px; } .brand .sub, #lastedit, #mename { display:none; } #mebtn { padding:4px; }
  #people .avatar:nth-child(n+4) { display:none; }
  #modnav { padding:6px 10px 0; overflow-x:auto; } #modnav button { white-space:nowrap; padding:6px 10px 8px; font-size:13.5px; } #modnav button span { display:none; }
  .tbwrap { padding:6px 8px; justify-content:flex-start; overflow-x:auto; }
  #toolbar { flex-wrap:nowrap; border-radius:10px; }
  section.sec { padding:6px 18px 20px; scroll-margin-top:150px; } .sechead h2 { font-size:21px; } .layout { padding:14px 10px 80px; } .foot { margin:-50px 12px 30px; }
}
`;

const I = (d) => `<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">${d}</svg>`;
export const ICONS = {
  undo: I('<path d="M9 14 4 9l5-5"/><path d="M4 9h11a5 5 0 0 1 0 10h-3"/>'),
  redo: I('<path d="m15 14 5-5-5-5"/><path d="M20 9H9a5 5 0 0 0 0 10h3"/>'),
  bold: I('<path d="M7 5h6a3.5 3.5 0 0 1 0 7H7z"/><path d="M7 12h7a3.5 3.5 0 0 1 0 7H7z"/>'),
  italic: I('<path d="M14 5h-4M14 19h-4M15 5l-6 14"/>'),
  underline: I('<path d="M7 4v7a5 5 0 0 0 10 0V4"/><path d="M5 20h14"/>'),
  strike: I('<path d="M16 6.5C15 5 13.6 4.5 12 4.5c-2.5 0-4.2 1.3-4.2 3.2 0 4.3 8.6 2.5 8.6 7.3 0 2-1.9 3.5-4.6 3.5-1.9 0-3.6-.8-4.5-2.3"/><path d="M4 12h16"/>'),
  highlight: I('<path d="m9 11-5 5v3h3l5-5"/><path d="m14 6 4 4"/><path d="M9 11 15 5l4 4-6 6z"/>'),
  link: I('<path d="M10 13a5 5 0 0 0 7.5.5l3-3a5 5 0 0 0-7-7l-1.7 1.7"/><path d="M14 11a5 5 0 0 0-7.5-.5l-3 3a5 5 0 0 0 7 7l1.7-1.7"/>'),
  bullet: I('<circle cx="5" cy="7" r="1"/><circle cx="5" cy="12" r="1"/><circle cx="5" cy="17" r="1"/><path d="M10 7h10M10 12h10M10 17h10"/>'),
  ordered: I('<path d="M10 7h10M10 12h10M10 17h10"/><path d="M4 6h1v4M4 10h2"/><path d="M4 15.5c0-.8.7-1.5 1.5-1.5S7 14.7 7 15.5c0 1-3 1.5-3 3h3"/>'),
  task: I('<rect x="3" y="5" width="6" height="6" rx="1.5"/><path d="m4.5 8 1 1 2-2"/><rect x="3" y="14" width="6" height="6" rx="1.5"/><path d="M13 8h8M13 17h8"/>'),
  outdent: I('<path d="M21 6H11M21 12h-8M21 18H11"/><path d="m7 9-3 3 3 3"/>'),
  indent: I('<path d="M21 6H11M21 12h-8M21 18H11"/><path d="m4 9 3 3-3 3"/>'),
  table: I('<rect x="3" y="4" width="18" height="16" rx="2"/><path d="M3 10h18M3 15h18M10 4v16"/>'),
  clear: I('<path d="M5 6h12M11 6l-3 13"/><path d="m15 14 5 5M20 14l-5 5"/>'),
  history: I('<path d="M3 12a9 9 0 1 0 3-6.7L3 8"/><path d="M3 3v5h5"/><path d="M12 7v5l3 2"/>'),
  chevron: I('<path d="m6 9 6 6 6-6"/>'),
};

export const SHELL = `
<div class="top">
  <div class="bar1">
    <a class="brand" href="#" title="CraftGRN project notes"><span class="logo">C</span><b>CraftGRN</b><span class="sub">project notes</span></a>
    <span class="grow"></span>
    <span id="lastedit"></span>
    <span id="status" class="pill"><i></i><span>Connecting...</span></span>
    <span id="people"></span>
    <button id="mebtn" title="Your name is shown to others next to your cursor"><span class="avatar" id="meav">?</span><span id="mename"></span></button>
  </div>
  <nav id="modnav"></nav>
  <div class="tbwrap"><div id="toolbar"></div></div>
</div>
<div class="layout">
  <nav id="outline"></nav>
  <main id="main"></main>
</div>
<p class="foot">Anyone with this link can edit. Changes save automatically and appear for everyone at once.</p>
<dialog id="namedlg">
  <form method="dialog">
    <h3>Welcome - what is your name?</h3>
    <p>It is shown to others next to your cursor and in Version history.</p>
    <input id="nameinput" maxlength="40" autocomplete="name" placeholder="Your name">
    <div style="text-align:right;margin-top:18px"><button class="btn primary">Continue</button></div>
  </form>
</dialog>
<dialog id="histdlg">
  <div class="hhead"><h3 id="histtitle">Version history</h3><button class="btn" id="histclose">Close</button></div>
  <div id="histbody"></div>
</dialog>`;
