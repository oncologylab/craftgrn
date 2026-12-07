// Bundles src/app.js (editor + page layout + Firebase web config) and writes public/ for Firebase Hosting.
// public/app.js is the whole page; index.html files only load it (Firebase Hosting and the GitHub site alike).
import { build } from "esbuild";
import fs from "node:fs";
const cfg = fs.readFileSync(process.argv[2], "utf8").trim();
JSON.parse(cfg);
fs.mkdirSync("public", { recursive: true });
await build({ entryPoints: ["src/app.js"], bundle: true, minify: true, format: "iife", target: "es2020", outfile: "public/app.js",
  legalComments: "linked", define: { __FIREBASE_CONFIG__: cfg } });
const v = Date.now().toString(36);
fs.writeFileSync("public/index.html", fs.readFileSync("src/index.html", "utf8").replace("__APP_SRC__", "app.js?v=" + v));
console.log("built", v, (fs.statSync("public/app.js").size / 1024).toFixed(0), "KB");
