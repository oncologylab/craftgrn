#!/bin/bash
# Build the page and deploy it with the hosted reports (about 10 s).
# CRAFTGRN_SITE_DIR = folder that holds the live site (public/index.html, public/app.js, public/r/<page>/<files>).
# Credentials: GOOGLE_APPLICATION_CREDENTIALS (service-account key) or `firebase login`.
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd); SITE=${CRAFTGRN_SITE_DIR:?set CRAFTGRN_SITE_DIR}
FB=${FIREBASE_BIN:-firebase}
cd "$HERE"; npm run build --silent
mkdir -p "$SITE/public/r"; cp public/app.js public/index.html "$SITE/public/"; ls public/*.LEGAL.txt >/dev/null 2>&1 && cp public/*.LEGAL.txt "$SITE/public/" || true
cp firebase.json "$SITE/firebase.json"
cd "$SITE" && $FB deploy --only hosting --project craftgrn-setup --non-interactive 2>&1 | grep -E "Deploy complete|Error|error" 
