#!/bin/bash
# Put a report (PDF / HTML / CSV ...) on the site and list it in the page's Results section.
#   tools/publish_report.sh <page m1|m2|m3|ms> <file> "<one-line description>" ["<heading in Results>"] [--name "<editor name>"]
# The file is served at https://craftgrn-setup.web.app/r/<page>/<file name>; publishing a file with the same name replaces
# it and updates its line. HTML reports must be self-contained (no local side files).
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd); SITE=${CRAFTGRN_SITE_DIR:?set CRAFTGRN_SITE_DIR}
PG=$1; F=$2; DESC=$3; HEAD=${4:-Reports}; NAME=${CRAFTGRN_EDITOR_NAME:-CraftGRN update}
[[ $PG =~ ^(m[123]|ms)$ ]] || { echo "page must be m1 m2 m3 ms"; exit 2; }
[ -f "$F" ] || { echo "no file $F"; exit 2; }
BN=$(basename "$F"); [[ $BN =~ ^[A-Za-z0-9._-]+$ ]] || { echo "file name must be letters, digits, . _ -"; exit 2; }
mkdir -p "$SITE/public/r/$PG"; cp "$F" "$SITE/public/r/$PG/$BN"; chmod 644 "$SITE/public/r/$PG/$BN"
"$HERE/tools/deploy.sh"
SZ=$(du -h "$F" | cut -f1); D=$(date +%Y-%m-%d)
node "$HERE/tools/page_edit.mjs" --page "$PG" --section results --op upsert_line --heading "$HEAD" --key "/r/$PG/$BN" \
  --md "[$BN](https://craftgrn-setup.web.app/r/$PG/$BN) - $DESC ($SZ, updated $D)" --name "$NAME" --note "report $BN"
