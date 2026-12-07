#!/bin/bash
# Publish several reports at once: one deploy, one page-edit session per page.
#   tools/publish_reports.sh list.tsv      (tab-separated: page <TAB> file <TAB> heading in Results <TAB> one-line description)
# Same result as tools/publish_report.sh for each line.
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd); SITE=${CRAFTGRN_SITE_DIR:?set CRAFTGRN_SITE_DIR}; LIST=$1
NAME=${CRAFTGRN_EDITOR_NAME:-CraftGRN update}; TMP=$(mktemp -d "${TMPDIR:-/tmp}/publish.XXXXXX")
while IFS=$'\t' read -r PG F HEAD DESC; do
  [ -z "${PG:-}" ] && continue; [[ $PG == \#* ]] && continue
  [[ $PG =~ ^(m[123]|ms)$ ]] || { echo "bad page $PG"; exit 2; }
  BN=$(basename "$F"); [[ $BN =~ ^[A-Za-z0-9._-]+$ ]] || { echo "bad file name $BN"; exit 2; }
  mkdir -p "$SITE/public/r/$PG"; cp "$F" "$SITE/public/r/$PG/$BN"; chmod 644 "$SITE/public/r/$PG/$BN"
  printf '%s\t%s\t%s\t%s\t%s\n' "$PG" "$BN" "$HEAD" "$DESC" "$(du -h "$F" | cut -f1)" >> "$TMP/rows.tsv"
done < "$LIST"
"$HERE/tools/deploy.sh"
python3 - "$TMP" <<'PY'
import json, sys, collections, datetime
d = sys.argv[1]; by = collections.OrderedDict(); today = datetime.date.today().isoformat()
for line in open(f"{d}/rows.tsv"):
    pg, bn, head, desc, sz = line.rstrip("\n").split("\t")
    by.setdefault(pg, []).append(dict(op="upsert_line", section="results", heading=head, key=f"/r/{pg}/{bn}",
        md=f"[{bn}](https://craftgrn-setup.web.app/r/{pg}/{bn}) - {desc} ({sz}, updated {today})", note=f"report {bn}"))
for pg, ops in by.items(): json.dump(ops, open(f"{d}/ops_{pg}.json", "w"))
PY
for f in "$TMP"/ops_*.json; do PG=$(basename "$f" .json); PG=${PG#ops_}; node "$HERE/tools/page_edit.mjs" --page "$PG" --ops-file "$f" --name "$NAME"; done
rm -rf "$TMP"
