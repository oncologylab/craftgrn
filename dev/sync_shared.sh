#!/usr/bin/env bash
# Copy the language-neutral data (shared/) into the R package before R CMD build (Python copies it in hatch_build.py).
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
rm -rf "$root/R/inst/shared"
mkdir -p "$root/R/inst/shared"
cp -R "$root/shared/." "$root/R/inst/shared/"
