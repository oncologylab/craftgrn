#!/usr/bin/env bash
# Copy the language-neutral data (shared/) into the R package before R CMD build (Python copies it in hatch_build.py),
# and the AlphaGenome 2 scorer, one Python file that R runs through reticulate.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
rm -rf "$root/R/inst/shared"
mkdir -p "$root/R/inst/shared"
cp -R "$root/shared/." "$root/R/inst/shared/"
mkdir -p "$root/R/inst/python"
cp "$root/python/src/craftgrn/tfbs/alphagenome.py" "$root/R/inst/python/craftgrn_alphagenome.py"
