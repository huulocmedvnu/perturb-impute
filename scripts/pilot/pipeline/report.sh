#!/bin/bash
# Summary tables, figures and manuscript from the result tables of reproduce.sh. Runs on a laptop.
# Usage: bash report.sh RESULT_DIR COHORT_DIR OUT_DIR
#   RESULT_DIR  design/ excl/ feline/ luoma/ shallow/ design_cost/ share/ panels/ panels_cost/ panelsize/
#               panelsize.tsv panel_k.txt (the result tables of reproduce.sh, OUT=final by default)
#   COHORT_DIR  feline.meta.tsv and luoma.meta.tsv (z2/ of the work dir, or OUT/cohorts after step report)
#   OUT_DIR     receives summary/ (tables, numbers.json) and figures/
# Needs python3 with plotly and kaleido, rsvg-convert, and pandoc with XeLaTeX for the manuscript PDFs.
set -euo pipefail
[ $# -eq 3 ] || { sed -n 2,8p "$0"; exit 2; }
RES=$1; COH=$2; O=$3
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/../../.." && pwd)
PY=${PYTHON:-python3}
mkdir -p "$O"
$PY "$HERE"/summarize.py "$RES" "$O"/summary "$COH"
# every figure: schematics and result figures (*_figure.py), SUMMARY_DIR OUT_DIR
for f in "$HERE"/*_figure.py; do
  [ -f "$f" ] || continue
  $PY "$f" "$O"/summary "$O"/figures
done
if [ -f "$ROOT"/docs/manuscript/pilot/render.py ]; then $PY "$ROOT"/docs/manuscript/pilot/render.py "$O"/summary "$O"/figures; else echo "manuscript sources not present, tables and figures only"; fi
echo "report -> $O"
