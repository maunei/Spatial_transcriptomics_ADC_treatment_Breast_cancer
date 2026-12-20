#!/usr/bin/env bash
# Codex | 2026-12-20 08:45 Montréal | Portable entry point
# Codex | 2026-12-20 09:10 Montréal | External data step before plotting
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export INPUT_DIR="${INPUT_DIR:-$ROOT/input}" OUTPUT_DIR="${OUTPUT_DIR:-$ROOT/results}"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONHASHSEED=800 MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
unset PYTHONOPTIMIZE
py="${PYTHON:-python3}"
run_python() { "$py" -B -u "$ROOT/scripts/$1" "${@:2}"; }
run_r() { env -u LD_LIBRARY_PATH -u R_HOME "${RSCRIPT:-Rscript}" --vanilla "$ROOT/scripts/$1"; }
mkdir -p "$INPUT_DIR" "$OUTPUT_DIR"
case "${1:-}" in
  # Codex | 2026-12-20 14:45 Montréal | Optional standalone workbook staging
  fetch-workbooks|fetch-external|fetch-reference|fetch-slides|stage) run_python inputs.py "$@" ;;
  network) run_r network.R ;;
  clinical) run_python study.py clinical; run_python curves.py ;;
  genes) run_python study.py genes ;;
  pathways) run_python study.py pathways ;;
  ranks) run_python study.py lists; run_r rank.R ;;
  external) run_python external.py ;;
  tables) run_python study.py clinical genes lists; run_python curves.py; run_r rank.R; run_python study.py pathways; run_python external.py; run_python plots.py ;;
  spatial) run_python spatial.py ;;
  registration) run_python registration.py ;;
  pilot) run_python pilot.py ;;
  check) run_python compare.py ;;
  test) "$py" -B "$ROOT/tests/test_workflow.py" ;;
  *) echo 'Select test, clinical, genes, external, ranks, pathways, tables, stage, spatial, registration, pilot, check, network or fetch-{workbooks,external,reference,slides}' >&2;exit 2 ;;
esac
echo "Completed $1"
