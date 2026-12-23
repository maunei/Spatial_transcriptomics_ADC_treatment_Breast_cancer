#!/usr/bin/env bash
# Driver script for spatial_extension/ (Levels 1-3 + optional Level 4 Space Ranger verification).
#
# Required environment variables by mode:
#   level1          : SUPP_DIR, OUT_DIR (optional: SLIDES_TSV, METRICS_DIR)
#   level2 <SLIDE>  : ARCHIVE (or SLIDE_DIR), WU_H5AD, TABLES_DIR, OUT_DIR (optional: SEED=800)
#   level3          : SLIDES_DIR, TABLES_DIR, PROGENY_CSV, OUT_DIR
#   figures         : TABLES_DIR, FIG_DIR
#   optional_verify : MULTI_MANIFEST (or SLIDE + AUTHORS_RAW/FILT/POS/METRICS + OURS_OUTS), OUT_DIR
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/scripts"
PYTHON_BIN="${PYTHON_BIN:-python3}"
SEED="${SEED:-800}"

usage() {
  cat <<'EOF'
Usage:
  ./run_all.sh level1
  ./run_all.sh level2 <SLIDE_CODE>
  ./run_all.sh level3
  ./run_all.sh figures
  ./run_all.sh optional_verify
EOF
  exit 1
}

[[ $# -ge 1 ]] || usage
MODE="$1"
shift

case "$MODE" in
  level1)
    : "${SUPP_DIR:?Set SUPP_DIR to directory containing mmc2.xlsx, mmc3.xlsx, mmc4.xlsx}"
    : "${OUT_DIR:?Set OUT_DIR to destination directory for Level 1 tables}"
    EXTRA=()
    [[ -n "${SLIDES_TSV:-}" ]] && EXTRA+=(--slides-tsv "$SLIDES_TSV")
    [[ -n "${METRICS_DIR:-}" ]] && EXTRA+=(--metrics-dir "$METRICS_DIR")
    "$PYTHON_BIN" "$SCRIPT_DIR/01_rebuild_specimen_table.py" \
      --supp-dir "$SUPP_DIR" --out-dir "$OUT_DIR" "${EXTRA[@]}"
    ;;
  level2)
    [[ $# -ge 1 ]] || usage
    SLIDE="$1"
    : "${WU_H5AD:?Set WU_H5AD to Wu et al. GSE176078 reference .h5ad}"
    : "${TABLES_DIR:?Set TABLES_DIR to Level 1 tables directory}"
    : "${OUT_DIR:?Set OUT_DIR to per-slide output directory}"
    SRC_ARGS=()
    if [[ -n "${ARCHIVE:-}" ]]; then
      SRC_ARGS=(--archive "$ARCHIVE")
    elif [[ -n "${SLIDE_DIR:-}" ]]; then
      SRC_ARGS=(--slide-dir "$SLIDE_DIR")
    else
      echo "ERROR: Set ARCHIVE or SLIDE_DIR" >&2
      exit 1
    fi
    "$PYTHON_BIN" "$SCRIPT_DIR/02_analyse_slide.py" \
      --slide "$SLIDE" "${SRC_ARGS[@]}" --wu-h5ad "$WU_H5AD" \
      --tables-dir "$TABLES_DIR" --out-dir "$OUT_DIR" --seed "$SEED"
    ;;
  level3)
    : "${SLIDES_DIR:?Set SLIDES_DIR to directory containing per-slide Level 2 outputs}"
    : "${TABLES_DIR:?Set TABLES_DIR to Level 1 tables directory}"
    : "${PROGENY_CSV:?Set PROGENY_CSV to frozen PROGENy top-500 weights CSV}"
    : "${OUT_DIR:?Set OUT_DIR to destination directory for cohort tables}"
    "$PYTHON_BIN" "$SCRIPT_DIR/03_cohort_summary_and_controls.py" \
      --slides-dir "$SLIDES_DIR" --tables-dir "$TABLES_DIR" \
      --progeny-csv "$PROGENY_CSV" --out-dir "$OUT_DIR"
    ;;
  figures)
    : "${TABLES_DIR:?Set TABLES_DIR to spatial_extension/tables}"
    : "${FIG_DIR:?Set FIG_DIR to destination directory for PNG figures}"
    "$PYTHON_BIN" "$SCRIPT_DIR/redraw_public_figures.py" \
      --tables-dir "$TABLES_DIR" --out-dir "$FIG_DIR"
    ;;
  optional_verify)
    : "${OUT_DIR:?Set OUT_DIR to destination directory for Space Ranger verification outputs}"
    if [[ -n "${MULTI_MANIFEST:-}" ]]; then
      "$PYTHON_BIN" "$SCRIPT_DIR/04_verify_space_ranger_rerun.py" \
        --multi-manifest "$MULTI_MANIFEST" --out-dir "$OUT_DIR"
    else
      : "${SLIDE:?Set SLIDE}"
      : "${AUTHORS_RAW:?Set AUTHORS_RAW}"
      : "${AUTHORS_FILT:?Set AUTHORS_FILT}"
      : "${AUTHORS_POS:?Set AUTHORS_POS}"
      : "${AUTHORS_METRICS:?Set AUTHORS_METRICS}"
      : "${OURS_OUTS:?Set OURS_OUTS}"
      "$PYTHON_BIN" "$SCRIPT_DIR/04_verify_space_ranger_rerun.py" \
        --slide "$SLIDE" --authors-raw "$AUTHORS_RAW" --authors-filt "$AUTHORS_FILT" \
        --authors-pos "$AUTHORS_POS" --authors-metrics "$AUTHORS_METRICS" \
        --ours-outs "$OURS_OUTS" --out-dir "$OUT_DIR"
    fi
    ;;
  *)
    usage
    ;;
esac
