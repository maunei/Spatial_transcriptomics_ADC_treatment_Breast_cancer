# Codex | 2026-12-20 08:50 Montréal | Source this file with base or spatial as the argument
workflow_environment_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export SOFTWARE_DIR="${SOFTWARE_DIR:-$workflow_environment_root/.software}"
export PYTHON="$SOFTWARE_DIR/${1:-base}/bin/python"
export RSCRIPT="$SOFTWARE_DIR/r/bin/Rscript"
export R_LIBS_USER="$SOFTWARE_DIR/r/library319"
export LD_LIBRARY_PATH="$SOFTWARE_DIR/${1:-base}/lib:${LD_LIBRARY_PATH:-}"
unset workflow_environment_root
