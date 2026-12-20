#!/usr/bin/env bash
# Codex | 2026-12-20 08:50 Montréal | Isolated Linux x86-64 environments
# Codex | 2026-12-20 09:10 Montréal | Include only required R sources
# Codex | 2026-12-20 13:42 Montréal | Record successful installation only after checks
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PREFIX="${SOFTWARE_DIR:-$HERE/../.software}"
mkdir -p "$PREFIX"
PREFIX=$(cd "$PREFIX" && pwd)
case "${1:-base}" in
  base|spatial)
    layer="${1:-base}"
    test ! -e "$PREFIX/$layer" || { echo "Select a fresh SOFTWARE_DIR or use the installed environment." >&2; exit 2; }
    uv venv --managed-python --python 3.10.18 "$PREFIX/$layer"
    uv pip install --python "$PREFIX/$layer/bin/python" -r "$HERE/$layer.txt"
    uv pip check --python "$PREFIX/$layer/bin/python"
    ;;
  r)
    unset LD_LIBRARY_PATH R_LIBS R_HOME
    test ! -e "$PREFIX/r" || { echo "Select a fresh SOFTWARE_DIR for R." >&2; exit 2; }
    micromamba create -y -p "$PREFIX/r" -f "$HERE/r-linux.txt"
    export PATH="$PREFIX/r/bin:$PATH" R_LIBS_USER="$PREFIX/r/library319" MAKEFLAGS=-j2
    mkdir -p "$R_LIBS_USER" "$PREFIX/sources"
    cd "$PREFIX/sources"
    base=https://bioconductor.org/packages/3.19/bioc/src/contrib
    for name in decoupleR_2.10.0.tar.gz OmnipathR_3.12.4.tar.gz; do
      curl --fail --location --retry 3 "$base/$name" -o "${name##*/}"
    done
    sha256sum -c "$HERE/bioc.sha256"
    R CMD INSTALL --library="$R_LIBS_USER" decoupleR_2.10.0.tar.gz OmnipathR_3.12.4.tar.gz
    Rscript --vanilla -e 'stopifnot(packageVersion("RobustRankAggreg")=="1.2.1",packageVersion("decoupleR")=="2.10.0",requireNamespace("OmnipathR",quietly=TRUE))'
    ;;
  *) echo "Select base, spatial or r" >&2;exit 2 ;;
esac
printf "%s\n" "complete" > "$PREFIX/${1:-base}/.complete"
