#!/usr/bin/env bash
# Codex | 2026-12-20 08:50 Montréal | Isolated Linux x86-64 environments
# Codex | 2026-12-20 09:10 Montréal | Include only required R sources
# Codex | 2026-12-20 13:42 Montréal | Record successful installation only after checks
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PREFIX="${SOFTWARE_DIR:-$HERE/../.software}"
mkdir -p "$PREFIX"
PREFIX=$(cd "$PREFIX" && pwd)
# Codex | 2026-12-20 14:57 Montréal | Install a missing package manager inside the selected prefix.
export PATH="$PREFIX/bin:$PATH"
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$PREFIX/mamba-root}"
tool=uv
if [[ ${1:-base} == r ]]; then tool=micromamba; fi
if [[ ${1:-base} =~ ^(base|spatial|r)$ ]] && ! command -v "$tool" >/dev/null; then
    python3 -B - "$PREFIX/bin" "$tool" <<'PYTHON'
import hashlib,os,sys,subprocess,tempfile,tarfile,zipfile,shutil
from pathlib import Path
folder=Path(sys.argv[1])
name=sys.argv[2]
url,digest={
    "uv":("https://files.pythonhosted.org/packages/3a/a9/a83cee9b8cf63e57ce64ba27c77777cc66410e144fd178368f55af1fa18d/uv-0.8.22-py3-none-manylinux_2_17_x86_64.manylinux2014_x86_64.whl",
          "8efec4ef5acddc35f0867998c44e0b15fc4dace1e4c26d01443871a2fbb04bf6"),
    "micromamba":("https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.10.0-0.tar.bz2",
                  "9a97976244929bbae28fb1fae504e74a3e7e6d1932870e3a03321f01b7fbd07b")
}[name]
folder.mkdir(exist_ok=True,parents=True)
with tempfile.TemporaryDirectory(dir=folder) as tmp:
    archive=Path(tmp)/"source"
    binary=Path(tmp)/name
    subprocess.run(["curl","-fsSL","--retry","3",url,"-o",str(archive)],check=True)
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=digest:
        sys.exit("Unexpected package manager digest for "+name)
    if name=="uv":
        with zipfile.ZipFile(archive) as z:
            member,=[x for x in z.namelist() if x.endswith("/scripts/uv")]
            binary.write_bytes(z.read(member))
    else:
        with tarfile.open(archive) as t, binary.open("xb") as out:
            shutil.copyfileobj(t.extractfile("bin/micromamba"),out)
    binary.chmod(0o755)
    try:
        os.link(binary,folder/name)
    except FileExistsError:
        target=folder/name
        if target.is_symlink() or not os.access(target,os.X_OK) or target.read_bytes()!=binary.read_bytes():
            sys.exit("Conflicting tool in "+str(folder)+". Use a fresh software_dir.")
    except OSError as exc:
        sys.exit(f"Could not install {name} with a hard link ({exc}). Use a writable software_dir supporting hard links or provide {name} via bin_dir.")
print("Installed and verified",name)
PYTHON
fi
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
