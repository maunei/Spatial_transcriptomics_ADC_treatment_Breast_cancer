#!/usr/bin/env bash
# Codex | 2026-12-20 18:46 Montréal | Include the separate Figure 5B check and outputs
# Codex | 2026-12-20 14:46 Montréal | Include Table S2 and Figure 5A comparisons
# Codex | 2026-12-20 10:22 Montréal | Shared execution and logging for local and scheduled steps
# Codex | 2026-12-20 13:42 Montréal | Validate installs and individual reruns
set -eo pipefail
step="${1:?supply a numbered step}"
batch_file="${2:-}"
export TZ=America/Toronto
timestamp="$(date +%Y-%m-%d_%H-%M-%S)"
LOGDIR="$LOGS_DIR/${SLURM_JOB_ID:-local}_${step}_${timestamp}_$$"
mkdir -p "$LOGDIR"
exec > >(tee "$LOGDIR/run.log") 2>&1
echo "[$(date)] Starting $step"
echo "Node: ${SLURMD_NODENAME:-$(hostname)}"
echo "Job ID: ${SLURM_JOB_ID:-local}"
echo "LOGDIR: $LOGDIR"
echo "Run ID: $WORKFLOW_RUN_ID"
trap 'rc=$?; echo "[$(date)] Finished $step, exit $rc"; exit "$rc"' EXIT
if [[ -n "$batch_file" ]]; then cp "$batch_file" "$LOGDIR/$step.sbatch"; fi
cp run.sh setup_and_run_all.sh settings.yaml settings.local.yaml.example "$LOGDIR/"
cp -r jobs config scripts envs tests "$LOGDIR/"
if [[ -n "$WORKFLOW_MODULES" ]]; then
    if ! type module >/dev/null 2>&1 && [[ -r /etc/profile.d/modules.sh ]]; then
        source /etc/profile.d/modules.sh
    fi
    type module >/dev/null 2>&1 || { echo "Module system unavailable. Check the modules setting."; exit 2; }
    module --force purge
    read -r -a names <<< "$WORKFLOW_MODULES"
    module load "${names[@]}"
fi
set -u
if [[ -n "$BIN_DIR" ]]; then export PATH="$BIN_DIR:$PATH"; fi
unset PYTHONPATH PYTHONHOME VIRTUAL_ENV PYTHONOPTIMIZE R_LIBS R_HOME
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$INPUT_DIR" "$SOFTWARE_DIR" "$RESULTS_DIR"
cd "$LOGDIR"
case "$step" in
    00_base|02_network|07_archives) export OUTPUT_DIR="$LOGDIR/work" ;;
    *) export OUTPUT_DIR="$RESULTS_DIR/$step" ;;
esac
mkdir -p "$OUTPUT_DIR"
require_layer() {
    local layer="$1" number="$2" exe=python
    local prefix="$SOFTWARE_DIR/$layer"
    if [[ "$layer" == r ]]; then exe=Rscript; fi
    if [[ ! -x "$prefix/bin/$exe" ]]; then
        echo "Missing $layer environment. Run step $number first."
        exit 1
    fi
    if [[ ! -f "$prefix/.complete" ]]; then
        # Older installations have no marker. Verify them before reuse.
        echo "Checking unmarked $layer installation. If incomplete, choose a fresh software_dir."
        if [[ "$layer" == r ]]; then
            env -u LD_LIBRARY_PATH -u R_HOME "$prefix/bin/Rscript" --vanilla -e 'stopifnot(packageVersion("RobustRankAggreg")=="1.2.1",packageVersion("decoupleR")=="2.10.0",requireNamespace("OmnipathR",quietly=TRUE))'
        else
            "$prefix/bin/python" -B - "envs/$layer.txt" <<'PYTHON'
from importlib.metadata import version
import sys
if sys.version_info[:3] != (3,10,18):
    sys.exit("Wrong Python version. Choose a fresh software_dir.")
for line in open(sys.argv[1]):
    if line.strip() and not line.startswith("#"):
        package, expected = line.strip().split("==")
        if version(package) != expected:
            sys.exit("Incomplete environment. Check " + package)
PYTHON
        fi
        printf '%s\n' complete > "$prefix/.complete"
    fi
}
ensure_layer() {
    if [[ ! -e "$SOFTWARE_DIR/$1" ]]; then bash envs/install.sh "$1"; fi
    require_layer "$1" "$2"
}
if [[ "$step" == 00_base ]]; then ensure_layer base 00; else require_layer base 00; fi
source envs/activate.sh base
"$PYTHON" -B scripts/receipts.py begin "$step"
run_task() {
    bash run.sh "$@"
}
get_slides() {
    if [[ "$FETCH_SLIDES" == 1 ]]; then run_task fetch-slides "$@"; else run_task stage "$@"; fi
}
case "$step" in
    00_base) "$PYTHON" -B tests/test_launcher.py; run_task test ;;
    01_clinical) run_task clinical ;;
    02_network)
        ensure_layer r 02
        env -u LD_LIBRARY_PATH -u R_HOME "$RSCRIPT" --vanilla -e 'stopifnot(packageVersion("RobustRankAggreg")=="1.2.1",packageVersion("decoupleR")=="2.10.0",requireNamespace("OmnipathR",quietly=TRUE))'
        if [[ ! -f "$INPUT_DIR/progeny.csv" ]]; then run_task network; fi
        "$PYTHON" -B -c 'import sys;sys.path.insert(0,"scripts");from inputs import verified;verified("progeny.csv")'
        ;;
    03_pathways) run_task pathways ;;
    04_ranks) require_layer r 02; run_task ranks ;;
    05_external) run_task fetch-external; run_task external ;;
    06_comparison)
        # Build a fresh comparison workspace. Never use old copies in the report folder.
        destination="$OUTPUT_DIR"
        export OUTPUT_DIR="$LOGDIR/work"
        mkdir -p "$OUTPUT_DIR"
        "$PYTHON" -B scripts/receipts.py collect "$step"
        # Codex | 2026-12-20 18:46 Montréal | Read 5B labels only after estimation
        run_task check
        "$PYTHON" -B scripts/figure5b.py
        "$PYTHON" -B scripts/plots.py
        cp "$OUTPUT_DIR/"{comparison.json,tie_sensitivity.json,staining_wald.csv,figure5a.csv,figure5b.csv,figure5b.png,measurements.png,pathways.png,ranks.png,contributions.png} "$destination/"
        ;;
    07_archives) get_slides ;;
    08_spatial) run_task spatial ;;
    09_registration) run_task registration ;;
    10_pilot)
        get_slides B01
        run_task fetch-reference
        ensure_layer spatial 10
        source envs/activate.sh spatial
        run_task pilot
        ;;
    *) echo "Unknown step $step"; exit 2 ;;
esac
"$PYTHON" -B scripts/receipts.py finish "$step"
echo "PASS $step" | tee "$LOGDIR/success"
