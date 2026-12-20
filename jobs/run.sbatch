#!/bin/bash
# Codex | 2026-12-20 08:55 Montréal | Submit from the repository root with one run.sh command
#SBATCH --job-name=spatial-check
#SBATCH --time=00:30:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/%x_%j.out
# Codex | 2026-12-20 13:42 Montréal | Separate single-command output from the numbered routes
set -euo pipefail
export TZ=America/Toronto
cd "${SLURM_SUBMIT_DIR:?submit from repository root}"
task="${1:?pass a run.sh command}"
[[ "$task" =~ ^[a-z-]+$ ]]
logdir="${LOG_DIR:-$PWD/logs}/${SLURM_JOB_ID}_${task}_$(date +%Y-%m-%d_%H-%M-%S)"
mkdir -p "$logdir"
cp "${BASH_SOURCE[0]}" run.sh "$logdir/"
cp -r config envs scripts tests "$logdir/"
echo "[$(date)] Starting $task"
echo "Node: ${SLURMD_NODENAME:-$(hostname)}"
echo "Job ID: $SLURM_JOB_ID"
echo "LOGDIR: $logdir"
trap 'code=$?; echo "[$(date)] Finished $task, exit $code"' EXIT
export INPUT_DIR="${INPUT_DIR:-$PWD/input}" OUTPUT_DIR="${OUTPUT_DIR:-$PWD/results/standalone}"
case "$task" in pilot) layer=spatial ;; *) layer=base ;; esac
source envs/activate.sh "$layer"
bash "$logdir/run.sh" "$@" 2>&1 | tee "$logdir/run.log"
grep -Fxq "Completed $task" "$logdir/run.log"
