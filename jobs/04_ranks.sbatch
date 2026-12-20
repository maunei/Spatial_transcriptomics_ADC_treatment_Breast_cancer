#!/bin/bash
# Codex | 2026-12-20 10:22 Montréal | 04_ranks
#SBATCH --job-name=adc_04_ranks
#SBATCH --time=00:20:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/%x_%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
# setup_and_run_all.sh supplies the local account, partition and mail options.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
exec python3 -B scripts/workflow.py execute 04 --batch-file "${BASH_SOURCE[0]}" "$@"
