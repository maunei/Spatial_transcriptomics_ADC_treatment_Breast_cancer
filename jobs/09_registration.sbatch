#!/bin/bash
# Codex | 2026-12-20 10:22 Montréal | 09_registration
#SBATCH --job-name=adc_09_registration
#SBATCH --time=03:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/%x_%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
# setup_and_run_all.sh supplies the local account, partition and mail options.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
exec python3 -B scripts/workflow.py execute 09 --batch-file "${BASH_SOURCE[0]}" "$@"
