#!/usr/bin/env bash
# Codex | 2026-12-20 10:21 Montréal | One entry point for local and Slurm workflows
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
exec python3 -B scripts/workflow.py "$@"
