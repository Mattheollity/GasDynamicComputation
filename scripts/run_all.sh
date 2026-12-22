#!/usr/bin/env bash
# One command for the exam calculations and postprocessing.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p results/compare
bash scripts/machine_info.sh > results/compare/machine.txt 2>&1
python3 scripts/run_exam.py "$@"
python3 scripts/run_exam.py "$@" --profile
python3 scripts/postprocess.py
