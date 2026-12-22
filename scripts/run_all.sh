#!/usr/bin/env bash
# One command for the exam calculations and postprocessing.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p results/compare
{ hostname; uname -a; lscpu; c++ --version; } > results/compare/machine.txt
python3 scripts/run_exam.py "$@"
python3 scripts/run_exam.py "$@" --profile
python3 scripts/postprocess.py
