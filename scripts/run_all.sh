#!/usr/bin/env bash
# Stage 1: available schemes only; more cases will be added to run_exam.py.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p results/compare
{ hostname; uname -a; lscpu; c++ --version; } > results/compare/machine.txt
python3 scripts/run_exam.py "$@"
python3 scripts/run_exam.py "$@" --profile
python3 scripts/postprocess.py
