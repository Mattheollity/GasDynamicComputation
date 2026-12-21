#!/usr/bin/env bash
#SBATCH --job-name=cfd-exam
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
if [[ -n "${CFD_MODULES:-}" ]]; then
    # shellcheck disable=SC2086
    module load ${CFD_MODULES}
fi
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j "${SLURM_CPUS_PER_TASK}"
mkdir -p results/compare
{ hostname; uname -a; lscpu; c++ --version; } > results/compare/machine.txt
python3 scripts/run_exam.py "$@"
python3 scripts/run_exam.py "$@" --profile
