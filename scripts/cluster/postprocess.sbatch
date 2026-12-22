#!/usr/bin/env bash
#SBATCH --job-name=cfd-exam-post
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
if [[ -n "${CFD_PYTHON_MODULES:-}" ]]; then
    # shellcheck disable=SC2086
    module load ${CFD_PYTHON_MODULES}
fi
python3 scripts/postprocess.py
