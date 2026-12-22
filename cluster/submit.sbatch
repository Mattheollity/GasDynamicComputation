#!/bin/bash
#SBATCH --job-name=cfdtoolkit
#SBATCH --time=04:00:00
#SBATCH --mem=3G
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/cfd_%A_%a.out
#SBATCH --error=logs/cfd_%A_%a.err
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export CFD_TASK_COUNT="${CFD_TASK_COUNT:-24}"
scheme_option=()
if [[ -n "${CFD_SCHEME:-}" ]]; then scheme_option=(--scheme "$CFD_SCHEME"); fi
python3 scripts/study.py "${CFD_STUDY:-profiles}" \
    --binary "${CFD_BINARY:-build/cfdtoolkit}" \
    --output "${CFD_OUTPUT:-study_results}" \
    --threads "$OMP_NUM_THREADS" --tasks "$CFD_TASK_COUNT" \
    --task-index "${SLURM_ARRAY_TASK_ID:-0}" "${scheme_option[@]}" --resume
