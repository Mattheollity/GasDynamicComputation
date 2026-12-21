#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p logs
job=$(sbatch --parsable --output=logs/exam_%j.log scripts/cluster/calculate.sbatch "$@")
sbatch --dependency=afterok:"${job%%;*}" --output=logs/post_%j.log scripts/cluster/postprocess.sbatch
