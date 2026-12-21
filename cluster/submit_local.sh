#!/bin/bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
STUDY="${1:-profiles}"
python3 scripts/study.py "$STUDY" --binary build/cfdtoolkit --output study_results --resume
python3 scripts/study.py summarize --output study_results
