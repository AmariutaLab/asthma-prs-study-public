#!/bin/bash
#SBATCH --job-name=post_v2prs
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output="logs/%x.%j.out"
# 2026-10-18 PRS defaults rerun: summaries -> final models -> ancestry diagnostics -> R1.5 tables
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 MKL_NUM_THREADS=1 MPLBACKEND=Agg
R=${REVISION_ROOT}; PY=$R/env_eval39/bin/python
cd $R/v1_paper_pipeline/wide_tuning && $PY summarize.py
cd $R/v1_paper_pipeline/final_models && $PY export_final_predictions.py && $PY ancestry_diagnostics.py
cd $R/r15_final && $PY r15_supp_tables.py > r15_supp_tables.log 2>&1
echo done $(date)
