#!/bin/bash
#SBATCH --job-name=v1_stack_pf
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --array=0-166%60
#SBATCH --output="logs/%x.%A_%a.out"
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
${REVISION_ROOT}/env_eval39/bin/python ${REVISION_ROOT}/v1_paper_pipeline/stacking_perfeature/stack_perfeature.py ${SLURM_ARRAY_TASK_ID}
