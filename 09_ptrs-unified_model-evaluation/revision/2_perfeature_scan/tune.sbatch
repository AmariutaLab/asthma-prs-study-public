#!/bin/bash
#SBATCH --job-name=focus_tuning
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --array=0-34
#SBATCH --output="logs/%x.%A_%a.out"
#SBATCH --export=ALL
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
${REVISION_ROOT}/env_eval39/bin/python ${REVISION_ROOT}/focus_tuning/tune_focus_perfeature.py ${SLURM_ARRAY_TASK_ID} ${NULLRUN:-}
