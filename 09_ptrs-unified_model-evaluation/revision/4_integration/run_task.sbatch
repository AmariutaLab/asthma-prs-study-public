#!/bin/bash
#SBATCH --job-name=wide
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output="logs/%x.%A_%a.out"
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 MKL_NUM_THREADS=1
ARGS=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${REVISION_ROOT}/v1_paper_pipeline/wide_tuning/${TASKS})
echo "ARGS=$ARGS host=$(hostname) start=$(date)"
${REVISION_ROOT}/env_eval39/bin/python ${REVISION_ROOT}/v1_paper_pipeline/wide_tuning/wide_integration.py $ARGS
echo "end=$(date)"
