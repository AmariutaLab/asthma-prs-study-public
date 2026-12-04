#!/bin/bash
#SBATCH --job-name=prscs_eval
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output="logs/%x.%j.out"
#SBATCH --export=ALL
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
DESIGN=${DESIGN:?}
cd ${REVISION_ROOT}/09_eval/${DESIGN}/prscs_run
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
${REVISION_ROOT}/env_eval39/bin/jupyter nbconvert --to notebook --execute \
  --ExecutePreprocessor.timeout=-1 --output executed__prscs_evaluation.ipynb prscs_evaluation.ipynb
