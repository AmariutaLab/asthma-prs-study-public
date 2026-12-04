#!/bin/bash
#SBATCH --job-name=wbem_s2_eval
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output="logs/%x.%j.out"
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
export OPENBLAS_NUM_THREADS=1
cd ${REVISION_ROOT}/matched_genes
${PROJECT_ROOT}/R-4.3.1/bin/Rscript ${REVISION_ROOT}/matched_genes/stage2_concat_matched.R WB_EM
${REVISION_ROOT}/env_eval39/bin/python ${REVISION_ROOT}/matched_genes/wb_em_eval.py
