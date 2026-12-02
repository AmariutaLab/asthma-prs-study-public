#!/bin/bash
#SBATCH --job-name=overlap_perfeature
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --array=1-8
#SBATCH --output="logs/%x.%A_%a.out"
#SBATCH --export=ALL
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
D=${REVISION_ROOT}/overlap_focus_pt/eval/${DESIGN:?}/runs
NB=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $D/runs.txt)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
cd $D
${REVISION_ROOT}/env_eval39/bin/jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=-1 --allow-errors --output "executed__${NB}" "$NB"
