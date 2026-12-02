#!/bin/bash
#SBATCH --job-name=twaspt_linear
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
# Execute one meta_model_exploration run copy. DESIGN = original | gacrs_tuned
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
DESIGN=${DESIGN:?set DESIGN}
E=${REVISION_ROOT}/env_eval39
D=${REVISION_ROOT}/twas_pt_linear/${DESIGN}/runs
NB=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $D/runs.txt)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
cd $D
echo "DESIGN=$DESIGN NB=$NB host=$(hostname) start=$(date)"
$E/bin/jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=-1 ${ALLOW_ERRORS:+--allow-errors} \
    --ExecutePreprocessor.kernel_name=python3 --output "executed__${NB}" "$NB"
echo "done=$(date)"
