#!/bin/bash
#SBATCH --job-name=v1_nb
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output="logs/%x.%A_%a.out"
#SBATCH --export=ALL
# Execute line $SLURM_ARRAY_TASK_ID of $RUNDIR/runs.txt (notebook run copies). Set RUNDIR.
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
RUNDIR=${RUNDIR:?set RUNDIR}
E=${REVISION_ROOT}/env_eval39
NB=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $RUNDIR/${LIST:-runs.txt})
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
cd $RUNDIR
echo "RUNDIR=$RUNDIR NB=$NB host=$(hostname) start=$(date)"
$E/bin/jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=-1 ${ALLOW_ERRORS:+--allow-errors} \
    --ExecutePreprocessor.kernel_name=python3 --output "executed__${NB}" "$NB"
echo "done=$(date)"
