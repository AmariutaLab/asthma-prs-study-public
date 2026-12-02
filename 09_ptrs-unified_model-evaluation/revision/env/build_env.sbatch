#!/bin/bash
#SBATCH --job-name=build_env_eval39
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output="logs/%x.%j.out"
#SBATCH --export=ALL
# Python 3.9 env matching the original notebook runs (python 3.9.21 kernel)
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
cd ${REVISION_ROOT}
# private package cache: the shared miniconda3/pkgs has py3.9 packages corrupted by an interrupted build
export CONDA_PKGS_DIRS=${REVISION_ROOT}/conda_pkgs
mkdir -p "$CONDA_PKGS_DIRS"
rm -rf ./env_eval39
${PROJECT_ROOT}/miniconda3/bin/conda create -y -q -p ./env_eval39 -c conda-forge --override-channels \
  "python=3.9" "pandas=2.2" "scikit-learn=1.6" numpy scipy matplotlib seaborn joblib nbconvert ipykernel
OPENBLAS_NUM_THREADS=1 ./env_eval39/bin/python -c "import sys,sklearn,pandas,numpy,nbconvert;print('env ok: python',sys.version.split()[0],'sklearn',sklearn.__version__,'pandas',pandas.__version__,'numpy',numpy.__version__)"
./env_eval39/bin/python -m ipykernel install --prefix ./env_eval39 --name python3 >/dev/null
./env_eval39/bin/conda list --explicit > 09_eval/env_eval39.lock.txt 2>/dev/null || ./env_eval39/bin/python -m pip freeze > 09_eval/env_eval39.pip-freeze.txt
