#!/bin/bash
#SBATCH --job-name=gwas_pheno_prep
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output="logs/%x.%j.out"
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
export OPENBLAS_NUM_THREADS=1
${REVISION_ROOT}/env_eval39/bin/python ${REVISION_ROOT}/gwas_phenotype_pt/prep_sumstats.py
