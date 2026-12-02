#!/bin/bash
#SBATCH --job-name=pt_ptrspanel_merge
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output="logs/%x.%j.out"
#SBATCH --export=ALL
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
${PROJECT_ROOT}/miniconda3/bin/python3 ${REVISION_ROOT}/prs_snp_pt_ptrspanel/pt_merge.py ${PANEL:?}
