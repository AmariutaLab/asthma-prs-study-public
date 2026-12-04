#!/bin/bash
#SBATCH --job-name=overlap_stage2
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output="logs/%x.%j.out"
#SBATCH --export=ALL
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
${PROJECT_ROOT}/R-4.3.1/bin/Rscript ${REVISION_ROOT}/overlap_focus_pt/stage2_concat_overlap.R 5e-05 5e-04 0_005 0_05
