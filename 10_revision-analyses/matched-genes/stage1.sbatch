#!/bin/bash
#SBATCH --job-name=matched_s1
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --array=1-22
#SBATCH --output="logs/%x.%A_%a.out"
#SBATCH --export=ALL
# R1.1 matched-gene PTRS scoring. CORE = v4 (tissue: Whole_Blood, Esophagus_Mucosa) | v5 (OneK1K cell types)
# COHORT as in the core script; TAGS = space-separated gene-set tags (cell-type names for v4, "matched" for v5).
set -uo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
D=${REVISION_ROOT}/matched_genes
fail=0
for t in ${TAGS}; do
  echo "########## TAG=$t CORE=${CORE} COHORT=${COHORT} CHR=${SLURM_ARRAY_TASK_ID}"
  PVAL="$t" COHORT="${COHORT}" bash $D/core_${CORE}.sh > $D/logs/core_${CORE}_${COHORT}_${t}_chr${SLURM_ARRAY_TASK_ID}.log 2>&1 || { echo "FAILED tag $t"; fail=1; }
done
exit $fail
