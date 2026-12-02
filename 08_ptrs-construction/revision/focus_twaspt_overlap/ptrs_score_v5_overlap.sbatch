#!/bin/bash
################################################################################
# Per-chromosome PTRS scoring driver -- CT (17 OneK1K cell types).
# SLURM array, chr 1-22. For the tissue (39 GTEx) version, use the v4 sibling
# scripts (ptrs_score_v4.sbatch + ptrs_score_groupC_v4.R).
#
# For each cell type in TISSUES, this job invokes `ptrs_score_groupC_v5.R` on
# the assigned chromosome to compute per-gene imputed-expression scores via
# PLINK --score and accumulate them into per-(chr, cell-type)
# `all_data{,_keep,_sign}.rds` files that the concat RMDs in this folder
# consume.
#
# Configuration matrix (set COHORT below):
#
#   COHORT       OUTPUT_DIR                    PLINK basename
#   ----------   ---------------------------   -----------------------------
#   gacrs_1kg    outputs_17CT_focus_gacrs_1kg  GACRS_1kg/GACRS_1kg_chr
#   camp_gtex    outputs_17CT_focus_camp_gtex  CAMP_GTEX/CAMP_GTEX_chr
################################################################################
#SBATCH --job-name="overlap_ptrs_17CT"
#SBATCH --chdir="/path/to/working_dir"
#SBATCH --output="logs/%x.%A_%a.out"
#SBATCH --error="logs/%x.%A_%a.err"
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --array=1-22
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=40G
#SBATCH --time=48:00:00
#SBATCH --export=ALL
################################################################################

set -euo pipefail

# ---- USER CONFIG --------------------------------------------------------------
COHORT="${COHORT:-camp_gtex}"           # "gacrs_1kg" or "camp_gtex"
PVAL="${PVAL:-1}"                       # FDR/p-value tag used in output paths

PROJECT_ROOT="${PROJECT_ROOT}"
SCRIPT_DIR="${PROJECT_ROOT}/gene_model/score_function"
# -------------------------------------------------------------------------------

echo "-------------------------------------------------------------------------"
echo "Initializing environment with PIXI"
echo "-------------------------------------------------------------------------"
WORKER_DIR="${REPO_DIR:?set REPO_DIR to the repository root}/08_ptrs-construction"
OUT_ROOT="${REVISION_ROOT}/overlap_focus_pt/outputs"
cd "${WORKER_DIR}"
RSCRIPT="${PROJECT_ROOT}/R-4.3.1/bin/Rscript"
export PLINK="${PROJECT_ROOT}/plink"
"${RSCRIPT}" --version

CHROMOSOME="${SLURM_ARRAY_TASK_ID}"

# 17 OneK1K cell types (CT-only path tables live in TWAS/rebuilt_ct/, 5 columns)
TWAS_PATH_TABLE="${PROJECT_ROOT}/TWAS/rebuilt_ct/twas_path_table_ct_new.csv"
GENE_LIST_TEMPLATE="${REVISION_ROOT}/overlap_focus_pt/genelists/17CT/{pval}/fdr_sig_genes_chr{chr}_{tissue}.txt"   # FOCUS ∩ TWAS-P+T
TISSUES=(
    b_intermediate b_memory b_naive cd14_mono cd16_mono cd4_ctl cd4_naive cd4_tcm
    cd4_tem cd8_naive cd8_tcm cd8_tem gdt mait nk nk_cd56bright treg
)

case "${COHORT}" in
    gacrs_1kg)
        PLINK_BASENAME="${PROJECT_ROOT}/GACRS_1kg/GACRS_1kg_chr"
        OUTPUT_DIR_BASE="${OUT_ROOT}/outputs_17CT_overlap_gacrs_1kg"
        ;;
    camp_gtex)
        PLINK_BASENAME="${PROJECT_ROOT}/CAMP_GTEX/CAMP_GTEX_chr"
        OUTPUT_DIR_BASE="${OUT_ROOT}/outputs_17CT_overlap_camp_gtex"
        ;;
    *)
        echo "ERROR: unknown COHORT='${COHORT}' (expected 'gacrs_1kg' or 'camp_gtex')" >&2
        exit 1
        ;;
esac

echo "FEATURE_SET=ct  COHORT=${COHORT}  PVAL=${PVAL}  CHR=${CHROMOSOME}"
echo "TWAS_PATH_TABLE=${TWAS_PATH_TABLE}"
echo "PLINK_BASENAME=${PLINK_BASENAME}"
echo "GENE_LIST_TEMPLATE=${GENE_LIST_TEMPLATE}"
echo "OUTPUT_DIR_BASE=${OUTPUT_DIR_BASE}"

echo "-------------------------------------------------------------------------"
echo "Running ptrs_score_groupC_v5.R per cell type"
echo "-------------------------------------------------------------------------"

SKIPPED=(); FAILED=()
BIM="${PLINK_BASENAME}${CHROMOSOME}.bim"
BIM_MD5_BEFORE=$(md5sum "${BIM}" | cut -d" " -f1)
echo "BIM guard: ${BIM} md5=${BIM_MD5_BEFORE}"
for TISSUE in "${TISSUES[@]}"; do
    echo "-------------------------------------------------------------------------"
    echo ">>>>> Evaluating ${TISSUE}"

    TISSUE_OUTPUT_DIR="${OUTPUT_DIR_BASE}/${PVAL}/${TISSUE}"
    mkdir -p "${TISSUE_OUTPUT_DIR}"

    # CT TWAS path table has 5 columns:
    #   tissue, gtex_twas, transcripts, weights, PANEL
    # No separate filter column -- pass transcripts as the (no-op) filter.
    line=$(grep "^\"${TISSUE}\"," "${TWAS_PATH_TABLE}" || true)
    if [[ -z "${line}" ]]; then
        echo "Error: no entry for tissue '${TISSUE}' in ${TWAS_PATH_TABLE}" >&2
        exit 1
    fi
    line_clean=$(echo "${line}" | tr -d '"')
    IFS=',' read -r tissue_name gtex_file transcript_file weight_file_bname panel <<< "${line_clean}"
    transcript_filter_file="${transcript_file}"

    echo "---- PARSED VARIABLES ----"
    echo "tissue_name=${tissue_name}"
    echo "gtex_file=${gtex_file}"
    echo "transcripts=${transcript_file}"
    echo "filter_file=${transcript_filter_file}"
    echo "weights=${weight_file_bname}"
    echo "PANEL=${panel}"
    echo "--------------------------"

    WORKER_ERR="$(mktemp)"; rc=0
    "${RSCRIPT}" "${WORKER_DIR}/ptrs_score_groupC_v5.R" \
        "${CHROMOSOME}" \
        "${transcript_file}" \
        "${gtex_file}" \
        "${transcript_filter_file}" \
        "${weight_file_bname}" \
        "${TISSUE_OUTPUT_DIR}" \
        "${TISSUE}" \
        "${PVAL}" \
        "${PLINK_BASENAME}" \
        "${GENE_LIST_TEMPLATE}" 2> "${WORKER_ERR}" || rc=$?
    cat "${WORKER_ERR}" >&2
    if (( rc != 0 )); then
        if grep -qE "Gene list file not found|No significant genes found" "${WORKER_ERR}"; then
            echo "SKIP ${TISSUE} chr${CHROMOSOME}: nothing to score"; SKIPPED+=("${TISSUE}")
        else
            echo "WORKER ERROR ${TISSUE} chr${CHROMOSOME} (exit ${rc})" >&2; FAILED+=("${TISSUE}")
        fi
    fi
    rm -f "${WORKER_ERR}"
done
echo "skipped (nothing to score): ${#SKIPPED[@]} | worker errors: ${#FAILED[@]} ${FAILED[*]:-}"
BIM_MD5_AFTER=$(md5sum "${BIM}" | cut -d" " -f1)
if [[ "${BIM_MD5_AFTER}" != "${BIM_MD5_BEFORE}" ]]; then
    echo "ERROR: ${BIM} changed during the run (${BIM_MD5_BEFORE} -> ${BIM_MD5_AFTER})" >&2
    exit 1
fi
echo "BIM guard OK: ${BIM} unchanged"
if (( ${#FAILED[@]} )); then echo "ERROR: worker failed for: ${FAILED[*]}" >&2; exit 1; fi

echo "-------------------------------------------------------------------------"
echo "Done!"
echo "========================================================================="
