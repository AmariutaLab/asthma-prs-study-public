#!/bin/bash
################################################################################
# Per-chromosome PTRS scoring driver -- tissue (39 GTEx bulk tissues).
# SLURM array, chr 1-22. For the CT (17 OneK1K cell-type) version, use the v5
# sibling scripts (ptrs_score_v5.sbatch + ptrs_score_groupC_v5.R).
#
# For each tissue in TISSUES, this job invokes `ptrs_score_groupC_v4.R` on the
# assigned chromosome to compute per-gene imputed-expression scores via PLINK
# --score and accumulate them into per-(chr, tissue)
# `all_data{,_keep,_sign}.rds` files that the concat RMDs in this folder
# consume.
#
# Configuration matrix (set COHORT below):
#
#   COHORT       OUTPUT_DIR                          PLINK basename
#   ----------   ---------------------------------   -----------------------------
#   gacrs_1kg    outputs_39_focus_gacrs_1kg_new      GACRS_1kg/GACRS_1kg_chr
#   camp_1k1k    outputs_39_focus_camp_1k1k          CAMP_onek1k/CAMP_onek1k_chr
################################################################################
#SBATCH --job-name="overlap_ptrs_39"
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
COHORT="${COHORT:-gacrs_1kg}"           # "gacrs_1kg" or "camp_1k1k"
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

# 39 GTEx bulk tissues (tissue path table lives in TWAS/rebuilt/, 6 columns)
TWAS_PATH_TABLE="${PROJECT_ROOT}/TWAS/rebuilt/twas_path_table_39_new.csv"
GENE_LIST_TEMPLATE="${REVISION_ROOT}/overlap_focus_pt/genelists/39/{pval}/fdr_sig_genes_chr{chr}_{tissue}.txt"   # FOCUS ∩ TWAS-P+T
TISSUES=(
    Thyroid Pancreas Spleen Testis Uterus Adrenal_Gland Esophagus_Muscularis
    Esophagus_Mucosa Cells_Cultured_fibroblasts Skin_Sun_Exposed_Lower_leg
    Artery_Tibial Nerve_Tibial Heart_Atrial_Appendage Brain_Spinal_cord_cervical_c-1
    Liver Cells_EBV-transformed_lymphocytes Lung Prostate Muscle_Skeletal Ovary
    Brain_Cortex Brain_BasalGanglia Brain_Cerebellum Whole_Blood Adipose_Subcutaneous
    Adipose_Visceral_Omentum Artery_Aorta Colon_Sigmoid Colon_Transverse Brain_Limbic
    Artery_Coronary Brain_Substantia_nigra Breast_Mammary_Tissue Heart_Left_Ventricle
    Minor_Salivary_Gland Pituitary Skin_Not_Sun_Exposed_Suprapubic Stomach Vagina
)

case "${COHORT}" in
    gacrs_1kg)
        PLINK_BASENAME="${PROJECT_ROOT}/GACRS_1kg/GACRS_1kg_chr"
        OUTPUT_DIR_BASE="${OUT_ROOT}/outputs_39_overlap_gacrs_1kg_new"
        ;;
    camp_1k1k)
        PLINK_BASENAME="${PROJECT_ROOT}/CAMP_onek1k/CAMP_onek1k_chr"
        OUTPUT_DIR_BASE="${OUT_ROOT}/outputs_39_overlap_camp_1k1k"
        ;;
    *)
        echo "ERROR: unknown COHORT='${COHORT}' (expected 'gacrs_1kg' or 'camp_1k1k')" >&2
        exit 1
        ;;
esac

echo "FEATURE_SET=tissue  COHORT=${COHORT}  PVAL=${PVAL}  CHR=${CHROMOSOME}"
echo "TWAS_PATH_TABLE=${TWAS_PATH_TABLE}"
echo "PLINK_BASENAME=${PLINK_BASENAME}"
echo "GENE_LIST_TEMPLATE=${GENE_LIST_TEMPLATE}"
echo "OUTPUT_DIR_BASE=${OUTPUT_DIR_BASE}"

echo "-------------------------------------------------------------------------"
echo "Running ptrs_score_groupC_v4.R per tissue"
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

    # Tissue TWAS path table has 6 columns:
    #   tissue, gtex_twas, transcripts, transcript_keep_file, weights, PANEL
    # transcript_keep_file is a real subset filter (e.g. heritable-genes list).
    line=$(grep "^\"${TISSUE}\"," "${TWAS_PATH_TABLE}" || true)
    if [[ -z "${line}" ]]; then
        echo "Error: no entry for tissue '${TISSUE}' in ${TWAS_PATH_TABLE}" >&2
        exit 1
    fi
    line_clean=$(echo "${line}" | tr -d '"')
    IFS=',' read -r tissue_name gtex_file transcript_file transcript_filter_file weight_file_bname panel <<< "${line_clean}"

    echo "---- PARSED VARIABLES ----"
    echo "tissue_name=${tissue_name}"
    echo "gtex_file=${gtex_file}"
    echo "transcripts=${transcript_file}"
    echo "filter_file=${transcript_filter_file}"
    echo "weights=${weight_file_bname}"
    echo "PANEL=${panel}"
    echo "--------------------------"

    WORKER_ERR="$(mktemp)"; rc=0
    "${RSCRIPT}" "${WORKER_DIR}/ptrs_score_groupC_v4.R" \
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
