#!/bin/bash
#SBATCH --job-name=wbct_s2_eval
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output="logs/%x.%j.out"
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
export OPENBLAS_NUM_THREADS=1
cd ${REVISION_ROOT}/matched_genes
${PROJECT_ROOT}/R-4.3.1/bin/Rscript ${REVISION_ROOT}/matched_genes/stage2_concat_matched.R WBCT_b_intermediate WBCTF_b_intermediate WBCT_b_memory WBCTF_b_memory WBCT_b_naive WBCTF_b_naive WBCT_cd14_mono WBCTF_cd14_mono WBCT_cd16_mono WBCTF_cd16_mono WBCT_cd4_ctl WBCTF_cd4_ctl WBCT_cd4_naive WBCTF_cd4_naive WBCT_cd4_tcm WBCTF_cd4_tcm WBCT_cd4_tem WBCTF_cd4_tem WBCT_cd8_naive WBCTF_cd8_naive WBCT_cd8_tcm WBCTF_cd8_tcm WBCT_cd8_tem WBCTF_cd8_tem WBCT_gdt WBCTF_gdt WBCT_mait WBCTF_mait WBCT_nk WBCTF_nk WBCT_nk_cd56bright WBCTF_nk_cd56bright WBCT_treg WBCTF_treg 
${REVISION_ROOT}/env_eval39/bin/python ${REVISION_ROOT}/matched_genes/wb_ct_eval.py
