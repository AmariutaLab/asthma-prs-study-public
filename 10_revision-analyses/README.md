# 10 — Revision analyses (2026)

Analyses added in response to reviewers. Each subfolder is self-contained; run order within a folder
is listed below. PTRS inputs come from the corrected scoring in
[`08_ptrs-construction/`](../08_ptrs-construction/) and model outputs from
[`09_ptrs-unified_model-evaluation/revision/`](../09_ptrs-unified_model-evaluation/revision/).

| Folder | Analysis | Reported in |
| --- | --- | --- |
| [`snp-pt-prs/`](snp-pt-prs/) | Conventional SNP-level P+T PRS (LD clumping + p-value thresholds), scored on the tissue and cell-type genotype sets | Tables S7, S8, S10 |
| [`matched-cis-snp/`](matched-cis-snp/) | PTRS versus SNP-level P+T scores built from the same genes' cis regions | Table S9 |
| [`ld-comparison/`](ld-comparison/) | Local LD in GACRS versus CAMP for the cis-window SNPs of the final features | Figure S7 |
| [`ancestry/`](ancestry/) | Ancestry-stratified AUROC, calibration and residual population structure | Tables S13, S14 |
| [`gwas-phenotype/`](gwas-phenotype/) | Childhood-onset and adult-onset asthma GWAS versus the all-age meta-analysis, with harmonized SNP P+T | Response to reviewers (round 1) |
| [`ieqtl/`](ieqtl/) | GTEx v8 cell-type interaction eQTLs (neutrophils, epithelial cells, keratinocytes) for PTRS genes | Response to reviewers (round 1) |
| [`dice/`](dice/) | Overlap of PTRS genes with DICE immune-cell eGenes | Response to reviewers (round 1) |
| [`matched-genes/`](matched-genes/) | Expression prediction, TWAS, FOCUS and PTRS on matched gene sets: GTEx tissues and OneK1K cell types (round 1), and GTEx whole blood versus each OneK1K cell type (round 2) | Figure S8; Tables S15, S16; Figure S9 |
| [`supp-tables/`](supp-tables/) | Builds the revised supplementary workbook | Tables S3–S16 |

## Run order

**snp-pt-prs/** — `pt_clump_score_ptrspanel.sbatch` (array over chromosomes; `PANEL=onek1k` or `gtex`)
→ `pt_merge.sbatch` (`pt_merge.py`) → `evaluate_pt.py`. Thresholds are in `ranges.txt`.

**matched-cis-snp/** — `build_snp_sets_final.R` → `pt_restricted.sbatch` → `eval.sbatch`
(`evaluate_r13_final.py`) → `make_supp_table_r13.py`. `final_features.tsv` lists the eight final features
and their stage-1 score directories (relative to `REVISION_ROOT`).

**ld-comparison/** — `export_gene_snps.R` → `extract.sbatch` → `ld_compare.py`, `ld_vs_1kg.py` → `ld_figure.py`.
`extract.sbatch` reads cohort sample lists (`keep_gacrs.txt`, `keep_camp.txt`) that are not included.

**ancestry/** — `build_ancestry_table.py` → (models from 09 step 5) → `ancestry_diagnostics.py` →
`r15_supp_tables.py`. `r15_analysis.py` holds the shared statistics. Set `ANCESTRY_SOURCE_DIR` to the
outputs of steps 02–03 (joint PCA and ADMIXTURE).

**gwas-phenotype/** — `prep.sbatch` (`prep_sumstats.py`) → `pt_swap.sbatch` → `eval.sbatch` (`evaluate_swap.py`).
Uses the Ferreira et al. childhood-onset and adult-onset asthma summary statistics (set `SUMSTATS_DIR`) and
`../snp-pt-prs/ranges.txt`.

**ieqtl/** — `ieqtl_chisq.py`, on the public GTEx v8 ieQTL release.

**dice/** — `dice_overlap.py`, on the public DICE eQTL downloads.

**matched-genes/** — round 1: `common_gene_stats.py`, `heatmap_pairwise.py` (Figure S8);
`build_wb_em.py` → `stage1.sbatch` → `stage2_eval.sbatch` (`stage2_concat_matched.R`, `wb_em_eval.py`);
`single_feature_blood_vs_celltypes.py` (single-feature comparison, from the 09 per-feature results).
Round 2: `build_wb_ct.py` → `stage1.sbatch` (`core_v4.sh` for whole blood, `core_v5.sh` for cell types;
`PVAL=WBCT_<cell type>` or `WBCTF_<cell type>`) → `stage2_eval_wbct.sbatch` (`wb_ct_eval.py`) → `fig_wb_ct.py`.
`ptrs_helpers.py` is shared. Stage 1 calls the corrected workers in `08_ptrs-construction/` (set `REPO_DIR`).

**supp-tables/** — `refit_scan_best.py` (`refit.sbatch`) → `build_s3_s7_data.py` → `write_workbook.py` (S1–S7)
→ `refresh_r15_formatted.py` → `add_revision_sheets.py` (S8–S14) → `add_round2_sheets.py` (S15–S16).
`add_revision_sheets.py` also reads three formatted spreadsheets prepared by hand from the outputs above
(the selection comparison, the PTRS versus SNP panels and the formatted ancestry table). Needs `openpyxl`.

## Environment and data

Python 3.9 (versions in `../09_ptrs-unified_model-evaluation/revision/env/requirements.txt`, plus `openpyxl`
for the workbook), R 4.3.1 with `data.table`, and PLINK 1.9. Set `PROJECT_ROOT` (data and tool root) and
`REVISION_ROOT` (revision working directory, default `$PROJECT_ROOT/revision`). SLURM headers use
`YOUR_ACCOUNT` and `/path/to/...` placeholders.

Cohort genotypes, phenotypes, sample lists and all per-sample outputs are controlled-access and not
included. Scripts expect the working-directory layout they were run from:

| File | Ran from (under `REVISION_ROOT`) |
| --- | --- |
| `ancestry/ancestry_diagnostics.py` | `v1_paper_pipeline/final_models/ancestry_diagnostics.py` |
| `supp-tables/build_s3_s7_data.py` | `supp_tables_rev/build_s3_s7_data.py` |
| `supp-tables/refit_scan_best.py` | `supp_tables_rev/refit_scan_best.py` |
| `supp-tables/refit.sbatch` | `supp_tables_rev/scan_refit/refit.sbatch` |
| `supp-tables/write_workbook.py` | `supp_tables_rev/write_workbook.py` |
| `snp-pt-prs/pt_clump_score_ptrspanel.sbatch` | `prs_snp_pt_ptrspanel/pt_clump_score_ptrspanel.sbatch` |
| `snp-pt-prs/pt_merge.py` | `prs_snp_pt_ptrspanel/pt_merge.py` |
| `snp-pt-prs/pt_merge.sbatch` | `prs_snp_pt_ptrspanel/pt_merge.sbatch` |
| `snp-pt-prs/evaluate_pt.py` | `prs_snp_pt_ptrspanel/evaluate_pt.py` |
| `snp-pt-prs/ranges.txt` | `prs_snp_pt_ptrspanel/ranges.txt` |
| `matched-cis-snp/build_snp_sets_final.R` | `r13_final/build_snp_sets_final.R` |
| `matched-cis-snp/pt_restricted.sbatch` | `r13_final/pt_restricted.sbatch` |
| `matched-cis-snp/evaluate_r13_final.py` | `r13_final/evaluate_r13_final.py` |
| `matched-cis-snp/eval.sbatch` | `r13_final/eval.sbatch` |
| `matched-cis-snp/make_supp_table_r13.py` | `r13_final/make_supp_table_r13.py` |
| `matched-cis-snp/final_features.tsv` | `r13_final/final_features.tsv` |
| `ld-comparison/export_gene_snps.R` | `r14_ld/export_gene_snps.R` |
| `ld-comparison/extract.sbatch` | `r14_ld/extract.sbatch` |
| `ld-comparison/ld_compare.py` | `r14_ld/ld_compare.py` |
| `ld-comparison/ld_vs_1kg.py` | `r14_ld/ld_vs_1kg.py` |
| `ld-comparison/ld_figure.py` | `r14_ld/ld_figure.py` |
| `ancestry/build_ancestry_table.py` | `r15_ancestry/build_ancestry_table.py` |
| `ancestry/r15_analysis.py` | `r15_ancestry/r15_analysis.py` |
| `ancestry/r15_supp_tables.py` | `r15_final/r15_supp_tables.py` |
| `gwas-phenotype/prep_sumstats.py` | `gwas_phenotype_pt/prep_sumstats.py` |
| `gwas-phenotype/prep.sbatch` | `gwas_phenotype_pt/prep.sbatch` |
| `gwas-phenotype/pt_swap.sbatch` | `gwas_phenotype_pt/pt_swap.sbatch` |
| `gwas-phenotype/evaluate_swap.py` | `gwas_phenotype_pt/evaluate_swap.py` |
| `gwas-phenotype/eval.sbatch` | `gwas_phenotype_pt/eval.sbatch` |
| `ieqtl/ieqtl_chisq.py` | `gtex_ieqtl/ieqtl_chisq.py` |
| `dice/dice_overlap.py` | `dice_lung/dice_overlap.py` |
| `matched-genes/common_gene_stats.py` | `matched_genes/common_gene_stats.py` |
| `matched-genes/heatmap_pairwise.py` | `matched_genes/heatmap_pairwise.py` |
| `matched-genes/build_wb_em.py` | `matched_genes/build_wb_em.py` |
| `matched-genes/wb_em_eval.py` | `matched_genes/wb_em_eval.py` |
| `matched-genes/build_wb_ct.py` | `matched_genes/build_wb_ct.py` |
| `matched-genes/core_v4.sh` | `matched_genes/core_v4.sh` |
| `matched-genes/core_v5.sh` | `matched_genes/core_v5.sh` |
| `matched-genes/stage1.sbatch` | `matched_genes/stage1.sbatch` |
| `matched-genes/stage2_concat_matched.R` | `matched_genes/stage2_concat_matched.R` |
| `matched-genes/stage2_eval.sbatch` | `matched_genes/stage2_eval.sbatch` |
| `matched-genes/stage2_eval_wbct.sbatch` | `matched_genes/stage2_eval_wbct.sbatch` |
| `matched-genes/wb_ct_eval.py` | `matched_genes/wb_ct_eval.py` |
| `matched-genes/fig_wb_ct.py` | `matched_genes/fig_wb_ct.py` |
| `matched-genes/ptrs_helpers.py` | `matched_genes/ptrs_helpers.py` |
| `supp-tables/add_revision_sheets.py` | `supp_tables_rev/add_revision_sheets.py` |
| `supp-tables/add_round2_sheets.py` | `supp_tables_rev/add_round2_sheets.py` |
| `supp-tables/refresh_r15_formatted.py` | `supp_tables_rev/refresh_r15_formatted.py` |
| `matched-genes/single_feature_blood_vs_celltypes.py` | `(reconstructed, see script header)` |
