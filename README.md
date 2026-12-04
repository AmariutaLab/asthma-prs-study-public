# A multi-ancestry framework integrating polygenic and transcriptomic risk for childhood-onset asthma prediction

**Contributors**:

* Nan Huang (n5huang@ucsd.edu)
* Michelle Franc Ragsac (mragsac@ucsd.edu)
* Tiffany Amariuta (tamariutabartell@ucsd.edu)

This repository contains the code and associated notes for the pediatric asthma polygenic risk score (PRS) project.

## General Analysis Steps

| Step | Directory | Description |
|------|-----------|-------------|
| 1 | [`01_meta-analysis/`](01_meta-analysis/) | IVW fixed-effects meta-analysis of TAGC + GBMI European-ancestry asthma GWAS summary statistics |
| 2 | [`02_data-harmonization/`](02_data-harmonization/) | Data harmonization |
| 3 | [`03_ancestry-analysis/`](03_ancestry-analysis/) | ADMIXTURE ancestry analysis |
| 4 | [`04_prscs-prscsx-construction/`](04_prscs-prscsx-construction/) | PRS-CS / PRS-CSx construction |
| 5 | [`05_twas-analysis/`](05_twas-analysis/) | FUSION TWAS marginal-alpha computation per (chr, tissue) + sorted_gene / `.pos` artifacts consumed by FOCUS and PTRS construction |
| 7 | [`07_focus-finemapping/`](07_focus-finemapping/) | ma-FOCUS TWAS fine-mapping → per-(chr, tissue) credible-set gene lists for step 8 |
| 8 | [`08_ptrs-construction/`](08_ptrs-construction/) | PTRS construction (per-(chr, tissue) scoring + cross-chromosome concat) |
| 9 | [`09_ptrs-unified_model-evaluation/`](09_ptrs-unified_model-evaluation/) | Unified PTRS exploration + PTRS/PRS integration notebooks |
| 10 | [`10_revision-analyses/`](10_revision-analyses/) | Analyses added during peer review (SNP-level P+T PRS, matched-region SNP comparison, LD, ancestry, GWAS phenotype, ieQTL, DICE, matched-gene comparisons, supplementary tables) |

## Revision (2026, release v2.0-revision)

Code for every analysis added or changed during peer review:

- **Corrected PTRS scoring.** The step 08 workers no longer rewrite the cohort `.bim` (see
  [`08_ptrs-construction/README.md`](08_ptrs-construction/README.md#genotype-file-fix-revision-2026)).
  All PTRS in the revised manuscript were recomputed with them.
- **Revised evaluation under two selection procedures** (two-cohort and GACRS-only):
  [`09_ptrs-unified_model-evaluation/revision/`](09_ptrs-unified_model-evaluation/revision/).
- **New analyses:** [`10_revision-analyses/`](10_revision-analyses/).

| Table or figure | Code |
| --- | --- |
| Tables S3–S7 | `09_ptrs-unified_model-evaluation/revision/` → `10_revision-analyses/supp-tables/` |
| Table S8 (two-cohort versus GACRS-only selection) | `09_ptrs-unified_model-evaluation/revision/`, `10_revision-analyses/supp-tables/` |
| Table S9 (PTRS versus matched-region SNP scores) | `10_revision-analyses/matched-cis-snp/` |
| Table S10 (variant-level baselines) | `09_ptrs-unified_model-evaluation/revision/0_prs_baselines/`, `10_revision-analyses/snp-pt-prs/` |
| Tables S11–S12 (final models) | `09_ptrs-unified_model-evaluation/revision/4_integration/`, `5_final_models/` |
| Tables S13–S14 (ancestry strata, population structure) | `10_revision-analyses/ancestry/` |
| Tables S15–S16 (whole blood versus each cell type) | `10_revision-analyses/matched-genes/` |
| Figure S7 (local LD, GACRS versus CAMP) | `10_revision-analyses/ld-comparison/` |
| Figure S8 (pairwise expression-prediction and TWAS comparisons) | `10_revision-analyses/matched-genes/heatmap_pairwise.py` |
| Figure S9 (whole blood versus cell type, paired ΔAUROC) | `10_revision-analyses/matched-genes/fig_wb_ct.py` |

Individual-level data from GACRS and CAMP are controlled-access and are not included. Summary-level
resources (GWAS meta-analysis, OneK1K expression models, TWAS and FOCUS results) are on Zenodo:
https://zenodo.org/records/21506376.

