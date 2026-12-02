# 09 — Revision evaluation (2026)

Code for the evaluation reported in the revised manuscript. It runs on the corrected PTRS from
[`08_ptrs-construction/`](../../08_ptrs-construction/) (see *Genotype-file fix* there) and evaluates every
model under two selection procedures:

- **Two-cohort selection** (`original`, `v1`): feature and model selection use GACRS-test and
  CAMP-Balanced AUROC, as in the original submission.
- **GACRS-only selection** (`gacrs_only`, `gacrs_tuned`, `v2`): all selection uses the GACRS validation
  split; GACRS-test and CAMP are used only for evaluation.

The notebooks in the parent folder are the original-submission pipeline and are left unchanged; the
generators in `4_integration/` read them as templates.

## Run order

| Step | Folder | What it does | Feeds |
| --- | --- | --- | --- |
| 0 | `0_prs_baselines/` | PRS-CS and PRS-CSx baselines at software defaults (`prscs_evaluation.ipynb`, `run_prscs.sbatch`) | PRS rows of Tables S7, S8, S10 |
| 1 | `1_perfeature_fixed/` | Per-feature PTRS models with the fixed classifier set, for FOCUS, TWAS P+T (linear) and FOCUS ∩ TWAS P+T gene lists, under each selection procedure. Each notebook is a template; the per-threshold copies differ only in `MODEL_VERSION` / `P_VAL`. | Tables S4, S5 |
| 2 | `2_perfeature_scan/` | Wider per-feature classifier scan (`tune_focus_perfeature.py`, feature indices 0–166) and per-feature stacking, then `summarize_tuning.py` | Tables S3–S5 |
| 3 | `3_feature_selection/` | `build_final_comparison.py`: combines steps 1–2 and applies each procedure's selection rule | Tables S3, S7 |
| 4 | `4_integration/` | `build_shortlists.py` → `make_pipeline_runs.py` / `make_twaspt_runs.py` → `run_nb.sbatch` (stage 1: per-modality meta-models and cross-modal; stage 2: unimodal), then `wide_integration.py` via `run_task.sbatch` with the `tasks*.txt` lists (unified → unified + PRS → cross-modal → feature ablation) | Tables S6, S7, S11, S12 |
| 5 | `5_final_models/` | `post_v2prs.sbatch`: `summarize.py` → `export_final_predictions.py` → ancestry diagnostics and ancestry tables (in [`10_revision-analyses/ancestry/`](../../10_revision-analyses/ancestry/)) | Tables S8, S10–S14 |

The supplementary workbook is then built by [`10_revision-analyses/supp-tables/`](../../10_revision-analyses/supp-tables/).

`2_perfeature_scan/tune.sbatch` is written with `--array=0-34` (FOCUS features); the FOCUS ∩ TWAS P+T
features (indices 35–166) were run with the same script and an `--array` override.

## Environment

Python 3.9; exact package versions in `env/requirements.txt` (`env/build_env.sbatch` builds it).
Set `PROJECT_ROOT` (data and tool root) and `REVISION_ROOT` (revision working directory, default
`$PROJECT_ROOT/revision`); SLURM headers use `YOUR_ACCOUNT` and `/path/to/...` placeholders.

## Data

All inputs and outputs are individual-level (per-sample PTRS, phenotypes, predictions) from
controlled-access cohorts and are not included. Scripts expect the working-directory layout they
were run from:

| File | Ran from (under `REVISION_ROOT`) |
| --- | --- |
| `1_perfeature_fixed/meta_model_original.ipynb` | `09_eval/original/runs/meta_model_tissue__P0_05.ipynb` |
| `1_perfeature_fixed/meta_model_gacrs_only.ipynb` | `09_eval/gacrs_tuned/runs/meta_model_tissue__P0_05.ipynb` |
| `1_perfeature_fixed/run_meta.sbatch` | `09_eval/run_meta.sbatch` |
| `0_prs_baselines/prscs_evaluation.ipynb` | `09_eval/original/prscs_run/prscs_evaluation.ipynb` |
| `0_prs_baselines/run_prscs.sbatch` | `09_eval/run_prscs.sbatch` |
| `env/build_env.sbatch` | `09_eval/build_env.sbatch` |
| `1_perfeature_fixed/meta_model_twaspt_linear_original.ipynb` | `twas_pt_linear/original/runs/meta_model_tissue__P0_05.ipynb` |
| `1_perfeature_fixed/meta_model_twaspt_linear_gacrs_only.ipynb` | `twas_pt_linear/gacrs_tuned/runs/meta_model_tissue__P0_05.ipynb` |
| `1_perfeature_fixed/run_meta_linear.sbatch` | `twas_pt_linear/run_meta_linear.sbatch` |
| `1_perfeature_fixed/meta_perfeature_overlap_original.ipynb` | `overlap_focus_pt/eval/original/runs/meta_perfeature_tissue__P0_05.ipynb` |
| `1_perfeature_fixed/meta_perfeature_overlap_gacrs_only.ipynb` | `overlap_focus_pt/eval/gacrs_tuned/runs/meta_perfeature_tissue__P0_05.ipynb` |
| `1_perfeature_fixed/run_perfeature_overlap.sbatch` | `overlap_focus_pt/run_perfeature.sbatch` |
| `2_perfeature_scan/tune_focus_perfeature.py` | `focus_tuning/tune_focus_perfeature.py` |
| `2_perfeature_scan/tune.sbatch` | `focus_tuning/tune.sbatch` |
| `2_perfeature_scan/summarize_tuning.py` | `focus_tuning/summarize_tuning.py` |
| `2_perfeature_scan/summarize.sbatch` | `focus_tuning/summarize.sbatch` |
| `2_perfeature_scan/stack_perfeature.py` | `v1_paper_pipeline/stacking_perfeature/stack_perfeature.py` |
| `2_perfeature_scan/stack.sbatch` | `v1_paper_pipeline/stacking_perfeature/stack.sbatch` |
| `3_feature_selection/build_final_comparison.py` | `final_comparison/build_final_comparison.py` |
| `3_feature_selection/final.sbatch` | `final_comparison/final.sbatch` |
| `4_integration/build_shortlists.py` | `v1_paper_pipeline/build_shortlists.py` |
| `4_integration/make_pipeline_runs.py` | `v1_paper_pipeline/make_pipeline_runs.py` |
| `4_integration/make_twaspt_runs.py` | `v1_paper_pipeline/make_twaspt_runs.py` |
| `4_integration/run_nb.sbatch` | `v1_paper_pipeline/run_nb.sbatch` |
| `4_integration/wide_integration.py` | `v1_paper_pipeline/wide_tuning/wide_integration.py` |
| `4_integration/run_task.sbatch` | `v1_paper_pipeline/wide_tuning/run_task.sbatch` |
| `4_integration/summarize.py` | `v1_paper_pipeline/wide_tuning/summarize.py` |
| `5_final_models/export_final_predictions.py` | `v1_paper_pipeline/final_models/export_final_predictions.py` |
| `5_final_models/post_v2prs.sbatch` | `v1_paper_pipeline/post_v2prs.sbatch` |
