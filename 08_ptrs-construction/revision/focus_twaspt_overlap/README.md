# FOCUS ∩ TWAS P+T gene lists (revision)

PTRS restricted to genes that are both in a FOCUS credible set and pass the TWAS P+T threshold,
one list per tissue or cell type and TWAS p-value threshold (5e-05, 5e-04, 0.005, 0.05).

1. `build_overlap_genelists.py` — intersects the FOCUS credible-set lists with the TWAS P+T lists.
2. `ptrs_score_v4_overlap.sbatch` (tissues) and `ptrs_score_v5_overlap.sbatch` (cell types) — stage 1,
   calling the corrected workers in `08_ptrs-construction/` (set `REPO_DIR` to the repository root).
3. `stage2_overlap.sbatch` → `stage2_concat_overlap.R` — stage 2, same computation as
   `../../stage2_concat_rescore.R`.

Outputs feed the FOCUS ∩ TWAS P+T models in `09_ptrs-unified_model-evaluation/revision/`.

| File | Ran from (under `REVISION_ROOT`) |
| --- | --- |
| `build_overlap_genelists.py` | `overlap_focus_pt/build_overlap_genelists.py` |
| `ptrs_score_v4_overlap.sbatch` | `overlap_focus_pt/ptrs_score_v4_overlap.sbatch` |
| `ptrs_score_v5_overlap.sbatch` | `overlap_focus_pt/ptrs_score_v5_overlap.sbatch` |
| `stage2_concat_overlap.R` | `overlap_focus_pt/stage2_concat_overlap.R` |
| `stage2_overlap.sbatch` | `overlap_focus_pt/stage2_overlap.sbatch` |
