#!/usr/bin/env python3
"""Round 1 (matched-gene comparison): single-feature PTRS of GTEx whole blood and esophagus mucosa
versus each OneK1K cell type, under each gene-prioritization strategy (FOCUS, FOCUS ∩ TWAS P+T,
TWAS P+T) and each selection procedure.

Input : final_comparison_per_feature.csv (09 revision/3_feature_selection/build_final_comparison.py)
Output: single_feature_blood_vs_celltypes.csv

One row per (selection procedure, strategy, feature). Where a feature was run at several TWAS
p-value thresholds, the threshold is chosen the way each procedure chooses it:
  version 1 (two-cohort selection): highest CAMP-Balanced AUROC
  version 2 (GACRS-only selection): features passing the GACRS-validation filter first, then
                                    highest GACRS-validation AUROC
`kept` = passed the GACRS-validation directionality filter.
Where every threshold of a feature gave the same metrics (AUROC 0.5, no signal), which threshold label is
reported is arbitrary; all reported values are identical.
"""
import os
from pathlib import Path
import pandas as pd

REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(os.environ.get("PROJECT_ROOT", "."), "revision"))
IN = Path(os.environ.get("PER_FEATURE_CSV", os.path.join(REVISION_ROOT, "final_comparison", "final_comparison_per_feature.csv")))
OUT = Path(os.environ.get("OUT_CSV", os.path.join(REVISION_ROOT, "matched_genes", "single_feature_blood_vs_celltypes.csv")))
FEATURES = ["Whole_Blood", "Esophagus_Mucosa", "b_intermediate", "b_memory", "b_naive", "cd14_mono", "cd16_mono",
            "cd4_ctl", "cd4_tcm", "cd4_tem", "cd8_naive", "cd8_tcm", "cd8_tem", "gdt", "mait", "nk", "nk_cd56bright", "treg"]
KEY = ["version", "approach", "feature"]

F = pd.read_csv(IN).rename(columns={"threshold": "thr"})
F = F[F.feature.isin(FEATURES)]
picked = []
for v, order in [(1, ["CAMP_BAL"]), (2, ["kept", "VAL"])]:
    g = F[F.version == v].sort_values(order, ascending=False, kind="stable")
    picked.append(g.groupby(KEY, sort=False).head(1))
S = pd.concat(picked)[["version", "approach", "feature", "thr", "model", "VAL", "TEST", "CAMP_BAL", "kept"]]
S = S.sort_values(["version", "approach", "CAMP_BAL"], ascending=[True, True, False])
S.to_csv(OUT, index=False)
print(S.groupby(["version", "approach"]).agg(n=("feature", "size"), kept=("kept", "sum")))
