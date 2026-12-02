#!/usr/bin/env python3
"""Summarise the FOCUS single-feature tuning scan (every hyper-parameter setting) against TWAS-P+T.

Outputs (results_summary/):
  all_settings.csv                 every (gene list x feature x model x setting)
  hits_test053.csv                 settings with GACRS test AUC > 0.53, sorted by CAMP-only Balanced AUC
                                   (tiers: CAMP-bal > 0.55, > 0.59)
  hit_counts.csv                   how many settings / features pass each tier
  per_feature_best.csv             per feature, the best setting under 3 rules (original consistency rule, GACRS val,
                                   inner CV) vs the existing 7-model FOCUS result and TWAS-P+T (best of 4 thresholds)
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import glob
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(REVISION_ROOT)
H = R / "focus_tuning"; OUT = H / "results_summary"; OUT.mkdir(exist_ok=True)
A = pd.concat([pd.read_csv(f) for f in glob.glob(str(H / "results" / "*.csv"))], ignore_index=True)
if "genes" not in A: A["genes"] = np.nan
A["genes"] = A["genes"].fillna("FOCUS")
A.to_csv(OUT / "all_settings.csv", index=False)
real = A[~A.null]   # shuffled-PTRS null run excluded from the summary
print(f"settings scored: {len(real)} ({real.groupby(['genes', 'feature']).ngroups} gene-list x feature combinations)")

# 1) hits: GACRS test > 0.53 and high CAMP-only Balanced
H53 = real[real.GACRS_TEST_AUC > 0.53].sort_values("CAMP_BAL_AUC", ascending=False)
H53.to_csv(OUT / "hits_test053.csv", index=False)
rates = []
for genes in sorted(A.genes.unique()):
    for lab, d in [("real", real[real.genes == genes])]:
        for thr in [0.55, 0.57, 0.59]:
            s = d[(d.GACRS_TEST_AUC > 0.53) & (d.CAMP_BAL_AUC > thr)]
            rates.append({"genes": genes, "run": lab, "rule": f"test>0.53 & CAMP-bal>{thr}", "settings": len(s), "of_settings": len(d),
                          "pct_settings": round(100 * len(s) / max(len(d), 1), 2), "features_with_any": s.feature.nunique(), "of_features": d.feature.nunique()})
rates = pd.DataFrame(rates); rates.to_csv(OUT / "hit_counts.csv", index=False)

# 2) per-feature best under three selection rules, vs existing (7-model) results and FROZEN TWAS-P+T
def pick(d, rule):
    if rule == "original":   # notebook consistency rule: min of GACRS test, external full, CAMP-only Bal
        return d.assign(c=d[["GACRS_TEST_AUC", "EXT_FULL_AUC", "CAMP_BAL_AUC"]].min(axis=1)).sort_values("c", ascending=False).iloc[0]
    return d.sort_values("VAL_AUC" if rule == "GACRS val" else "INNER_CV_AUC", ascending=False).iloc[0]
def existing(path):
    if not path.exists(): return pd.DataFrame()
    d = pd.read_csv(path); ext = [c for c in d.columns if c.startswith("CAMP+") and c.endswith("_AUC")][0]
    d["c"] = d[["GACRS_AUC", ext, "CAMP_ONLY_BAL_AUC"]].min(axis=1)
    return d.sort_values("c", ascending=False).drop_duplicates("Feature").set_index("Feature")
PV = ["5e-05", "5e-04", "0_005", "0_05"]
EV = R / "09_eval/original/data/predictions"; OV = R / "overlap_focus_pt/eval/original/data/predictions"
rows = []
for (genes, f), d in real.groupby(["genes", "feature"]):
    mv = d.modality.iloc[0]; thr = None if genes == "FOCUS" else genes.split()[-1]; r = {"genes": genes, "modality": mv, "feature": f}
    for rule in ["original", "GACRS val", "inner CV"]:
        b = pick(d, rule)
        r[f"{rule}: model"] = f"{b.model} {b.params}"; r[f"{rule}: test"] = b.GACRS_TEST_AUC; r[f"{rule}: CAMP-bal"] = b.CAMP_BAL_AUC
    ex = existing((EV / f"meta_model_{mv}" if genes == "FOCUS" else OV / f"meta_model_{mv}__pval-{thr}") / "individual_3way_results.csv")
    r["existing 7-model (original rule): test"] = ex.GACRS_AUC.get(f, np.nan); r["existing 7-model (original rule): CAMP-bal"] = ex.CAMP_ONLY_BAL_AUC.get(f, np.nan)
    pts = {p: existing(EV / f"meta_model_{mv}__pval-{p}" / "individual_3way_results.csv") for p in PV}
    if thr:   # like-for-like: same threshold
        r["TWAS-P+T frozen (same thr): test"] = pts[thr].GACRS_AUC.get(f, np.nan); r["TWAS-P+T frozen (same thr): CAMP-bal"] = pts[thr].CAMP_ONLY_BAL_AUC.get(f, np.nan)
    c = {p: pts[p].CAMP_ONLY_BAL_AUC.get(f, np.nan) for p in PV}; t_ = {p: pts[p].GACRS_AUC.get(f, np.nan) for p in PV}
    r["TWAS-P+T frozen (best of 4): CAMP-bal"] = np.nanmax(list(c.values())) if any(pd.notna(v) for v in c.values()) else np.nan
    r["TWAS-P+T frozen (best of 4): test"] = np.nanmax(list(t_.values())) if any(pd.notna(v) for v in t_.values()) else np.nan
    rows.append(r)
P = pd.DataFrame(rows); P.to_csv(OUT / "per_feature_best.csv", index=False)
med = P.groupby(["genes", "modality"])[[c for c in P.columns if c.endswith(": test") or c.endswith(": CAMP-bal")]].median().round(3)
med.to_csv(OUT / "medians_by_version.csv")
with pd.option_context("display.width", 280, "display.max_columns", 40, "display.max_colwidth", 55, "display.float_format", "{:.3f}".format):
    print("\n== hit counts (GACRS test > 0.53 & high CAMP-bal) ==\n", rates.to_string(index=False))
    h = H53[H53.CAMP_BAL_AUC > 0.59]
    print(f"\n== {len(h)} settings with GACRS test > 0.53 and CAMP-bal > 0.59 (real) ==")
    print(h[["genes", "feature", "model", "params", "INNER_CV_AUC", "VAL_AUC", "GACRS_TEST_AUC", "CAMP_BAL_AUC", "CAMP_BAL_SD"]].to_string(index=False))
    print("\n== medians across features: tuned (3 rules) vs existing 7-model vs FROZEN TWAS-P+T ==\n", med.T.to_string())
