#!/usr/bin/env python3
"""Final per-feature PTRS comparison: 2 selection versions x 3 gene-list approaches (tissue + cell type).

Approaches
  TWAS-P+T         : LINEAR models only (Ridge x3, Lasso, Elastic Net) — as stated in the paper; from the corrected
                     linear-only reruns (twas_pt_linear/{original,gacrs_tuned}); 4 TWAS p-value thresholds
  FOCUS∩TWAS-P+T   : linear + nonlinear + tuned — candidate pool = original 7 models + tuning scan (kNN excluded,
                     it exploits GACRS duplicate samples) + per-feature stacking (paper Stacking-Fixed; code fix); 4 thresholds
  FOCUS            : linear + nonlinear + tuned — same pool; P=1 (FOCUS gene lists)
Versions
  1 original selection : as in the paper (STAR Methods + Results L587-592): (feature, classifier) settings passing
                         GACRS test > 0.53 AND CAMP-only Bal > 0.52; per feature the passing setting with the highest
                         CAMP-only Bal; features ranked by CAMP-only Bal. The CAMP + reference-sample
                         ("external full") set is NOT used anywhere (not part of the paper);
  2 GACRS-tuned        : per feature, setting with the highest GACRS-val AUC; keep if GACRS-val AUC > 0.5;
                         top-1 = highest GACRS-val AUC among kept; GACRS test and CAMP reported once
All on the bim-corrected PTRS, same GACRS val/train/test split and CAMP-only (Balanced 64v64 x 100).
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(REVISION_ROOT)
OUT = R / "final_comparison"
PV = ["5e-05", "5e-04", "0_005", "0_05"]
LIN = {"Ridge (C=0.01)", "Ridge (C=0.1)", "Ridge (C=1.0)", "Lasso (C=0.1)", "Elastic Net"}


def std7(path_orig, path_gt, lab):
    """original 7-model per-feature results -> common columns (VAL from the GACRS-tuned run: same fits/split)."""
    o = pd.read_csv(path_orig); g = pd.read_csv(path_gt)
    m = o.merge(g[["Feature", "Model", "VAL_AUC"]], on=["Feature", "Model"], how="left")
    return pd.DataFrame({"feature": m.Feature, "model": m.Model, "params": "(original 7-model setting)", "VAL": m.VAL_AUC,
                         "TEST": m.GACRS_AUC, "CAMP_BAL": m.CAMP_ONLY_BAL_AUC, "CAMP_BAL_SD": m.CAMP_ONLY_BAL_AUC_std, "source": lab})


def tuned(genes):
    a = pd.read_csv(R / "focus_tuning/results_summary/all_settings.csv")
    st = sorted((R / "v1_paper_pipeline/stacking_perfeature/results").glob("*.csv"))   # item-2 code fix: per-feature stacking
    a = pd.concat([a] + [pd.read_csv(f) for f in st], ignore_index=True)
    a = a[(~a.null.astype(bool)) & (a.genes == genes) & (a.model != "k-nearest neighbours")]
    return pd.DataFrame({"feature": a.feature, "model": a.model, "params": a.params, "VAL": a.VAL_AUC, "TEST": a.GACRS_TEST_AUC,
                         "CAMP_BAL": a.CAMP_BAL_AUC, "CAMP_BAL_SD": a.CAMP_BAL_SD, "source": "tuning scan"})


def candidates(approach, mv, thr):
    sub = "" if thr == "1" else f"__pval-{thr}"
    if approach == "TWAS-P+T":
        d = std7(R / f"twas_pt_linear/original/data/predictions/meta_model_{mv}{sub}/individual_3way_results.csv",
                 R / f"twas_pt_linear/gacrs_tuned/data/predictions/meta_model_{mv}{sub}/individual_3way_results.csv", "linear-only rerun")
        assert set(d.model) <= LIN, f"non-linear model in TWAS-P+T: {set(d.model) - LIN}"
        return d
    if approach == "FOCUS":
        base = std7(R / f"09_eval/original/data/predictions/meta_model_{mv}/individual_3way_results.csv",
                    R / f"09_eval/gacrs_tuned/data/predictions/meta_model_{mv}/individual_3way_results.csv", "original 7 models")
        t = tuned("FOCUS")
    else:
        base = std7(R / f"overlap_focus_pt/eval/original/data/predictions/meta_model_{mv}{sub}/individual_3way_results.csv",
                    R / f"overlap_focus_pt/eval/gacrs_tuned/data/predictions/meta_model_{mv}{sub}/individual_3way_results.csv", "original 7 models")
        t = tuned(f"FOCUS∩P+T {thr}")
    t = t[t.feature.isin(base.feature)]
    return pd.concat([base, t], ignore_index=True)


def _order(d, key):
    """Sort by the selection key (desc); exact ties broken deterministically by model name, then params
    (never by another cohort's AUC)."""
    return d.assign(_p=d.params.astype(str)).sort_values([key, "model", "_p"], ascending=[False, True, True],
                                                         kind="mergesort").drop(columns="_p")


def select(d, version):
    if version == 1:   # paper STAR Methods: (feature, classifier) must pass test>0.53 & CAMP-bal>0.52; strongest = highest CAMP-bal
        ok = (d.TEST > 0.53) & (d.CAMP_BAL > 0.52)
        kept = _order(d[ok], "CAMP_BAL").drop_duplicates("feature")
        rest = _order(d[~d.feature.isin(kept.feature)], "CAMP_BAL").drop_duplicates("feature")
        return pd.concat([kept, rest]), kept, "CAMP_BAL"
    b = _order(d.dropna(subset=["VAL"]), "VAL").drop_duplicates("feature")
    return b, b[b.VAL > 0.5], "VAL"


rows, perfeat = [], []
for version in [1, 2]:
    for approach in ["TWAS-P+T", "FOCUS∩TWAS-P+T", "FOCUS"]:
        for mv in ["tissue", "ct"]:
            pooled = []
            for thr in (["1"] if approach == "FOCUS" else PV):
                d = candidates(approach, mv, thr)
                b, kept, key = select(d, version)
                b = b.assign(version=version, approach=approach, modality=mv, threshold=thr, kept=b.feature.isin(kept.feature))
                perfeat.append(b); pooled.append(b)
                top = kept.sort_values(key, ascending=False).iloc[0] if len(kept) else None
                rows.append({"version": version, "approach": approach, "modality": mv, "threshold": thr,
                             "n_evaluated": b.feature.nunique(), "n_kept": len(kept),
                             "top_feature": top.feature if top is not None else "", "top_model": f"{top.model} {top.params if top.source=='tuning scan' else ''}".strip() if top is not None else "",
                             "top_VAL": top.VAL if top is not None else np.nan, "top_TEST": top.TEST if top is not None else np.nan,
                             "top_CAMP_BAL": top.CAMP_BAL if top is not None else np.nan, "top_CAMP_BAL_SD": top.CAMP_BAL_SD if top is not None else np.nan,
                             "median_TEST_kept": kept.TEST.median(), "median_CAMP_BAL_kept": kept.CAMP_BAL.median(),
                             "median_TEST_all": b.TEST.median(), "median_CAMP_BAL_all": b.CAMP_BAL.median(),
                             "kept_features": ", ".join(f"{r.feature}({r.CAMP_BAL:.3f})" for r in kept.sort_values(key, ascending=False).itertuples())})
            if approach != "FOCUS":   # overall top across the 4 thresholds, by the version's own rule
                P = pd.concat(pooled); K = P[P.kept]; key = "CAMP_BAL" if version == 1 else "VAL"
                top = K.sort_values(key, ascending=False).iloc[0] if len(K) else None
                rows.append({"version": version, "approach": approach, "modality": mv, "threshold": "ALL (best across 4)",
                             "n_evaluated": P.feature.nunique(), "n_kept": K.feature.nunique(),
                             "top_feature": f"{top.feature} [P<{top.threshold}]" if top is not None else "", "top_model": top.model if top is not None else "",
                             "top_VAL": top.VAL if top is not None else np.nan, "top_TEST": top.TEST if top is not None else np.nan,
                             "top_CAMP_BAL": top.CAMP_BAL if top is not None else np.nan, "top_CAMP_BAL_SD": top.CAMP_BAL_SD if top is not None else np.nan})
S = pd.DataFrame(rows); F = pd.concat(perfeat, ignore_index=True)
S.to_csv(OUT / "final_comparison_summary.csv", index=False); F.to_csv(OUT / "final_comparison_per_feature.csv", index=False)
with pd.option_context("display.width", 260, "display.max_columns", 30, "display.max_colwidth", 60, "display.float_format", "{:.3f}".format):
    for v, lab in [(1, "VERSION 1 — original selection (GACRS test + CAMP; paper rule: setting passes test>0.53 & CAMP-bal>0.52, pick/rank by CAMP-bal; top by CAMP-bal)"),
                   (2, "VERSION 2 — GACRS-tuned (selection on GACRS val only; keep val>0.5; top by val; test & CAMP reported once)")]:
        print(f"\n{'=' * 20} {lab} {'=' * 20}")
        print(S[S.version == v][["approach", "modality", "threshold", "n_evaluated", "n_kept", "top_feature", "top_model",
                                 "top_VAL", "top_TEST", "top_CAMP_BAL", "median_TEST_kept", "median_CAMP_BAL_kept"]].to_string(index=False))
print("\nsaved:", OUT / "final_comparison_summary.csv", "|", OUT / "final_comparison_per_feature.csv")
