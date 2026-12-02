#!/usr/bin/env python3
"""Experiment A, step 1 — per-sample predictions of the FINAL models (the scan-selected settings in
wide_tuning/results), for the 4 runs {focus,overlap}_v{1,2}:
  single PTRS features (the run's cross-modal pair), unified PTRS (tissue, cell type), unified PTRS + PRS-CS/CSx,
  cross-modal + PRS-CS/CSx.
Each selected setting is refit on GACRS train exactly as in the scan (wide_integration.py) and scored on GACRS val,
GACRS test and CAMP-only. The CAMP-only Balanced AUC is recomputed and must equal the scan's value.
Output: final_predictions.csv (long format) + final_models.csv (one row per model).
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import ast
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import cross_val_predict

H = Path(REVISION_ROOT + "/v1_paper_pipeline")
sys.path.insert(0, str(H / "wide_tuning")); sys.argv = ["x"]
import wide_integration as W   # noqa: E402

OUT = H / "final_models"; RES = H / "wide_tuning/results"
SETS = {"va": "GACRS val", "te": "GACRS test", "ca": "CAMP-only"}
preds, models, DIFFS = [], [], []


def fit_predict(sel, D):
    """Scores of the selected setting on val/test/CAMP (+ whether they are probabilities)."""
    if sel.family == "Rank Addition":
        rs = lambda X: sum(rankdata(X[:, j]) / len(X) for j in range(X.shape[1]))
        return {k: rs(D[f"X{k}"]) for k in SETS}, False
    m = W.make(sel.family, ast.literal_eval(sel.params)).fit(D["Xtr"], D["ytr"])
    return {k: m.predict_proba(D[f"X{k}"])[:, 1] for k in SETS}, True


def record(run, v, stage, modality, prs, sel, D, ids, label):
    p, is_prob = fit_predict(sel, D)
    b = W.bal(D["yca"], p["ca"])[0].mean()
    # Exact reproduction is expected except for saga-solver models (Elastic Net), whose data shuffling is not seeded;
    # those may differ slightly from the scan. Tolerate <= 0.01 and record the difference.
    assert abs(b - sel.CAMP_BAL_AUC) <= 0.01, (run, stage, modality, prs, b, sel.CAMP_BAL_AUC)
    DIFFS.append({"run": run, "stage": stage, "modality": modality, "prs": prs, "setting": f"{sel.family} {sel.params}",
                  "scan_CAMP_BAL": sel.CAMP_BAL_AUC, "export_CAMP_BAL": b, "diff": b - sel.CAMP_BAL_AUC})
    name = f"{label} [{run}]"
    models.append({"model": name, "run": run, "version": v, "genes": "FOCUS" if run.startswith("focus") else "FOCUS∩TWAS-P+T",
                   "stage": stage, "modality": modality, "prs": prs, "setting": f"{sel.family} {sel.params}", "is_probability": is_prob,
                   "VAL_AUC": roc_auc_score(D["yva"], p["va"]), "GACRS_TEST_AUC": roc_auc_score(D["yte"], p["te"]), "CAMP_BAL_AUC": b})
    for k, es in SETS.items():
        preds.append(pd.DataFrame({"model": name, "eval_set": es, "sample_id": list(ids[k]), "score": p[k], "y_true": D[f"y{k}"]}))
    print(f"  {name:70s} {sel.family:26s} val {models[-1]['VAL_AUC']:.3f} test {models[-1]['GACRS_TEST_AUC']:.3f} CAMP-bal {b:.3f}", flush=True)


for run in ["focus_v1", "focus_v2", "overlap_v1", "overlap_v2"]:
    R, v, cm = W.run_info(run); print(f"== {run}")
    # single PTRS features of the cross-modal pair (per-feature probabilities from the cross-modal notebook)
    o = pd.read_csv(R / "data/predictions/integrated_ptrs_prs_combined/per_feature_oof.csv")
    for f in cm["features"]:
        name = f"PTRS {f} [{run}]"; d = o[o.feature == f]
        g = lambda c: d[d.cohort == c]
        ba = W.bal(g("CAMP_only").y_true.values, g("CAMP_only").score.values)[0].mean()
        models.append({"model": name, "run": run, "version": v, "genes": "FOCUS" if run.startswith("focus") else "FOCUS∩TWAS-P+T",
                       "stage": "single feature", "modality": f, "prs": "", "setting": f"{cm['per_feature_models'][f]} {cm['per_feature_params'][f]}",
                       "is_probability": True, "VAL_AUC": roc_auc_score(g("GACRS_val").y_true, g("GACRS_val").score),
                       "GACRS_TEST_AUC": roc_auc_score(g("GACRS_test").y_true, g("GACRS_test").score), "CAMP_BAL_AUC": ba})
        for c, es in [("GACRS_val", "GACRS val"), ("GACRS_test", "GACRS test"), ("CAMP_only", "CAMP-only")]:
            preds.append(pd.DataFrame({"model": name, "eval_set": es, "sample_id": g(c).sample_id.values, "score": g(c).score.values, "y_true": g(c).y_true.values}))
    for mv in ["tissue", "ct"]:
        D, ids, feats, _ = W.unified_data(run, mv)
        u = W.select(pd.read_csv(RES / f"unified__{run}__{mv}.csv"), v)
        record(run, v, "unified PTRS", mv, "", u, D, ids, f"Unified PTRS ({mv})")
        # unified PTRS inputs for the unified + PRS models (OOF on train), exactly as wide_integration `uniprs`
        if u.family == "Rank Addition":
            rs = lambda X: sum(rankdata(X[:, j]) / len(X) for j in range(X.shape[1])); up = {k: rs(D[f"X{k}"]) for k in ["tr", "te", "va", "ca"]}
        else:
            m = W.make(u.family, ast.literal_eval(u.params))
            up = {"tr": cross_val_predict(m, D["Xtr"], D["ytr"], cv=W.CV, method="predict_proba")[:, 1]}
            m.fit(D["Xtr"], D["ytr"]); up |= {k: m.predict_proba(D[f"X{k}"])[:, 1] for k in ["te", "va", "ca"]}
        frames = {k: pd.DataFrame({"unified_PTRS": up[k]}, index=ids[k]) for k in up}
        y = {k: pd.Series(D[f"y{k}"], index=ids[k]) for k in up}
        for lab in ["PRS-CS", "PRS-CSx"]:
            D2, ids2 = W.add_prs(frames, y, R, cm, lab, W.CAMP_SRC_UNI)
            s = W.select(pd.read_csv(RES / f"uniprs__{run}__{mv}__{lab}.csv"), v)
            record(run, v, "unified PTRS + PRS", mv, lab, s, D2, ids2, f"Unified PTRS ({mv}) + {lab}")
    fr, yy, _ = W.cross_frames(R)
    for lab in ["PRS-CS", "PRS-CSx"]:
        D3, ids3 = W.add_prs(fr, yy, R, cm, lab, W.CAMP_SRC_CROSS)
        s = W.select(pd.read_csv(RES / f"cross__{run}__{lab}.csv"), v)
        record(run, v, "cross-modal", "tissue+ct", lab, s, D3, ids3, f"Cross-modal + {lab}")
pd.concat(preds, ignore_index=True).to_csv(OUT / "final_predictions.csv", index=False)
pd.DataFrame(models).to_csv(OUT / "final_models.csv", index=False)
pd.DataFrame(DIFFS).to_csv(OUT / "reproduction_check.csv", index=False)
print(f"saved {len(models)} models; max |scan - export| CAMP-bal = {pd.DataFrame(DIFFS)['diff'].abs().max():.4f}")
