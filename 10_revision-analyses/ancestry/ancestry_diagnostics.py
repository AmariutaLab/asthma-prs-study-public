#!/usr/bin/env python3
"""Experiment A, step 2 — R1.4 / R1.5 diagnostics on the FROZEN final models (no refitting, no reselection).

Input: final_predictions.csv (export_final_predictions.py) + r15_ancestry/ancestry_covariates.csv (pre-declared strata).
For every final model, on GACRS test and CAMP-only:
  1. Ancestry-stratified discrimination: the SAME predictions, subset to each pre-declared stratum (GACRS: AMR-ancestry
     tertiles; CAMP: EUR-majority / AFR-majority / other). AUROC with DeLong 95% CI; reported only with >= 20 cases and
     >= 20 controls. For CAMP also the balanced resampling within the stratum (controls vs equal number of cases, x100).
  2. Calibration (probability outputs only): calibration-in-the-large, calibration slope, Brier.
  3. Residual population structure: score ~ PC1-10 (R2, F-test; all and controls only) and asthma OR per SD before /
     after PC adjustment (within cohort; PCs are cohort-specific).
  4. Ancestry as a feature: logistic models fitted on GACRS val — [score], [score + ADMIXTURE proportions],
     [ADMIXTURE proportions] — evaluated on GACRS test and CAMP-only (ADMIXTURE proportions are comparable across
     cohorts; PCs are not). Reports the change in AUROC from adding ancestry.
Statistics functions are imported from r15_ancestry/r15_analysis.py (same code as the PRS-baseline diagnostics).
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

R = Path(REVISION_ROOT)
sys.path.insert(0, str(R / "r15_ancestry"))
import r15_analysis as A   # noqa: E402  (delong/auc_ci, calibration, structure, ANC, MIN_N)

H = R / "v1_paper_pipeline/final_models"
P = pd.read_csv(H / "final_predictions.csv"); M = pd.read_csv(H / "final_models.csv").set_index("model")
ADM = ["ADMIX_AFR", "ADMIX_AMR", "ADMIX_EAS", "ADMIX_SAS"]   # EUR is the reference (proportions sum to 1)


def bal(y, s, n=100):
    y = np.asarray(y); s = np.asarray(s); ca, ct = np.where(y == 1)[0], np.where(y == 0)[0]; a = []
    for i in range(n):
        idx = np.r_[np.random.RandomState(i).choice(ca, size=len(ct), replace=False), ct]; a.append(roc_auc_score(y[idx], s[idx]))
    return float(np.mean(a)), float(np.std(a))


strat, cal, struct, anc = [], [], [], []
for name, d0 in P.groupby("model", sort=False):
    meta = M.loc[name]; is_prob = bool(meta.is_probability)
    d = d0.set_index("sample_id").join(A.ANC, how="inner")
    assert len(d) == len(d0) and (d.y_true == d.asthma).all(), name
    base = {"model": name, "run": meta.run, "version": meta.version, "genes": meta.genes, "stage": meta.stage, "modality": meta.modality, "prs": meta.prs}
    for es in ["GACRS test", "CAMP-only"]:
        g = d[d.eval_set == es]
        for st, h in [("ALL", g)] + list(g.groupby("stratum")):
            nc, nn = int(h.y_true.sum()), int((h.y_true == 0).sum())
            row = {**base, "eval_set": es, "stratum": st, "n": len(h), "cases": nc, "controls": nn}
            if nc >= A.MIN_N and nn >= A.MIN_N:
                a, lo, hi = A.auc_ci(h.y_true, h.score); row |= {"AUC": a, "CI_lo": lo, "CI_hi": hi}
                if es == "CAMP-only": b, bsd = bal(h.y_true.values, h.score.values); row |= {"AUC_balanced": b, "AUC_balanced_SD": bsd}
            else:
                row |= {"note": "not estimable (<20 cases or controls)"}
            strat.append(row)
            if is_prob and (st == "ALL" or es == "GACRS test") and nc >= A.MIN_N and nn >= A.MIN_N:
                cal.append({**base, "eval_set": es, "stratum": st, **A.calibration(h.y_true, h.score)})
        gg = g.copy()   # predicted probability itself (log-odds of tree/SVM outputs near 0/1 create extreme outliers)
        struct.append({**base, "eval_set": es, **A.structure(gg)})
    # 4. ancestry as a feature — fitted on GACRS val only
    d = d.assign(s=d.score)   # model output on its own scale (probability or rank sum); z-scored with GACRS-val statistics
    v = d[d.eval_set == "GACRS val"]; mu, sd = v.s.mean(), v.s.std()
    feats = {"score": ["z"], "score + ancestry": ["z"] + ADM, "ancestry only": ADM}
    d = d.assign(z=(d.s - mu) / sd); v = d[d.eval_set == "GACRS val"]
    fits = {k: LogisticRegression(C=1e6, solver="lbfgs", max_iter=5000).fit(v[c].values, v.y_true.values) for k, c in feats.items()}
    for es in ["GACRS test", "CAMP-only"]:
        g = d[d.eval_set == es]; row = {**base, "eval_set": es}
        pr = {k: fits[k].predict_proba(g[c].values)[:, 1] for k, c in feats.items()}
        for k in feats:
            row[f"AUC {k}"] = roc_auc_score(g.y_true, pr[k])
            if es == "CAMP-only": row[f"AUC_balanced {k}"] = bal(g.y_true.values, pr[k])[0]
        row["dAUC adding ancestry"] = row["AUC score + ancestry"] - row["AUC score"]
        if es == "CAMP-only": row["dAUC_balanced adding ancestry"] = row["AUC_balanced score + ancestry"] - row["AUC_balanced score"]
        anc.append(row)
S, C, T, N = map(pd.DataFrame, (strat, cal, struct, anc))
S.to_csv(H / "stratified_auc.csv", index=False); C.to_csv(H / "calibration.csv", index=False)
T.to_csv(H / "population_structure.csv", index=False); N.to_csv(H / "ancestry_as_feature.csv", index=False)
with pd.option_context("display.width", 260, "display.max_colwidth", 60, "display.float_format", "{:.3f}".format):
    e = S[(S.eval_set == "CAMP-only") & S.stratum.isin(["ALL", "EUR-major"])].pivot(index="model", columns="stratum", values=["AUC", "CI_lo", "CI_hi", "AUC_balanced"])
    print("== CAMP: all vs EUR-majority ==\n", e.to_string())
    g = S[S.eval_set == "GACRS test"].pivot(index="model", columns="stratum", values="AUC"); print("\n== GACRS test by AMR tertile ==\n", g.to_string())
    print("\n== calibration (ALL) ==\n", C[C.stratum == "ALL"][["model", "eval_set", "CITL_intercept", "cal_slope", "Brier"]].to_string(index=False))
    print("\n== structure ==\n", T[["model", "eval_set", "R2_score~PCs_all", "p_score~PCs_all", "OR_perSD_unadj", "OR_perSD_PCadj", "LRT_p_score_given_PCs"]].to_string(index=False))
    print("\n== ancestry as feature ==\n", N[["model", "eval_set", "AUC score", "AUC score + ancestry", "AUC ancestry only", "dAUC adding ancestry"]].to_string(index=False))
