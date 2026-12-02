#!/usr/bin/env python3
"""R1.5 supplementary tables (frozen predictions only — every stratum is a SUBSET of the same per-sample predictions;
no refitting, no reselection, no recalibration).

  SuppTable_R15_ancestry_counts.csv : n / cases / controls and mean (SD) ADMIXTURE proportions per cohort x split x stratum
  SuppTable_R15_stratified_auc.csv  : one row per model — AUROC (DeLong 95% CI) in GACRS test overall and by AMR tertile,
                                      CAMP-only overall and EUR-majority; nested paired bootstrap of
                                      ΔAUROC(EUR-majority − all CAMP) and ΔAUROC(GACRS AMR T3 − T1)
  SuppTable_R15_structure_r2.csv    : R² of score ~ PC1-10 per cohort, F-test P and bootstrap 95% CI
Models: variant-level baselines (as in baseline_balanced.py) + all final models (final_predictions.csv).
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

R = Path(REVISION_ROOT); H = R / "r15_final"
sys.path.insert(0, str(R / "r15_ancestry")); sys.argv = ["x"]
import r15_analysis as A   # noqa: E402

B, SEED = 1000, 2026
ANC = A.ANC
ADM = ["ADMIX_EUR", "ADMIX_AMR", "ADMIX_AFR", "ADMIX_EAS", "ADMIX_SAS"]

# ---- 1. ancestry counts
rows = []
for (c, sp), g in ANC.groupby(["cohort", "split"]):
    for st, h in [("ALL", g)] + list(g.groupby("stratum")):
        r = {"cohort": c, "split": sp, "stratum": st, "n": len(h), "cases": int(h.asthma.sum()), "controls": int((h.asthma == 0).sum())}
        r |= {f"{a.split('_')[1]} mean (SD)": f"{h[a].mean():.2f} ({h[a].std():.2f})" for a in ADM}
        rows.append(r)
C = pd.DataFrame(rows); C.to_csv(H / "SuppTable_R15_ancestry_counts.csv", index=False)

# ---- predictions
# PRS: post-fix evaluation run (identical to the archived predictions), CAMP scored on the CAMP_GTEX genotype set —
# the same CAMP PRS used by the R1.2 table and by the cross-modal models (wide_integration CAMP_SRC_CROSS = camp-gtex).
PRS_FILE = R / "09_eval/original/prscs_run/data/predictions/prscs_evaluation/prs_predictions.csv"
q = pd.read_csv(PRS_FILE); q = q[q.config == "PRS only"]
preds = []
for m in ["PRS-CS", "PRS-CSx"]:
    for es, lab in [("GACRS Test", "GACRS test"), ("CAMP-only (GTEx)", "CAMP-only")]:
        d = q[(q.method == m) & (q.eval_set == es)].drop_duplicates("sample_id")
        preds.append(d[["sample_id", "score", "y_true"]].assign(eval_set=lab, model=f"{m} (no ancestry covariates)", version="baseline"))
BASE = {"SNP P+T onek1k [original]": "SNP P+T, tissue genotype set [primary threshold]", "SNP P+T gtex [original]": "SNP P+T, cell-type genotype set [primary threshold]",
        "SNP P+T onek1k [gacrs_val]": "SNP P+T, tissue genotype set [GACRS-only threshold]", "SNP P+T gtex [gacrs_val]": "SNP P+T, cell-type genotype set [GACRS-only threshold]"}
for name, lab in BASE.items():
    d = A.load(name).reset_index().rename(columns={"index": "sample_id"})
    preds.append(d[["sample_id", "eval_set", "score", "y_true"]].assign(model=lab, version="baseline"))
P = pd.read_csv(R / "v1_paper_pipeline/final_models/final_predictions.csv")
M = pd.read_csv(R / "v1_paper_pipeline/final_models/final_models.csv").set_index("model")
P = P[P.eval_set.isin(["GACRS test", "CAMP-only"])].assign(version=lambda d: d.model.map(M.version).map({1: "primary (V1)", 2: "GACRS-only (V2)"}))
P = pd.concat(preds + [P[["sample_id", "eval_set", "score", "y_true", "model", "version"]]], ignore_index=True)
P = P.join(ANC[["stratum"] + ADM + A.PCS], on="sample_id")
assert P.stratum.notna().all()


def auc(y, s): return roc_auc_score(y, s) if 0 < y.sum() < len(y) else np.nan


def fmt(a, lo, hi): return f"{a:.3f} ({lo:.3f}–{hi:.3f})"


rows, r2rows = [], []
for (ver, name), d in P.groupby(["version", "model"], sort=False):
    r = {"version": ver, "model": name}
    g = d[d.eval_set == "GACRS test"]; c = d[d.eval_set == "CAMP-only"]
    for lab, h in [("GACRS test: all", g)] + [(f"GACRS test: {st}", x) for st, x in g.groupby("stratum")] + [("CAMP: all", c), ("CAMP: EUR-majority", c[c.stratum == "EUR-major"])]:
        a, lo, hi = A.auc_ci(h.y_true, h.score); r[lab] = fmt(a, lo, hi); r[lab + " [AUC]"] = a
    rng = np.random.default_rng(SEED)
    # nested paired bootstrap within CAMP: resample individuals, recompute both AUROCs on the same resample
    yc, sc, eu = c.y_true.values, c.score.values, (c.stratum == "EUR-major").values
    dd = []
    for _ in range(B):
        i = rng.integers(0, len(c), len(c)); dd.append(auc(yc[i][eu[i]], sc[i][eu[i]]) - auc(yc[i], sc[i]))
    dd = np.array(dd); dd = dd[~np.isnan(dd)]
    r["ΔCAMP EUR-maj − all"] = r["CAMP: EUR-majority [AUC]"] - r["CAMP: all [AUC]"]
    r["ΔCAMP 95% CI"] = f"({np.percentile(dd, 2.5):.3f}, {np.percentile(dd, 97.5):.3f})"; r["ΔCAMP boot P"] = min(1, 2 * min((dd <= 0).mean(), (dd >= 0).mean()))
    # GACRS T3 − T1 (independent groups; bootstrap within each tertile)
    t1, t3 = g[g.stratum == "AMR T1 (lowest)"], g[g.stratum == "AMR T3 (highest)"]; dt = []
    for _ in range(B):
        a1 = t1.iloc[rng.integers(0, len(t1), len(t1))]; a3 = t3.iloc[rng.integers(0, len(t3), len(t3))]
        dt.append(auc(a3.y_true.values, a3.score.values) - auc(a1.y_true.values, a1.score.values))
    dt = np.array(dt); dt = dt[~np.isnan(dt)]
    r["ΔGACRS T3 − T1"] = r["GACRS test: AMR T3 (highest) [AUC]"] - r["GACRS test: AMR T1 (lowest) [AUC]"]
    r["ΔGACRS 95% CI"] = f"({np.percentile(dt, 2.5):.3f}, {np.percentile(dt, 97.5):.3f})"
    rows.append(r)
    # R² score ~ PCs (score on the model's own output scale, as in ancestry_diagnostics.py), bootstrap CI
    for es, h in [("GACRS test", g), ("CAMP-only", c)]:
        st = A.structure(h.rename(columns={"y_true": "asthma"})[["score", "asthma"] + A.PCS].reset_index(drop=True))
        X = np.c_[np.ones(len(h)), h[A.PCS].values]; y = h.score.values; bs = []
        for _ in range(500):
            i = rng.integers(0, len(h), len(h)); yy = y[i]; beta, *_ = np.linalg.lstsq(X[i], yy, rcond=None); bs.append(1 - (yy - X[i] @ beta).var() / yy.var())
        r2rows.append({"version": ver, "model": name, "eval_set": es, "n": len(h), "R2": st["R2_score~PCs_all"], "R2 95% CI (bootstrap)": f"({np.percentile(bs, 2.5):.3f}, {np.percentile(bs, 97.5):.3f})",
                       "F-test P": st["p_score~PCs_all"], "OR per SD unadj": st["OR_perSD_unadj"], "OR per SD PC-adj": st["OR_perSD_PCadj"], "LRT P score | PCs": st["LRT_p_score_given_PCs"]})
T = pd.DataFrame(rows); T.to_csv(H / "SuppTable_R15_stratified_auc.csv", index=False)
Q = pd.DataFrame(r2rows); Q.to_csv(H / "SuppTable_R15_structure_r2.csv", index=False)
with pd.option_context("display.width", 300, "display.max_colwidth", 50, "display.float_format", "{:.3g}".format):
    print(C.to_string(index=False)); print()
    show = ["version", "model", "GACRS test: all", "GACRS test: AMR T1 (lowest)", "GACRS test: AMR T2", "GACRS test: AMR T3 (highest)", "CAMP: all", "CAMP: EUR-majority",
            "ΔCAMP EUR-maj − all", "ΔCAMP 95% CI", "ΔCAMP boot P", "ΔGACRS T3 − T1", "ΔGACRS 95% CI"]
    print(T[show].to_string(index=False)); print()
    print(Q.to_string(index=False))
