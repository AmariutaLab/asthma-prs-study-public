#!/usr/bin/env python3
"""ORs and P values for the hyperparameter-scan rows of Tables S4/S5.

The scan (focus_tuning/tune_focus_perfeature.py; stacking_perfeature/stack_perfeature.py) stored AUROCs only.
For every feature x classifier family, the best setting shown in S4/S5 (same rule as build_s3_s7_data.py: among
settings passing GACRS test > 0.53 and CAMP-bal > 0.52 the highest CAMP-bal, else the highest CAMP-bal) is refit
exactly as in the scan (same data, splits, z-scoring, estimator, random_state) and scored with the formulas of the
fixed-classifier notebooks (09 meta_model cell 17):
  GACRS_OR       top vs bottom quartile of predicted risk, GACRS test
  GACRS_P        two-sided Welch t-test of predicted probabilities, controls vs cases, GACRS test
  CAMP_BAL_OR    mean OR across the 100 balanced CAMP-only iterations (seed = iteration)
The refit AUROCs are written alongside so they can be checked against the scan.

Usage: refit_scan_best.py <feature_index>      (FEATS index of the scan)
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import ast
import importlib.util
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from sklearn.base import clone
from sklearn.metrics import roc_auc_score
from sklearn.utils import resample

warnings.filterwarnings("ignore")
R = Path(REVISION_ROOT)
OUT = R / "supp_tables_rev/scan_refit"


def mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


T = mod("tune", R / "focus_tuning/tune_focus_perfeature.py")
STK = mod("stack", R / "v1_paper_pipeline/stacking_perfeature/stack_perfeature.py")


def or_q(y, p, q=0.25):
    hi, lo = np.quantile(p, 1 - q), np.quantile(p, q)
    t, b = y[p >= hi], y[p <= lo]; a_, b_, c_, d_ = t.sum(), len(t) - t.sum(), b.sum(), len(b) - b.sum()
    return np.inf if b_ == 0 or c_ == 0 else (a_ * d_) / (b_ * c_)


def best_settings(f, mv, genes):
    S = pd.read_csv(R / "focus_tuning/results_summary/all_settings.csv")
    S = pd.concat([S] + [pd.read_csv(x) for x in sorted((R / "v1_paper_pipeline/stacking_perfeature/results").glob("*.csv"))], ignore_index=True)
    a = S[(~S.null.astype(bool)) & (S.model != "k-nearest neighbours") & (S.feature == f) & (S.modality == mv) & (S.genes == genes)].copy()
    a["_pass"] = (a.GACRS_TEST_AUC > 0.53) & (a.CAMP_BAL_AUC > 0.52)
    return a.sort_values(["_pass", "CAMP_BAL_AUC", "params"], ascending=[False, False, True], kind="mergesort").drop_duplicates(["feature", "model"])


def main():
    i = int(sys.argv[1]); f, mv, ver = T.FEATS[i]
    genes = "FOCUS" if ver == "FOCUS" else f"FOCUS∩P+T {ver}"
    D = T.load(f, mv, ver)
    mu, sd = D["train"].Keep_Vector.mean(), D["train"].Keep_Vector.std()
    X = {k: ((v.Keep_Vector - mu) / sd).values.reshape(-1, 1) for k, v in D.items()}
    y = {k: v.asthma.values.astype(int) for k, v in D.items()}
    ca, ct = np.where(y["camp"] == 1)[0], np.where(y["camp"] == 0)[0]
    rows = []
    for r in best_settings(f, mv, genes).itertuples():
        m = STK.stacking() if r.model == "Stacking (LR+RF+GB)" else clone(T.MODELS[r.model][0]).set_params(**ast.literal_eval(r.params))
        m.fit(X["train"], y["train"])
        pr = {k: m.predict_proba(X[k])[:, 1] for k in ["val", "test", "camp"]}
        yt, pt = y["test"], pr["test"]
        aucs, ors = [], []
        for seed in range(100):
            idx = np.r_[resample(ca, n_samples=len(ct), random_state=seed, replace=False), ct]
            aucs.append(roc_auc_score(y["camp"][idx], pr["camp"][idx])); ors.append(or_q(y["camp"][idx], pr["camp"][idx]))
        rows.append({"feature": f, "modality": mv, "genes": genes, "model": r.model, "params": r.params,
                     "scan_VAL_AUC": r.VAL_AUC, "scan_GACRS_TEST_AUC": r.GACRS_TEST_AUC, "scan_CAMP_BAL_AUC": r.CAMP_BAL_AUC,
                     "VAL_AUC": roc_auc_score(y["val"], pr["val"]), "GACRS_TEST_AUC": roc_auc_score(yt, pt), "CAMP_BAL_AUC": float(np.mean(aucs)),
                     "GACRS_OR": or_q(yt, pt), "GACRS_P": ttest_ind(pt[yt == 0], pt[yt == 1], equal_var=False).pvalue,
                     "CAMP_BAL_OR": float(np.mean(ors)), "pred_sd_test": float(pt.std())})
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT / f"{i:03d}.csv", index=False)
    d = pd.DataFrame(rows); print(i, genes, f, len(d), "max |dAUC|", float((d[["VAL_AUC", "GACRS_TEST_AUC", "CAMP_BAL_AUC"]].values
                                                                       - d[["scan_VAL_AUC", "scan_GACRS_TEST_AUC", "scan_CAMP_BAL_AUC"]].values).__abs__().max()))


if __name__ == "__main__":
    main()
