#!/usr/bin/env python3
"""Per-feature stacking ensemble (code fix, item 2): the paper's STAR Methods list "a stacking ensemble with a
logistic-regression meta-learner" among the FOCUS per-feature classifiers, but no code ever fit one per feature.

Spec = the paper's Stacking-Fixed: base learners LR (C=0.1), RF (100 trees, depth 3, leaf 20), GB (50 trees,
depth 2, lr 0.05) -> 5-fold out-of-fold probabilities -> logistic-regression meta-learner (liblinear).
Same features, data, splits, z-scoring and metrics as focus_tuning/tune_focus_perfeature.py (imported from it),
so the rows join that candidate pool directly. Inner 5-fold CV AUC on GACRS train is recorded as for every setting.

Usage: stack_perfeature.py <feature_index>     (same FEATS index as the tuning scan: 0-34 FOCUS, 35+ overlap)
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import importlib.util
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier, StackingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import cross_val_score

warnings.filterwarnings("ignore")
R = Path(REVISION_ROOT)
spec = importlib.util.spec_from_file_location("tune", R / "focus_tuning/tune_focus_perfeature.py")
T = importlib.util.module_from_spec(spec); spec.loader.exec_module(T)
OUT = R / "v1_paper_pipeline/stacking_perfeature/results"


def stacking():
    return StackingClassifier(
        estimators=[("lr", LogisticRegression(C=0.1, solver="liblinear", max_iter=1000)),
                    ("rf", RandomForestClassifier(n_estimators=100, max_depth=3, min_samples_leaf=20, random_state=42)),
                    ("gb", GradientBoostingClassifier(n_estimators=50, max_depth=2, learning_rate=0.05, random_state=42))],
        final_estimator=LogisticRegression(solver="liblinear", max_iter=1000), cv=5)


def main():
    i = int(sys.argv[1]); f, mv, ver = T.FEATS[i]
    genes = "FOCUS" if ver == "FOCUS" else f"FOCUS∩P+T {ver}"
    S = T.load(f, mv, ver)
    mu, sd = S["train"].Keep_Vector.mean(), S["train"].Keep_Vector.std()
    X = {k: ((v.Keep_Vector - mu) / sd).values.reshape(-1, 1) for k, v in S.items()}
    y = {k: v.asthma.values.astype(int) for k, v in S.items()}
    cv = cross_val_score(stacking(), X["train"], y["train"], cv=T.CV, scoring="roc_auc").mean()
    m = stacking().fit(X["train"], y["train"])
    pr = {k: m.predict_proba(X[k])[:, 1] for k in ["val", "test", "ext", "camp"]}
    b, bsd = T.bal(pr["camp"], y["camp"])
    row = {"feature": f, "modality": mv, "genes": genes, "model": "Stacking (LR+RF+GB)",
           "params": "{'paper Stacking-Fixed': True}", "null": False, "INNER_CV_AUC": cv,
           "VAL_AUC": roc_auc_score(y["val"], pr["val"]), "GACRS_TEST_AUC": roc_auc_score(y["test"], pr["test"]),
           "EXT_FULL_AUC": roc_auc_score(y["ext"], pr["ext"]), "CAMP_ONLY_AUC": roc_auc_score(y["camp"], pr["camp"]),
           "CAMP_BAL_AUC": b, "CAMP_BAL_SD": bsd, "n_train": len(y["train"]), "n_camp_controls": int((y["camp"] == 0).sum())}
    OUT.mkdir(parents=True, exist_ok=True)
    suffix = "" if ver == "FOCUS" else f"__ovl-{ver}"
    pd.DataFrame([row]).to_csv(OUT / f"{mv}__{f}{suffix}.csv", index=False)
    print(f"{genes:16s} {f:28s} cv={cv:.3f} val={row['VAL_AUC']:.3f} test={row['GACRS_TEST_AUC']:.3f} campbal={b:.3f}")


if __name__ == "__main__":
    main()
