#!/usr/bin/env python3
"""Single-feature FOCUS PTRS: wider set of tuned (mostly nonlinear) classifiers.

PTRS scores are unchanged (09_inputs_fixed/data/1, FOCUS P=1, bim-corrected). Same samples/splits as the
09 notebooks: GACRS val (n=364), GACRS test (n=364, identical IDs to every 09 notebook), GACRS train = rest;
CAMP-only (661) and the full external set (CAMP + reference samples, for the original consistency rule).
Inputs z-scored with GACRS-train mean/sd. EVERY hyper-parameter setting in each grid is kept: its 5-fold stratified CV AUC on GACRS train is recorded,
then it is fit on GACRS train and scored once on GACRS val, GACRS test, external full, CAMP-only,
CAMP-only Balanced (cases down-sampled to the number of controls, 100 resamples, seeds 0-99, as in the notebooks).

Usage: tune_focus_perfeature.py <feature_index> [null]      ('null' = PTRS shuffled within each cohort split)
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import GradientBoostingClassifier, HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import SplineTransformer
from sklearn.svm import SVC
from sklearn.utils import resample

warnings.filterwarnings("ignore")
R = Path(REVISION_ROOT)
OUT = R / "focus_tuning" / "results"
SEED = 42
FEATS = ([(f, "tissue", "FOCUS") for f in pd.read_csv(R / "09_eval/original/data/predictions/meta_model_tissue/individual_3way_results.csv").Feature.unique()]
         + [(f, "ct", "FOCUS") for f in pd.read_csv(R / "09_eval/original/data/predictions/meta_model_ct/individual_3way_results.csv").Feature.unique()])
# FOCUS ∩ TWAS-P+T (overlap) features, appended AFTER the 35 FOCUS ones so FOCUS indices 0-34 are unchanged
for _pv in ["5e-05", "5e-04", "0_005", "0_05"]:
    for _mv in ["tissue", "ct"]:
        FEATS += [(f, _mv, _pv) for f in pd.read_csv(R / f"overlap_focus_pt/eval/original/data/predictions/meta_model_{_mv}__pval-{_pv}/individual_3way_results.csv").Feature.unique()]
CV = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)

MODELS = {
    "Logistic regression": (LogisticRegression(solver="liblinear", max_iter=1000), {"C": [1.0]}),
    "Spline logistic": (make_pipeline(SplineTransformer(degree=3), LogisticRegression(solver="liblinear", max_iter=2000)),
                        {"splinetransformer__n_knots": [3, 4, 5, 6, 8], "logisticregression__C": [0.01, 0.1, 1.0, 10.0]}),
    "Random forest (wide)": (RandomForestClassifier(random_state=SEED, n_jobs=1),
                             {"n_estimators": [200, 500], "max_depth": [2, 3, 4, 6, None], "min_samples_leaf": [5, 10, 20, 50, 100]}),
    "Gradient boosting (wide)": (GradientBoostingClassifier(random_state=SEED),
                                 {"n_estimators": [50, 100, 200, 400], "learning_rate": [0.01, 0.05, 0.1], "max_depth": [1, 2, 3],
                                  "min_samples_leaf": [10, 20, 50], "subsample": [0.8, 1.0]}),
    "HistGradientBoosting": (HistGradientBoostingClassifier(random_state=SEED),
                             {"learning_rate": [0.02, 0.05, 0.1], "max_depth": [2, 3, None], "max_leaf_nodes": [4, 8, 16],
                              "l2_regularization": [0.0, 1.0, 10.0], "min_samples_leaf": [20, 50]}),
    "SVM (RBF)": (SVC(kernel="rbf", probability=True, random_state=SEED), {"C": [0.1, 1.0, 10.0], "gamma": [0.1, 0.5, 1.0, 2.0]}),
    "k-nearest neighbours": (KNeighborsClassifier(), {"n_neighbors": [25, 50, 100, 200, 300], "weights": ["uniform", "distance"]}),
}


def load(f, mv, ver):
    tag, camp = ("39", "camp_1k1k") if mv == "tissue" else ("17CT", "camp_gtex")
    b = R / "09_inputs_fixed/data/1" if ver == "FOCUS" else R / f"09_inputs_overlap/data/{ver}"
    rd = lambda s: pd.read_csv(b / f"ptrs_results-concat_{tag}_{s}/{f}_results.csv").set_index("Sample_ID")[["Keep_Vector", "asthma"]]
    val, tt, ext = rd("gacrs_val"), rd("gacrs_train_test"), rd(camp)
    p = pd.read_csv(R / "pre_rescore_snapshot/data/predictions/prscs_evaluation/prs_predictions.csv")
    test_ids = p[(p.method == "PRS-CS") & (p.config == "PRS only") & (p.eval_set == "GACRS Test")].sample_id
    test = tt.loc[test_ids]; train = tt.drop(test_ids)
    camp_only = ext[ext.index.str.startswith("CA")] if mv == "ct" else ext[~ext.index.str.match(r"^\d")]
    return {"train": train, "val": val, "test": test, "ext": ext, "camp": camp_only}


def bal(p, y):
    y = np.asarray(y); p = np.asarray(p); ca, ct = np.where(y == 1)[0], np.where(y == 0)[0]; a = []
    for seed in range(100):
        c = resample(ca, n_samples=len(ct), random_state=seed, replace=False); i = np.r_[c, ct]
        a.append(roc_auc_score(y[i], p[i]))
    return float(np.mean(a)), float(np.std(a))


def main():
    i = int(sys.argv[1]); null = len(sys.argv) > 2 and sys.argv[2] == "null"
    f, mv, ver = FEATS[i]
    genes = "FOCUS" if ver == "FOCUS" else f"FOCUS∩P+T {ver}"
    S = load(f, mv, ver)
    if null:  # break the PTRS-asthma link within every split (same procedure, no signal)
        rng = np.random.default_rng(1000 + i)
        for k in S: S[k] = S[k].assign(Keep_Vector=rng.permutation(S[k].Keep_Vector.values))
    mu, sd = S["train"].Keep_Vector.mean(), S["train"].Keep_Vector.std()
    X = {k: ((v.Keep_Vector - mu) / sd).values.reshape(-1, 1) for k, v in S.items()}
    y = {k: v.asthma.values.astype(int) for k, v in S.items()}
    rows = []
    from sklearn.base import clone
    for name, (est, grid) in MODELS.items():
        # inner 5-fold CV AUC for EVERY setting (GACRS train only), then each setting refit on train and scored once
        gs = GridSearchCV(est, grid or {}, cv=CV, scoring="roc_auc", n_jobs=4, refit=False).fit(X["train"], y["train"])
        for params, cvauc in zip(gs.cv_results_["params"], gs.cv_results_["mean_test_score"]):
            m = clone(est).set_params(**params).fit(X["train"], y["train"])
            pr = {k: m.predict_proba(X[k])[:, 1] for k in ["val", "test", "ext", "camp"]}
            b, bsd = bal(pr["camp"], y["camp"])
            rows.append({"feature": f, "modality": mv, "genes": genes, "model": name, "params": str(params), "null": null,
                         "INNER_CV_AUC": cvauc, "VAL_AUC": roc_auc_score(y["val"], pr["val"]),
                         "GACRS_TEST_AUC": roc_auc_score(y["test"], pr["test"]), "EXT_FULL_AUC": roc_auc_score(y["ext"], pr["ext"]),
                         "CAMP_ONLY_AUC": roc_auc_score(y["camp"], pr["camp"]), "CAMP_BAL_AUC": b, "CAMP_BAL_SD": bsd,
                         "n_train": len(y["train"]), "n_camp_controls": int((y["camp"] == 0).sum())})
        d = pd.DataFrame([r for r in rows if r["model"] == name])
        print(f"{genes:16s} {f:28s} {name:26s} settings={len(d):3d} | best cv={d.INNER_CV_AUC.max():.3f} | max test={d.GACRS_TEST_AUC.max():.3f} | max campbal={d.CAMP_BAL_AUC.max():.3f}", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    suffix = "" if ver == "FOCUS" else f"__ovl-{ver}"
    pd.DataFrame(rows).to_csv(OUT / f"{'null__' if null else ''}{mv}__{f}{suffix}.csv", index=False)


if __name__ == "__main__":
    main()
