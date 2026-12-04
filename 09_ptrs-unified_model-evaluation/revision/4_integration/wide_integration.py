#!/usr/bin/env python3
"""Wider hyper-parameter scan for the unified PTRS, unified PTRS + PRS and cross-modal integration models, plus the
paper-style feature-count ablation (Supplementary Table S6), for the 4 public-code runs ({focus,overlap}_v{1,2}).

Every setting of every grid is fit on GACRS train (inner 5-fold stratified CV AUC on GACRS train recorded), then
scored ONCE on GACRS val, GACRS test and CAMP-only Balanced (64v64 x 100, same subsets as the notebooks).
Selection (done by summarize.py, never here): Version 1 = highest CAMP-only Bal AUC (paper rule); Version 2 = highest
GACRS val AUC. kNN excluded (exploits GACRS duplicate samples).

Inputs come from the notebook runs, so cohorts / splits / PRS settings are identical to them:
  unified  : runs/<run>/inputs PTRS of the version shortlist, z-scored with GACRS-train statistics
  uniprs   : [unified PTRS (OOF on train from the scan-selected unified setting), PRS z]  (needs `unified` done)
  cross    : [per-feature probabilities of the run's cross-modal pair (per_feature_oof.csv), PRS z]
  ablation : cross-modal pair + PRS + ONE other shortlist feature (its own selected per-feature classifier, OOF on
             train); integration model fixed at the pair's scan-selected setting; paired bootstrap delta vs the pair

Usage: wide_integration.py unified <run> <tissue|ct> | uniprs <run> <tissue|ct> <PRS-CS|PRS-CSx>
       | cross <run> <PRS-CS|PRS-CSx> | ablation <run> <PRS-CS|PRS-CSx>
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import ast
import itertools
import json
import re
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.base import clone
from sklearn.calibration import CalibratedClassifierCV
from sklearn.ensemble import (GradientBoostingClassifier, HistGradientBoostingClassifier, RandomForestClassifier,
                              StackingClassifier)
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GridSearchCV, StratifiedKFold, cross_val_predict, cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import SplineTransformer
from sklearn.svm import SVC, LinearSVC

warnings.filterwarnings("ignore")
H = Path(REVISION_ROOT + "/v1_paper_pipeline")
OUT = H / "wide_tuning/results"; OUT.mkdir(parents=True, exist_ok=True)
SEED = 42
CV = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
PREFIX = "03_prscs-prscsx-camp-gtex-onek1k-visualization"


def grid(d): return [dict(zip(d, v)) for v in itertools.product(*d.values())]


FAMILIES = {   # name: (estimator factory, list of settings)
    "Logistic L2": (lambda: LogisticRegression(penalty="l2", solver="liblinear", max_iter=2000),
                    grid({"C": [0.001, 0.01, 0.1, 1.0, 10.0, 100.0]})),
    "Logistic L1": (lambda: LogisticRegression(penalty="l1", solver="liblinear", max_iter=2000),
                    grid({"C": [0.01, 0.1, 1.0, 10.0]})),
    "Elastic Net": (lambda: LogisticRegression(penalty="elasticnet", solver="saga", max_iter=5000),
                    grid({"l1_ratio": [0.1, 0.3, 0.5, 0.7, 0.9], "C": [0.01, 0.1, 1.0, 10.0]})),
    "Spline logistic (additive)": (lambda: make_pipeline(SplineTransformer(degree=3), LogisticRegression(solver="liblinear", max_iter=3000)),
                                   grid({"splinetransformer__n_knots": [3, 5, 8], "logisticregression__C": [0.01, 0.1, 1.0, 10.0]})),
    "Random forest": (lambda: RandomForestClassifier(random_state=SEED, n_jobs=4),
                      grid({"n_estimators": [200, 500], "max_depth": [2, 3, 4, 6, None], "min_samples_leaf": [5, 10, 20, 50, 100],
                            "max_features": ["sqrt", 0.5, 1.0]})),
    "Gradient boosting": (lambda: GradientBoostingClassifier(random_state=SEED),
                          grid({"n_estimators": [50, 100, 200, 400], "learning_rate": [0.01, 0.05, 0.1], "max_depth": [1, 2, 3],
                                "min_samples_leaf": [10, 20, 50], "subsample": [0.8, 1.0]})),
    "HistGradientBoosting": (lambda: HistGradientBoostingClassifier(random_state=SEED),
                             grid({"learning_rate": [0.02, 0.05, 0.1], "max_depth": [2, 3, None], "max_leaf_nodes": [4, 8, 16],
                                   "l2_regularization": [0.0, 1.0, 10.0], "min_samples_leaf": [20, 50]})),
    "SVM (RBF)": (lambda: SVC(kernel="rbf", probability=True, random_state=SEED),
                  grid({"C": [0.1, 1.0, 10.0], "gamma": ["scale", 0.01, 0.1, 0.5, 1.0]})),
    "SVM (linear, Platt)": (lambda: CalibratedClassifierCV(LinearSVC(dual=False, random_state=SEED, max_iter=5000), method="sigmoid", cv=3),
                            grid({"estimator__C": [0.01, 0.1, 1.0]})),
    "Stacking (LR+RF+GB)": (lambda: StackingClassifier(
        estimators=[("lr", LogisticRegression(solver="liblinear", max_iter=1000)),
                    ("rf", RandomForestClassifier(n_estimators=100, min_samples_leaf=20, random_state=42)),
                    ("gb", GradientBoostingClassifier(n_estimators=50, max_depth=2, random_state=42))],
        final_estimator=LogisticRegression(solver="liblinear", max_iter=1000), cv=5),
        grid({"lr__C": [0.01, 0.1, 1.0], "rf__max_depth": [3, None], "gb__learning_rate": [0.05, 0.1], "final_estimator__C": [0.1, 1.0]})),
}


def make(family, params):
    return FAMILIES[family][0]().set_params(**params)


# ---------------------------------------------------------------- metrics (same CAMP-bal convention as the notebooks)
def bal(y, p, n=100):
    y = np.asarray(y); p = np.asarray(p); ca, ct = np.where(y == 1)[0], np.where(y == 0)[0]; a, o = [], []
    for s in range(n):
        idx = np.concatenate([np.random.RandomState(s).choice(ca, size=len(ct), replace=False), ct])
        a.append(roc_auc_score(y[idx], p[idx])); o.append(or_q(y[idx], p[idx]))
    return np.array(a), float(np.mean(o))


def or_q(y, p, q=0.25):
    hi, lo = np.quantile(p, 1 - q), np.quantile(p, q)
    t, b = y[p >= hi], y[p <= lo]; a_, b_, c_, d_ = t.sum(), len(t) - t.sum(), b.sum(), len(b) - b.sum()
    return np.inf if b_ == 0 or c_ == 0 else (a_ * d_) / (b_ * c_)


def score(model, D, label):
    cv = cross_val_score(model, D["Xtr"], D["ytr"], cv=CV, scoring="roc_auc").mean()
    m = clone(model).fit(D["Xtr"], D["ytr"])
    pr = {k: m.predict_proba(D[f"X{k}"])[:, 1] for k in ["va", "te", "ca"]}
    aucs, orb = bal(D["yca"], pr["ca"])
    return {**label, "INNER_CV_AUC": cv, "VAL_AUC": roc_auc_score(D["yva"], pr["va"]), "GACRS_TEST_AUC": roc_auc_score(D["yte"], pr["te"]),
            "CAMP_BAL_AUC": aucs.mean(), "CAMP_BAL_SD": aucs.std(), "CAMP_BAL_OR": orb}, aucs, m


def rank_add(D, label):
    rs = lambda X: sum(rankdata(X[:, j]) / len(X) for j in range(X.shape[1]))
    aucs, orb = bal(D["yca"], rs(D["Xca"]))
    return {**label, "INNER_CV_AUC": np.nan, "VAL_AUC": roc_auc_score(D["yva"], rs(D["Xva"])), "GACRS_TEST_AUC": roc_auc_score(D["yte"], rs(D["Xte"])),
            "CAMP_BAL_AUC": aucs.mean(), "CAMP_BAL_SD": aucs.std(), "CAMP_BAL_OR": orb}, aucs


def scan(D, label, out_csv):
    rows, t0 = [], time.time()
    rows.append(rank_add(D, {**label, "family": "Rank Addition", "params": "{}"})[0])
    for fam, (_, settings) in FAMILIES.items():
        for p in settings:
            rows.append(score(make(fam, p), D, {**label, "family": fam, "params": str(p)})[0])
        print(f"  {fam:28s} {len(settings):4d} settings  ({time.time() - t0:7.0f}s)", flush=True)
        pd.DataFrame(rows).to_csv(out_csv, index=False)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- data
def run_info(run):
    R = H / "runs" / run; v = int(run[-1])
    cm = json.load(open(R / "data/predictions/integrated_ptrs_prs_combined/selected_model.json"))
    return R, v, cm


def cohorts(R):
    """Cohort membership/labels exactly as in the cross-modal notebook run."""
    o = pd.read_csv(R / "data/predictions/integrated_ptrs_prs_combined/per_feature_oof.csv")
    f0 = o.feature.iloc[0]; o = o[o.feature == f0]
    return {c: o[o.cohort == c].set_index("sample_id").y_true for c in ["GACRS_train_OOF", "GACRS_val", "GACRS_test", "CAMP_only"]}


def prs(R, cm, label, camp_source):
    """z-scored PRS with the run's settings; GACRS-train statistics."""
    files = R / "inputs/files"
    if label == "PRS-CS":
        g = pd.read_csv(files / f"{PREFIX}_prscs-gacrs-only-data-melt-admixture.csv"); phi = [c for c in g.columns if "ϕ" in c][0]
        c = pd.read_csv(files / f"{PREFIX}_prscs_{camp_source}-data-melt-admixture.csv")
        sel = lambda d: d[d[phi] == cm["prscs_phi"]]
    else:
        g = pd.read_csv(files / f"{PREFIX}_prscsx_gacrs-only-data-melt-admixture.csv"); phi = [c for c in g.columns if "ϕ" in c][0]
        c = pd.read_csv(files / f"{PREFIX}_prscsx_{camp_source}-data-melt-admixture.csv")
        sel = lambda d: d[(d[phi] == cm["prscsx_phi"]) & (d.LDREF == cm["prscsx_ldref"])]
    if "Population" in c: c = c[c.Population == "CAMP"]
    g = sel(g).set_index("IID").PRS; c = sel(c).set_index("IID").PRS
    return g, c


def ptrs_matrix(R, mv, feats):
    t, ext = ("39", "camp_1k1k") if mv == "tissue" else ("17CT", "camp_gtex")
    base = R / "inputs/combine/data/1"
    rd = lambda sp: pd.concat({f: pd.read_csv(base / f"ptrs_results-concat_{t}_{sp}/{f}_results.csv").set_index("Sample_ID").Keep_Vector
                                for f in feats}, axis=1)
    return rd("gacrs_train_test"), rd("gacrs_val"), rd(ext)


def mk(D_parts, cols):
    return {f"X{k}": v[cols].values for k, v in D_parts.items() if not k.startswith("y")} | {k: v for k, v in D_parts.items() if k.startswith("y")}


def unified_data(run, mv):
    R, v, cm = run_info(run); C = cohorts(R)
    sl = pd.read_csv(R / f"data/predictions/meta_model_{mv}/shortlist.csv"); feats = sorted(sl.Feature)
    tt, va, ca = ptrs_matrix(R, mv, feats)
    tr = tt.loc[C["GACRS_train_OOF"].index]; mu, sd = tr.mean(), tr.std()
    z = lambda X: (X - mu) / sd
    camp_ids = [i for i in C["CAMP_only"].index if i in ca.index]
    D = {"Xtr": z(tr).values, "ytr": C["GACRS_train_OOF"].values,
         "Xte": z(tt.loc[C["GACRS_test"].index]).values, "yte": C["GACRS_test"].values,
         "Xva": z(va.loc[C["GACRS_val"].index]).values, "yva": C["GACRS_val"].values,
         "Xca": z(ca.loc[camp_ids]).values, "yca": C["CAMP_only"].loc[camp_ids].values}
    ids = {"tr": C["GACRS_train_OOF"].index, "te": C["GACRS_test"].index, "va": C["GACRS_val"].index, "ca": pd.Index(camp_ids)}
    return D, ids, feats, v


def add_prs(feat_frames, y, R, cm, label, camp_source):
    """feat_frames: {cohort: DataFrame of input columns}; returns D with PRS z appended (inner join, as notebooks)."""
    g, c = prs(R, cm, label, camp_source)
    tr_ids = [i for i in feat_frames["tr"].index if i in g.index]; m, s = g.loc[tr_ids].mean(), g.loc[tr_ids].std()
    D, ids = {}, {}
    for k, X in feat_frames.items():
        src = c if k == "ca" else g
        keep = [i for i in X.index if i in src.index]
        Xk = X.loc[keep].copy(); Xk["PRS_z"] = ((src.loc[keep] - m) / s).values
        D[f"X{k}"] = Xk.values; D[f"y{k}"] = y[k].loc[keep].values; ids[k] = keep
    return D, ids


def add_pt(feat_frames, y, v, panel):
    """Append the z-scored genome-wide SNP P+T score (R1.2; threshold = the version's selected threshold on this
    genotype panel: Version 1 -> highest CAMP-only Bal, Version 2 -> highest GACRS val). GACRS-train statistics."""
    PT = H.parent / "prs_snp_pt_ptrspanel"
    thr = json.load(open(PT / "evaluation_v2/selected_thresholds.json"))[f"{panel}|{'original' if v == 1 else 'gacrs_val'}"]
    g = pd.read_csv(PT / panel / "pt_scores_gacrs.tsv", sep="\t", index_col=0)[thr]
    c = pd.read_csv(PT / panel / "pt_scores_camp.tsv", sep="\t", index_col=0)[thr]
    tr = feat_frames["tr"].index; m, s = g.loc[tr].mean(), g.loc[tr].std()
    D, ids = {}, {}
    for k, X in feat_frames.items():
        src = c if k == "ca" else g
        assert X.index.isin(src.index).all(), f"P+T score missing for {k}"
        Xk = X.copy(); Xk["PT_z"] = ((src.loc[X.index] - m) / s).values
        D[f"X{k}"] = Xk.values; D[f"y{k}"] = y[k].loc[X.index].values; ids[k] = list(X.index)
    return D, ids, thr


def no_prs(feat_frames, y):
    D = {f"X{k}": X.values for k, X in feat_frames.items()} | {f"y{k}": y[k].loc[X.index].values for k, X in feat_frames.items()}
    return D, {k: list(X.index) for k, X in feat_frames.items()}



def select(df, v):
    key = "CAMP_BAL_AUC" if v == 1 else "VAL_AUC"
    d = df.dropna(subset=[key]).assign(_p=df.params.astype(str))
    return d.sort_values([key, "family", "_p"], ascending=[False, True, True], kind="mergesort").iloc[0]


# ---------------------------------------------------------------- per-feature classifier (for ablation candidates)
def per_feature_estimator(model, params):
    p = ast.literal_eval(params) if isinstance(params, str) and params.strip().startswith("{") else {}
    if model == "RF (GridSearch)":
        return GridSearchCV(RandomForestClassifier(random_state=SEED), {"n_estimators": [50, 100, 200], "max_depth": [2, 3, 5, None],
                            "min_samples_leaf": [10, 20, 50], "max_features": [1, "sqrt", "log2"]}, cv=CV, scoring="roc_auc", n_jobs=4)
    if model == "Gradient Boosting":
        return GradientBoostingClassifier(n_estimators=100, max_depth=2, learning_rate=0.05, min_samples_leaf=20, subsample=0.8, random_state=SEED)
    if model.startswith("Ridge") or model.startswith("Lasso"):
        return LogisticRegression(penalty="l1" if model.startswith("Lasso") else "l2", C=float(re.search(r"C=([0-9.]+)", model).group(1)),
                                  solver="liblinear", max_iter=1000)
    if model == "Elastic Net":
        return LogisticRegressionCV(penalty="elasticnet", solver="saga", l1_ratios=[0.1, 0.3, 0.5, 0.7, 0.9], Cs=[0.001, 0.01, 0.1, 1.0],
                                    cv=5, max_iter=2000, random_state=42)
    if model == "Logistic regression": return LogisticRegression(solver="liblinear", max_iter=1000).set_params(**p)
    if model == "Spline logistic":
        return make_pipeline(SplineTransformer(degree=3), LogisticRegression(solver="liblinear", max_iter=2000)).set_params(**p)
    if model == "Random forest (wide)": return RandomForestClassifier(random_state=42, n_jobs=1).set_params(**p)
    if model == "Gradient boosting (wide)": return GradientBoostingClassifier(random_state=42).set_params(**p)
    if model == "HistGradientBoosting": return HistGradientBoostingClassifier(random_state=42).set_params(**p)
    if model == "SVM (RBF)": return SVC(kernel="rbf", probability=True, random_state=42).set_params(**p)
    if model == "Stacking (LR+RF+GB)":
        return StackingClassifier(estimators=[("lr", LogisticRegression(C=0.1, solver="liblinear", max_iter=1000)),
                                              ("rf", RandomForestClassifier(n_estimators=100, max_depth=3, min_samples_leaf=20, random_state=42)),
                                              ("gb", GradientBoostingClassifier(n_estimators=50, max_depth=2, learning_rate=0.05, random_state=42))],
                                  final_estimator=LogisticRegression(solver="liblinear", max_iter=1000), cv=5)
    raise ValueError(model)


def per_feature_probs(R, row, mv, C):
    """Per-feature probability of one shortlist feature, as the cross-modal notebook builds it (OOF on train)."""
    tt, va, ca = ptrs_matrix(R, mv, [row.Feature]); f = row.Feature
    tr = tt.loc[C["GACRS_train_OOF"].index, f]; m, s = tr.mean(), tr.std(); z = lambda x: ((x - m) / s).values.reshape(-1, 1)
    est = per_feature_estimator(row.Model, row.Params)
    if isinstance(est, GridSearchCV): est = est.fit(z(tr), C["GACRS_train_OOF"].values).best_estimator_
    oof = cross_val_predict(est, z(tr), C["GACRS_train_OOF"].values, cv=CV, method="predict_proba")[:, 1]
    est.fit(z(tr), C["GACRS_train_OOF"].values)
    camp_ids = [i for i in C["CAMP_only"].index if i in ca.index]
    return {"tr": pd.Series(oof, index=tr.index), "te": pd.Series(est.predict_proba(z(tt.loc[C["GACRS_test"].index, f]))[:, 1], index=C["GACRS_test"].index),
            "va": pd.Series(est.predict_proba(z(va.loc[C["GACRS_val"].index, f]))[:, 1], index=C["GACRS_val"].index),
            "ca": pd.Series(est.predict_proba(z(ca.loc[camp_ids, f]))[:, 1], index=camp_ids)}


def cross_frames(R):
    o = pd.read_csv(R / "data/predictions/integrated_ptrs_prs_combined/per_feature_oof.csv")
    w = o.pivot_table(index=["cohort", "sample_id"], columns="feature", values="score")
    key = {"tr": "GACRS_train_OOF", "te": "GACRS_test", "va": "GACRS_val", "ca": "CAMP_only"}
    frames = {k: w.loc[c].dropna() for k, c in key.items()}
    C = cohorts(R); y = {k: C[c] for k, c in key.items()}
    return frames, y, C


CAMP_SRC_CROSS = "camp-gtex"    # cross-modal notebook: first existing CAMP candidate (camp-gtex melt)
CAMP_SRC_UNI = "camp-1k1k"      # unimodal notebook: camp-1k1k melt filtered to Population == CAMP


def main():
    mode, run = sys.argv[1], sys.argv[2]; R, v, cm = run_info(run)
    if mode == "unified":
        mv = sys.argv[3]; D, ids, feats, _ = unified_data(run, mv)
        print(f"[{run}] unified {mv}: {len(feats)} features; train {len(D['ytr'])} val {len(D['yva'])} test {len(D['yte'])} CAMP {len(D['yca'])}")
        scan(D, {"run": run, "version": v, "stage": "unified", "modality": mv, "prs": "", "n_features": len(feats)},
             OUT / f"unified__{run}__{mv}.csv")
    elif mode == "uniprs":
        mv, lab = sys.argv[3], sys.argv[4]
        D, ids, feats, _ = unified_data(run, mv)
        u = select(pd.read_csv(OUT / f"unified__{run}__{mv}.csv"), v)
        print(f"[{run}] unified {mv} scan-selected: {u.family} {u.params}")
        if u.family == "Rank Addition":
            rs = lambda X: sum(rankdata(X[:, j]) / len(X) for j in range(X.shape[1]))
            up = {k: rs(D[f"X{k}"]) for k in ["tr", "te", "va", "ca"]}
        else:
            m = make(u.family, ast.literal_eval(u.params))
            up = {"tr": cross_val_predict(m, D["Xtr"], D["ytr"], cv=CV, method="predict_proba")[:, 1]}
            m.fit(D["Xtr"], D["ytr"]); up |= {k: m.predict_proba(D[f"X{k}"])[:, 1] for k in ["te", "va", "ca"]}
        frames = {k: pd.DataFrame({"unified_PTRS": up[k]}, index=ids[k]) for k in up}
        y = {k: pd.Series(D[f"y{k}"], index=ids[k]) for k in up}
        D2, _ = add_prs(frames, y, R, cm, lab, CAMP_SRC_UNI)
        scan(D2, {"run": run, "version": v, "stage": "unified+PRS", "modality": mv, "prs": lab, "n_features": 2,
                  "unified_setting": f"{u.family} {u.params}"}, OUT / f"uniprs__{run}__{mv}__{lab}.csv")
    elif mode == "cross":
        lab = sys.argv[3]; frames, y, _ = cross_frames(R)
        D, _ = add_prs(frames, y, R, cm, lab, CAMP_SRC_CROSS)
        pair = " + ".join(cm["features"])
        print(f"[{run}] cross-modal {pair} + {lab}: train {len(D['ytr'])} val {len(D['yva'])} test {len(D['yte'])} CAMP {len(D['yca'])}")
        scan(D, {"run": run, "version": v, "stage": "cross-modal", "modality": "tissue+ct", "prs": lab, "n_features": 3, "pair": pair},
             OUT / f"cross__{run}__{lab}.csv")
    elif mode == "cross_noprs":     # R1.3 incremental value: the cross-modal PTRS pair WITHOUT any variant-level score
        frames, y, _ = cross_frames(R); D, _ = no_prs(frames, y); pair = " + ".join(cm["features"])
        print(f"[{run}] cross-modal pair only ({pair}): train {len(D['ytr'])} val {len(D['yva'])} test {len(D['yte'])} CAMP {len(D['yca'])}")
        scan(D, {"run": run, "version": v, "stage": "cross-modal PTRS only", "modality": "tissue+ct", "prs": "none", "n_features": 2, "pair": pair},
             OUT / f"cross_noprs__{run}.csv")
    elif mode == "cross_pt":        # R1.3 incremental value: the cross-modal PTRS pair + genome-wide SNP P+T
        panel = sys.argv[3]; frames, y, _ = cross_frames(R); D, _, thr = add_pt(frames, y, v, panel); pair = " + ".join(cm["features"])
        print(f"[{run}] cross-modal pair ({pair}) + SNP P+T [{panel}, {thr}]: train {len(D['ytr'])} val {len(D['yva'])} test {len(D['yte'])} CAMP {len(D['yca'])}")
        scan(D, {"run": run, "version": v, "stage": "cross-modal + SNP P+T", "modality": "tissue+ct", "prs": f"SNP P+T ({panel}, {thr})", "n_features": 3, "pair": pair},
             OUT / f"cross_pt__{run}__{panel}.csv")
    elif mode == "ablation":
        lab = sys.argv[3]; frames, y, C = cross_frames(R)
        sel = select(pd.read_csv(OUT / f"cross__{run}__{lab}.csv"), v)
        D0, ids0 = add_prs(frames, y, R, cm, lab, CAMP_SRC_CROSS)
        fit = (lambda D, lb: rank_add(D, lb)) if sel.family == "Rank Addition" else \
              (lambda D, lb: score(make(sel.family, ast.literal_eval(sel.params)), D, lb)[:2])
        lab0 = {"run": run, "version": v, "prs": lab, "integration": f"{sel.family} {sel.params}"}
        base, base_aucs = fit(D0, {**lab0, "third_feature": "(pair only)", "modality": ""})
        rows = [base]
        for mv in ["tissue", "ct"]:
            sl = pd.read_csv(R / f"data/predictions/meta_model_{mv}/shortlist.csv")
            for r in sl[~sl.Feature.isin(cm["features"])].itertuples():
                pf = per_feature_probs(R, r, mv, C)
                fr = {k: frames[k].join(pf[k].rename(r.Feature), how="inner") for k in frames}
                D, _ = add_prs(fr, y, R, cm, lab, CAMP_SRC_CROSS)
                assert len(D["yca"]) == len(D0["yca"]), "CAMP set changed"
                res, aucs = fit(D, {**lab0, "third_feature": r.Feature, "modality": mv})
                d = aucs - base_aucs
                res |= {"dCAMP_BAL": d.mean(), "dCAMP_BAL_lo": np.percentile(d, 2.5), "dCAMP_BAL_hi": np.percentile(d, 97.5),
                        "frac_iter_improved": float((d > 0).mean()), "dVAL": res["VAL_AUC"] - base["VAL_AUC"],
                        "dTEST": res["GACRS_TEST_AUC"] - base["GACRS_TEST_AUC"],
                        "feature_model": f"{r.Model} {r.Params if isinstance(r.Params, str) else ''}".strip(), "threshold": r.Threshold}
                rows.append(res); print(f"  + {r.Feature:28s} dCAMPbal {d.mean():+.4f}  dVAL {res['dVAL']:+.4f}", flush=True)
                pd.DataFrame(rows).to_csv(OUT / f"ablation__{run}__{lab}.csv", index=False)
    print("done")


if __name__ == "__main__":
    main()
