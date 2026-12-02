"""Shared helpers for the R1.1 matched-gene PTRS evaluation (sample splits, DeLong CI, CAMP-Balanced resampling,
PTRS table loader)."""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

R = Path(REVISION_ROOT); H = R / "matched_genes"; P = H / "ptrs/data"
pr = pd.read_csv(R / "pre_rescore_snapshot/data/predictions/prscs_evaluation/prs_predictions.csv")
TEST = pr[(pr.method == "PRS-CS") & (pr.config == "PRS only") & (pr.eval_set == "GACRS Test")].sample_id


def delong_ci(y, s):
    y = np.asarray(y); s = np.asarray(s, float); pos, neg = s[y == 1], s[y == 0]; m, n = len(pos), len(neg)
    allr = stats.rankdata(np.r_[pos, neg]); rp = stats.rankdata(pos); rn = stats.rankdata(neg)
    auc = (allr[:m].sum() - m * (m + 1) / 2) / (m * n)
    v = np.var((allr[:m] - rp) / n, ddof=1) / m + np.var(1 - (allr[m:] - rn) / m, ddof=1) / n
    return auc, auc - 1.96 * np.sqrt(v), auc + 1.96 * np.sqrt(v)


def bal(y, p, n=100):
    y = np.asarray(y); p = np.asarray(p); ca, ct = np.where(y == 1)[0], np.where(y == 0)[0]; a = []
    for s in range(n):
        i = np.r_[np.random.RandomState(s).choice(ca, size=len(ct), replace=False), ct]; a.append(roc_auc_score(y[i], p[i]))
    return np.array(a)


def load(tag, mod, feat):
    t, camp = ("39", "camp_1k1k") if mod == "tissue" else ("17CT", "camp_gtex")
    rd = lambda sp: pd.read_csv(P / tag / f"ptrs_results-concat_{t}_{sp}" / f"{feat}_results.csv").set_index("Sample_ID")[["Keep_Vector", "asthma"]]
    tt, va, ex = rd("gacrs_train_test"), rd("gacrs_val"), rd(camp)
    co = ex[ex.index.str.startswith("CA")] if mod == "ct" else ex[~ex.index.str.match(r"^\d")]
    return {"train": tt.drop(TEST), "test": tt.loc[TEST], "val": va, "camp": co.sort_index()}
