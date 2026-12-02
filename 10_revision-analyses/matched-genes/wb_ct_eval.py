#!/usr/bin/env python3
"""Revision round 2, comment 2: GTEx whole blood vs EACH OneK1K cell type on identical gene lists (build_wb_ct.py).
Per pair and gene set (WBCT = all QC-matched genes, WBCTF = matched genes in either FOCUS credible set):
(i) expression prediction, (ii) TWAS statistics, (iii) FOCUS PIPs, (iv) PTRS discrimination with the same fixed
procedure as wb_em_eval.py (logistic regression on the z-scored PTRS, fit on GACRS train; no model selection).
Both PTRS of a pair are evaluated on the same samples, so the AUC differences are paired."""
import collections, glob, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
import ptrs_helpers as E

H = Path(__file__).resolve().parent
M = pd.read_csv(H / "wb_ct_gene_stats.csv"); C = pd.read_csv(H / "wb_ct_gene_counts.csv").set_index("cell_type")
SETS = {"WBCT": "all QC-matched genes", "WBCTF": "matched genes in either FOCUS credible set"}


def n_scored(core, cohort, tag):
    """genes actually scored per context, summed over chromosomes, from the stage-1 logs"""
    n = collections.Counter()
    for f in glob.glob(str(H / f"logs/core_{core}_{cohort}_{tag}_chr*.log")):
        cur = None
        for l in open(f, errors="ignore"):
            m = re.search(r">>>>> Evaluating (\S+)", l); cur = m.group(1) if m else cur
            m = re.search(r"Number of significant genes retained: (\d+)", l)
            if m and cur: n[cur] += int(m.group(1))
    return n


def fit(S, idx):
    mu, sd = S["train"].Keep_Vector.mean(), S["train"].Keep_Vector.std()
    X = {k: ((S[k].loc[idx[k]].Keep_Vector - mu) / sd).values.reshape(-1, 1) for k in idx}
    y = {k: S[k].loc[idx[k]].asthma.values.astype(int) for k in idx}
    m = LogisticRegression(solver="liblinear", max_iter=1000).fit(X["train"], y["train"])
    return y, {k: m.predict_proba(X[k])[:, 1] for k in ["val", "test", "camp"]}


desc, auc, paired = [], [], []
for ct in C.index:
    s = M[M.cell_type == ct]; sig = (s.P_WB < 0.05) | (s.P_CT < 0.05); both = s.pip_WB.notna() & s.pip_CT.notna()
    desc.append({"cell_type": ct, **C.loc[ct].to_dict(),
                 "median_cvR2_WB": s.cvR2_WB.median(), "median_cvR2_CT": s.cvR2_CT.median(), "rho_cvR2": stats.spearmanr(s.cvR2_WB, s.cvR2_CT)[0],
                 "frac_cvR2_higher_CT": (s.cvR2_CT > s.cvR2_WB).mean(), "wilcoxon_P_cvR2": stats.wilcoxon(s.cvR2_WB, s.cvR2_CT).pvalue,
                 "n_TWAS_p05_WB": int((s.P_WB < 0.05).sum()), "n_TWAS_p05_CT": int((s.P_CT < 0.05).sum()), "n_TWAS_p05_both": int(((s.P_WB < 0.05) & (s.P_CT < 0.05)).sum()),
                 "r_Z": stats.pearsonr(s.Z_WB, s.Z_CT)[0], "rho_Z": stats.spearmanr(s.Z_WB, s.Z_CT)[0],
                 "sign_concordance_sig_either": float((np.sign(s.Z_WB[sig]) == np.sign(s.Z_CT[sig])).mean()),
                 "rho_PIP_both": stats.spearmanr(s.pip_WB[both], s.pip_CT[both])[0] if both.sum() >= 5 else np.nan})
    for tag0, label in SETS.items():
        tag = f"{tag0}_{ct}"; ng = int(C.loc[ct, "n_matched" if tag0 == "WBCT" else "n_focus_either"])
        for core, cohort, ctx in [("v4", "gacrs_1kg", "Whole_Blood"), ("v4", "camp_1k1k", "Whole_Blood"), ("v5", "gacrs_1kg", ct), ("v5", "camp_gtex", ct)]:
            got = n_scored(core, cohort, tag)[ctx]
            assert got == ng, (tag, core, cohort, got, ng)
        Sw, Sc = E.load(tag, "tissue", "Whole_Blood"), E.load(tag, "ct", ct)
        idx = {k: Sw[k].index.intersection(Sc[k].index).sort_values() for k in ["train", "val", "test", "camp"]}
        res = {}
        for kind, S in [("whole blood", Sw), (ct, Sc)]:
            y, p = fit(S, idx); t, tlo, thi = E.delong_ci(y["test"], p["test"]); c, clo, chi = E.delong_ci(y["camp"], p["camp"]); bb = E.bal(y["camp"], p["camp"])
            auc.append({"cell_type": ct, "gene_set": label, "context": kind, "n_genes": ng, "n_test": len(y["test"]), "n_camp": len(y["camp"]),
                        "VAL": roc_auc_score(y["val"], p["val"]), "TEST": t, "TEST_lo": tlo, "TEST_hi": thi,
                        "CAMP": c, "CAMP_lo": clo, "CAMP_hi": chi, "CAMP_BAL": bb.mean(), "CAMP_BAL_SD": bb.std()})
            res[kind] = (y, p, bb)
        (y1, pa, b1), (y2, pb, b2) = res["whole blood"], res[ct]
        assert (y1["test"] == y2["test"]).all() and (y1["camp"] == y2["camp"]).all()
        rng = np.random.RandomState(0); bs = []
        for _ in range(2000):
            i = rng.randint(0, len(y1["test"]), len(y1["test"]))
            if len(set(y1["test"][i])) == 2: bs.append(roc_auc_score(y1["test"][i], pb["test"][i]) - roc_auc_score(y1["test"][i], pa["test"][i]))
        d = b2 - b1   # same balanced resamples (seeded per draw, identical labels/order)
        paired.append({"cell_type": ct, "gene_set": label, "n_genes": ng,
                       "dTEST_CT_minus_WB": auc[-1]["TEST"] - auc[-2]["TEST"], "dTEST_lo": np.percentile(bs, 2.5), "dTEST_hi": np.percentile(bs, 97.5),
                       "dCAMP_BAL_CT_minus_WB": d.mean(), "dCAMP_BAL_lo": np.percentile(d, 2.5), "dCAMP_BAL_hi": np.percentile(d, 97.5),
                       "r_PTRS_GACRS_test": float(np.corrcoef(Sw["test"].loc[idx["test"]].Keep_Vector, Sc["test"].loc[idx["test"]].Keep_Vector)[0, 1]),
                       "r_PTRS_CAMP": float(np.corrcoef(Sw["camp"].loc[idx["camp"]].Keep_Vector, Sc["camp"].loc[idx["camp"]].Keep_Vector)[0, 1])})

D, A, P = pd.DataFrame(desc), pd.DataFrame(auc), pd.DataFrame(paired)
P["CT_better_TEST"] = P.dTEST_lo > 0; P["WB_better_TEST"] = P.dTEST_hi < 0
P["CT_better_CAMP_BAL"] = P.dCAMP_BAL_lo > 0; P["WB_better_CAMP_BAL"] = P.dCAMP_BAL_hi < 0
D.to_csv(H / "wb_ct_descriptive.csv", index=False); A.to_csv(H / "wb_ct_ptrs_auc.csv", index=False); P.to_csv(H / "wb_ct_paired.csv", index=False)
with pd.option_context("display.width", 250, "display.max_columns", 40, "display.float_format", "{:.3f}".format):
    print(D.to_string(index=False)); print(); print(A.to_string(index=False)); print(); print(P.to_string(index=False))
    print(); print(P.groupby("gene_set")[["CT_better_TEST", "WB_better_TEST", "CT_better_CAMP_BAL", "WB_better_CAMP_BAL"]].sum())
