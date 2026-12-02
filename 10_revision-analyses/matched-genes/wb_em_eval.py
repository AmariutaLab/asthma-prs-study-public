#!/usr/bin/env python3
"""R1.1 simpler matched-gene comparison: GTEx whole blood vs GTEx esophagus mucosa on ONE identical gene list.
(i) expression prediction, (ii) TWAS statistics, (iii) FOCUS PIPs, (iv) PTRS discrimination (fixed logistic regression
on the z-scored PTRS, fit on GACRS train; no model selection)."""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import collections, glob, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
import ptrs_helpers as E

H = Path(__file__).resolve().parent; Z = Path(PROJECT_ROOT + "/zenodo_upload")
M = pd.read_csv(H / "wb_em_gene_stats.csv"); n_genes = M.gene.nunique()
# check: both tissues scored exactly the listed genes, in both cohorts
for cohort in ["gacrs_1kg", "camp_1k1k"]:
    n = collections.Counter()
    for f in glob.glob(str(H / f"logs/core_v4_{cohort}_WB_EM_chr*.log")):
        cur = None
        for l in open(f, errors="ignore"):
            m = re.search(r">>>>> Evaluating (\S+)", l); cur = m.group(1) if m else cur
            m = re.search(r"Number of significant genes retained: (\d+)", l)
            if m and cur: n[cur] += int(m.group(1))
    assert n["Whole_Blood"] == n["Esophagus_Mucosa"] == n_genes, (cohort, dict(n), n_genes)
print(f"gene-count check OK: {n_genes} genes scored in both tissues, both cohorts")

W = M.pivot(index="gene", columns="context"); wb, em = "Whole_Blood", "Esophagus_Mucosa"
z1, z2, p1, p2 = W[("TWAS.Z", wb)], W[("TWAS.Z", em)], W[("TWAS.P", wb)], W[("TWAS.P", em)]
sig = (p1 < 0.05) | (p2 < 0.05)
out = {"n_genes": n_genes, "median_cvR2_WB": W[("MODELCV.R2", wb)].median(), "median_cvR2_EM": W[("MODELCV.R2", em)].median(),
       "rho_cvR2": stats.spearmanr(W[("MODELCV.R2", wb)], W[("MODELCV.R2", em)])[0],
       "median_h2_WB": W[("HSQ", wb)].median(), "median_h2_EM": W[("HSQ", em)].median(),
       "n_TWAS_p05_WB": int((p1 < 0.05).sum()), "n_TWAS_p05_EM": int((p2 < 0.05).sum()), "n_TWAS_p05_both": int(((p1 < 0.05) & (p2 < 0.05)).sum()),
       "r_Z": stats.pearsonr(z1, z2)[0], "rho_Z": stats.spearmanr(z1, z2)[0], "sign_concordance_sig_either": float((np.sign(z1[sig]) == np.sign(z2[sig])).mean())}
fg = pd.read_csv(Z / "focus_credset_gene_tissue_gtex_39.tsv", sep="\t"); fg["ensg"] = fg.ens_gene_id.str.extract(r"^(ENSG\d+)")[0]
fg = fg.sort_values("pips_pop1", ascending=False).drop_duplicates(["ensg", "tissues"]); pip = fg.set_index(["tissues", "ensg"]).pips_pop1
e = W[("ensg", wb)]; a = np.array([pip.get(("whole_blood", x), np.nan) for x in e], float); b = np.array([pip.get(("esophagus_mucosa", x), np.nan) for x in e], float)
both = np.isfinite(a) & np.isfinite(b)
out |= {"n_credset_WB": int(np.isfinite(a).sum()), "n_credset_EM": int(np.isfinite(b).sum()), "n_credset_both": int(both.sum()),
        "n_PIP_ge_0.1_WB": int((a >= 0.1).sum()), "n_PIP_ge_0.1_EM": int((b >= 0.1).sum()), "rho_PIP_both": stats.spearmanr(a[both], b[both])[0] if both.sum() >= 5 else np.nan}

P = {}
rows = []
for kind, feat in [("whole blood", wb), ("esophagus mucosa", em)]:
    S = E.load("WB_EM", "tissue", feat); mu, sd = S["train"].Keep_Vector.mean(), S["train"].Keep_Vector.std()
    X = {k: ((v.Keep_Vector - mu) / sd).values.reshape(-1, 1) for k, v in S.items()}; y = {k: v.asthma.values.astype(int) for k, v in S.items()}
    m = LogisticRegression(solver="liblinear", max_iter=1000).fit(X["train"], y["train"]); p = {k: m.predict_proba(X[k])[:, 1] for k in ["val", "test", "camp"]}
    t, tlo, thi = E.delong_ci(y["test"], p["test"]); c, clo, chi = E.delong_ci(y["camp"], p["camp"]); bb = E.bal(y["camp"], p["camp"])
    rows.append({"context": kind, "n_genes": n_genes, "VAL": roc_auc_score(y["val"], p["val"]), "TEST": t, "TEST_lo": tlo, "TEST_hi": thi,
                 "CAMP": c, "CAMP_lo": clo, "CAMP_hi": chi, "CAMP_BAL": bb.mean(), "CAMP_BAL_SD": bb.std()})
    P[kind] = (y, p, bb, S)
A = pd.DataFrame(rows); A.to_csv(H / "wb_em_ptrs_auc.csv", index=False)
(y1, pa, b1, S1), (y2, pb, b2, S2) = P["whole blood"], P["esophagus mucosa"]
assert (S1["test"].index == S2["test"].index).all() and (S1["camp"].index == S2["camp"].index).all()
rng = np.random.RandomState(0); bs = []
for _ in range(2000):
    i = rng.randint(0, len(y1["test"]), len(y1["test"]))
    if len(set(y1["test"][i])) == 2: bs.append(roc_auc_score(y1["test"][i], pa["test"][i]) - roc_auc_score(y1["test"][i], pb["test"][i]))
d = b1 - b2
out |= {"dTEST_WB_minus_EM": rows[0]["TEST"] - rows[1]["TEST"], "dTEST_lo": np.percentile(bs, 2.5), "dTEST_hi": np.percentile(bs, 97.5),
        "dCAMP_BAL_WB_minus_EM": d.mean(), "dCAMP_BAL_lo": np.percentile(d, 2.5), "dCAMP_BAL_hi": np.percentile(d, 97.5),
        "r_PTRS_GACRS_test": float(np.corrcoef(S1["test"].Keep_Vector, S2["test"].Keep_Vector)[0, 1]), "r_PTRS_CAMP": float(np.corrcoef(S1["camp"].Keep_Vector, S2["camp"].Keep_Vector)[0, 1])}
pd.Series(out).to_csv(H / "wb_em_summary.csv")
with pd.option_context("display.width", 220, "display.float_format", "{:.3f}".format):
    print(pd.Series(out).to_string()); print(); print(A.to_string(index=False))
