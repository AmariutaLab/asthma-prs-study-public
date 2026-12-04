#!/usr/bin/env python3
"""Experiment E — evaluate SNP P+T built from child-onset, adult-onset and all-age asthma GWAS (same SNP set, Z-score
weights, same recipe). Protocol identical to R1.2 (prs_snp_pt_ptrspanel/evaluate_pt.py): logistic regression on the
score fit on GACRS train; GACRS val / test, CAMP-only, CAMP-only Balanced (controls vs equal cases x 100).
Threshold selection, both rules:  original = highest CAMP-only Balanced AUC;  gacrs_val = highest GACRS-val raw AUC.
Paired differences between discovery GWAS use the same individuals / the same 100 balanced subsets.
"""
import glob, os, sys
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.utils import resample

H = Path(__file__).resolve().parent; R = H.parent
sys.path.insert(0, str(R / "prs_snp_pt_ptrspanel")); import evaluate_pt as EP   # load_sets (same samples as R1.2)
LABELS = [l.split()[0] for l in open(R / "prs_snp_pt_ptrspanel/ranges.txt")]
GW = {"child": "child-onset (Ferreira 2019)", "adult": "adult-onset (Ferreira 2019)", "allage": "all-age (TAGC+GBMI)"}


def table(panel, g, cohort):
    out = None
    for lab in LABELS:
        tot = None
        for f in sorted(glob.glob(str(H / panel / g / "scores" / cohort / f"chr*.{lab}.profile"))):
            p = pd.read_csv(f, sep=r"\s+")[["IID", "SCORESUM"]].set_index("IID"); tot = p if tot is None else tot.add(p, fill_value=0)
        if tot is not None: out = tot.rename(columns={"SCORESUM": lab}) if out is None else out.join(tot.rename(columns={"SCORESUM": lab}), how="outer")
    return out


def bal(score, y):
    cases, ctrls = score[y == 1], score[y == 0]; a = []
    for seed in range(100):
        c = resample(cases, n_samples=len(ctrls), random_state=seed, replace=False)
        a.append(roc_auc_score(np.r_[np.ones(len(c)), np.zeros(len(ctrls))], pd.concat([c, ctrls]).values))
    return np.array(a)


sets = EP.load_sets(); rows, allthr, keep = [], [], {}
for panel, v in EP.PANELS.items():
    ytr, yv, yt, yc = sets["train"], sets["val"], sets["test"], sets[v["camp_only"]]
    for g in GW:
        G, C = table(panel, g, "gacrs"), table(panel, g, "camp")
        nsnp = pd.concat(pd.read_csv(f, sep="\t", header=None, names=["chr", "thr", "n"]) for f in glob.glob(str(H / panel / g / "scores/nsnp_chr*.tsv"))).groupby("thr").n.sum()
        crit = {}
        for t in [x for x in LABELS if x in G.columns]:
            m = LogisticRegression(solver="liblinear", max_iter=1000).fit(G.loc[ytr.index, [t]].values, ytr.values)
            pt = pd.Series(m.predict_proba(G.loc[yt.index, [t]].values)[:, 1], index=yt.index)
            pc = pd.Series(m.predict_proba(C.loc[yc.index, [t]].values)[:, 1], index=yc.index); b = bal(pc, yc)
            crit[t] = {"VAL": roc_auc_score(yv, m.predict_proba(G.loc[yv.index, [t]].values)[:, 1]), "VAL_raw": roc_auc_score(yv, G.loc[yv.index, t]),
                       "TEST": roc_auc_score(yt, pt), "CAMP": roc_auc_score(yc, pc), "CAMP_BAL": b.mean(), "CAMP_BAL_SD": b.std(), "coef": m.coef_[0, 0], "pt": pt, "b": b}
            allthr.append({"panel": panel, "gwas": GW[g], "threshold": t, "n_snps": int(nsnp[t]), **{k: crit[t][k] for k in ["VAL", "TEST", "CAMP", "CAMP_BAL", "CAMP_BAL_SD", "coef"]}})
        pick = {"original": max(crit, key=lambda t: crit[t]["CAMP_BAL"]), "gacrs_val": max(crit, key=lambda t: crit[t]["VAL_raw"])}
        for strat, t in pick.items():
            c = crit[t]; keep[(panel, strat, g)] = c
            rows.append({"panel": panel, "strategy": strat, "gwas": GW[g], "threshold": t, "n_snps": int(nsnp[t]), "VAL": c["VAL"], "TEST": c["TEST"],
                         "CAMP": c["CAMP"], "CAMP_BAL": c["CAMP_BAL"], "CAMP_BAL_SD": c["CAMP_BAL_SD"],
                         "passes_consistency_filter": bool(c["TEST"] > 0.53 and c["CAMP_BAL"] > 0.52)})
S = pd.DataFrame(rows); S.to_csv(H / "gwas_phenotype_pt_results.csv", index=False); pd.DataFrame(allthr).to_csv(H / "gwas_phenotype_pt_all_thresholds.csv", index=False)
D = []; rng = np.random.RandomState(0); yt = sets["test"]
for panel in EP.PANELS:
    for strat in ["original", "gacrs_val"]:
        for a, b in [("child", "adult"), ("child", "allage"), ("adult", "allage")]:
            A, Bc = keep[(panel, strat, a)], keep[(panel, strat, b)]; bs = []
            for _ in range(2000):
                i = rng.randint(0, len(yt), len(yt))
                if len(set(yt.values[i])) == 2: bs.append(roc_auc_score(yt.values[i], A["pt"].values[i]) - roc_auc_score(yt.values[i], Bc["pt"].values[i]))
            d = A["b"] - Bc["b"]
            D.append({"panel": panel, "strategy": strat, "comparison": f"{a} - {b}", "dTEST": A["TEST"] - Bc["TEST"], "dTEST_lo": np.percentile(bs, 2.5), "dTEST_hi": np.percentile(bs, 97.5),
                      "dCAMP_BAL": d.mean(), "dCAMP_BAL_lo": np.percentile(d, 2.5), "dCAMP_BAL_hi": np.percentile(d, 97.5)})
Dd = pd.DataFrame(D); Dd.to_csv(H / "gwas_phenotype_pt_paired.csv", index=False)
with pd.option_context("display.width", 230, "display.float_format", "{:.3f}".format):
    print(open(H / "harmonisation_summary.txt").read()); print(S.to_string(index=False)); print(); print(Dd.to_string(index=False))
    print("\nall thresholds:\n", pd.DataFrame(allthr).to_string(index=False))
