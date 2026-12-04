#!/usr/bin/env python3
"""R1.3 (final features) — does the expression-based representation (PTRS) add information beyond SNP-level scores
built from the same genes?   Definitions (Methods, matched-region SNP comparison):
  PTRS                 : the feature's final PTRS (per-feature model probability; out-of-fold on GACRS train)
  cis-window SNP P+T   : asthma-GWAS P+T restricted to SNPs in the 1-Mb cis-window of the PTRS genes
  eQTL-significant P+T : additionally restricted to SNPs with a significant marginal eQTL (Bonferroni within gene;
                         P < 1e-3 as sensitivity) — "functionally informed" SNP-level score
  genome-wide SNP P+T  : R1.2
Incremental value, both directions:  asthma ~ SNP score;  asthma ~ PTRS;  asthma ~ SNP score + PTRS.
Units: each final cross-modal feature (4 runs x 2) and each run's tissue + cell-type pair.
P+T thresholds follow each run's selection rule (Version 1: highest CAMP-only Bal; Version 2: highest GACRS val).
All models: logistic regression on z-scored inputs (GACRS-train statistics), fit on GACRS train; reported on GACRS
val / test, CAMP-only and CAMP-only Balanced. Paired differences: bootstrap of individuals (GACRS test) and the same
100 balanced subsets (CAMP). Likelihood-ratio tests are association tests fitted within the evaluation cohort.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.utils import resample

R = Path(REVISION_ROOT); H = R / "r13_final"
sys.path.insert(0, str(R / "r15_ancestry")); import r15_analysis as A15   # logit_fit
F = pd.read_csv(H / "final_features.tsv", sep="\t"); SEL = json.load(open(R / "prs_snp_pt_ptrspanel/evaluation_v2/selected_thresholds.json"))
SETS = {"window": "cis-window SNP P+T", "eqtl_bonf": "eQTL-significant SNP P+T (Bonferroni)", "eqtl_p1e3": "eQTL-significant SNP P+T (P<1e-3)"}
N_BOOT = 2000


def bal(pr, y):
    cases, ctrls = pr[y == 1], pr[y == 0]; out = []
    for seed in range(100):
        c = resample(cases, n_samples=len(ctrls), random_state=seed, replace=False)
        out.append(roc_auc_score(np.r_[np.ones(len(c)), np.zeros(len(ctrls))], np.r_[c.values, ctrls.values]))
    return np.array(out)


def zfit(X, S):
    tr = S["train"].index; mu, sd = X.loc[tr].mean(), X.loc[tr].std(); Z = (X - mu) / sd
    m = LogisticRegression(solver="liblinear", max_iter=1000).fit(Z.loc[tr].values, S["train"].values)
    return (lambda idx: pd.Series(m.predict_proba(Z.loc[idx].values)[:, 1], index=idx)), Z


def pick(tab, S, strat):
    best, bv = None, -1
    for t in [c for c in tab.columns if tab.loc[S["train"].index, c].std() > 0]:
        v = roc_auc_score(S["val"], tab.loc[S["val"].index, t]) if strat == "gacrs_val" else bal(zfit(tab[[t]], S)[0](S["camp"].index), S["camp"]).mean()
        if v > bv: best, bv = t, v
    return best


def lrt(Zfull, cols_base, cols_full, y):
    """LRT p for the terms in cols_full not in cols_base (logistic, fitted within this cohort)."""
    one = np.ones((len(y), 1))
    _, _, l0 = A15.logit_fit(np.c_[one, Zfull[cols_base].values], y); _, _, l1 = A15.logit_fit(np.c_[one, Zfull[cols_full].values], y)
    return float(stats.chi2.sf(max(2 * (l1 - l0), 0), len(cols_full) - len(cols_base)))


def run_unit(unit, run, strat, X, groups, S, meta):
    """X: DataFrame of raw inputs; groups: {model name: (columns, base SNP-only name or None, PTRS-only name)}."""
    rng = np.random.default_rng(0); fits = {k: zfit(X[c], S) for k, (c, _, _) in groups.items()}
    pr = {k: {s: f(S[s].index) for s in ["val", "test", "camp"]} for k, (f, _) in fits.items()}
    Zall = zfit(X, S)[1]; boot = [rng.integers(0, len(S["test"]), len(S["test"])) for _ in range(N_BOOT)]
    balc = {k: bal(pr[k]["camp"], S["camp"]) for k in pr}; yt = S["test"].values; rows = []

    def delta(a, b):
        d = [roc_auc_score(yt[i], pr[a]["test"].values[i]) - roc_auc_score(yt[i], pr[b]["test"].values[i]) for i in boot if 0 < yt[i].sum() < len(i)]
        dc = balc[a] - balc[b]
        return {"dTEST": roc_auc_score(yt, pr[a]["test"]) - roc_auc_score(yt, pr[b]["test"]), "dTEST_lo": np.percentile(d, 2.5), "dTEST_hi": np.percentile(d, 97.5),
                "dCAMP_BAL": dc.mean(), "dCAMP_BAL_lo": np.percentile(dc, 2.5), "dCAMP_BAL_hi": np.percentile(dc, 97.5)}
    for k, (cols, base_snp, base_ptrs) in groups.items():
        r = {"unit": unit, "run": run, "threshold_rule": strat, "model": k, **meta.get(k, {}), "VAL": roc_auc_score(S["val"], pr[k]["val"]),
             "TEST": roc_auc_score(S["test"], pr[k]["test"]), "CAMP": roc_auc_score(S["camp"], pr[k]["camp"]), "CAMP_BAL": balc[k].mean(), "CAMP_BAL_SD": balc[k].std()}
        if k != "PTRS": r |= {f"vsPTRS_{a}": b for a, b in delta(k, "PTRS").items()}
        if base_snp:   # combined model: incremental value in both directions
            r |= {f"PTRS_adds_{a}": b for a, b in delta(k, base_snp).items()}
            snp_cols = groups[base_snp][0]; ptrs_cols = groups[base_ptrs][0]
            for s, nm in [("test", "TEST"), ("camp", "CAMP")]:
                Zs = Zall.loc[S[s].index]; y = S[s].values
                r[f"LRT_p_PTRS_given_SNP_{nm}"] = lrt(Zs, snp_cols, cols, y); r[f"LRT_p_SNP_given_PTRS_{nm}"] = lrt(Zs, ptrs_cols, cols, y)
        rows.append(r)
    return rows


rows, thr_rows = [], []
ONLY = sys.argv[1] if len(sys.argv) > 1 else None   # optional: evaluate one run (parallel array)
for run, g in F.groupby("run", sort=False):
    if ONLY and run != ONLY: continue
    v = int(run[-1]); strat = "original" if v == 1 else "gacrs_val"
    o = pd.read_csv(R / f"v1_paper_pipeline/runs/{run}/data/predictions/integrated_ptrs_prs_combined/per_feature_oof.csv")
    y = {k: o[(o.cohort == c) & (o.feature == o.feature.iloc[0])].set_index("sample_id").y_true.astype(int)
         for k, c in [("train", "GACRS_train_OOF"), ("val", "GACRS_val"), ("test", "GACRS_test"), ("camp", "CAMP_only")]}
    cols = {}
    for x in g.itertuples():
        ptrs = o[o.feature == x.feature].drop_duplicates("sample_id").set_index("sample_id").score
        D = {"PTRS": ptrs}; meta = {}
        for s, lab in SETS.items():
            d = H / "scores" / f"{x.key}__{s}"
            tab = pd.concat([pd.read_csv(d / "scores_gacrs.tsv", sep="\t", index_col=0), pd.read_csv(d / "scores_camp.tsv", sep="\t", index_col=0)])
            tab = tab[~tab.index.duplicated()]; t = pick(tab, y, strat); D[lab] = tab[t]
            n = pd.read_csv(d / "nsnp_by_threshold.tsv", sep="\t", index_col=0).iloc[:, 0]
            meta[lab] = {"threshold": t, "n_snps": int(n[t])}; thr_rows.append({"key": x.key, "set": s, "rule": strat, "threshold": t, "n_snps": int(n[t])})
        gw = pd.concat([pd.read_csv(R / f"prs_snp_pt_ptrspanel/{x.panel}/pt_scores_{c}.tsv", sep="\t", index_col=0) for c in ["gacrs", "camp"]])
        gw = gw[~gw.index.duplicated()]; tg = SEL[f"{x.panel}|{strat}"]; D["genome-wide SNP P+T"] = gw[tg]; meta["genome-wide SNP P+T"] = {"threshold": tg}
        ids = pd.Index(np.concatenate([y[k].index for k in y])); X = pd.DataFrame({k: s.reindex(ids) for k, s in D.items()})
        assert not X.isna().any().any(), (x.key, X.isna().sum().to_dict())
        groups = {"PTRS": (["PTRS"], None, None)}
        for lab in list(SETS.values()) + ["genome-wide SNP P+T"]:
            groups[lab] = ([lab], None, None); groups[f"{lab} + PTRS"] = ([lab, "PTRS"], lab, "PTRS")
        rows += run_unit(f"{x.feature} ({x.modality})", run, strat, X, groups, y, meta)
        cols[x.modality] = X.add_prefix(f"{x.modality}:")
    # tissue + cell-type pair
    X = pd.concat([cols["tissue"], cols["ct"]], axis=1); P = ["tissue:PTRS", "ct:PTRS"]; groups = {"PTRS": (P, None, None)}
    for lab in SETS.values():
        c = [f"tissue:{lab}", f"ct:{lab}"]; groups[lab] = (c, None, None); groups[f"{lab} + PTRS"] = (c + P, lab, "PTRS")
    gwc = ["tissue:genome-wide SNP P+T"]; groups["genome-wide SNP P+T"] = (gwc, None, None); groups["genome-wide SNP P+T + PTRS"] = (gwc + P, "genome-wide SNP P+T", "PTRS")
    rows += run_unit("PAIR: " + " + ".join(g.feature), run, strat, X, groups, y, {})
T = pd.DataFrame(rows); suf = f"__{ONLY}" if ONLY else ""
T.to_csv(H / f"r13_final_results{suf}.csv", index=False); pd.DataFrame(thr_rows).to_csv(H / f"r13_final_thresholds{suf}.csv", index=False)
cov = []
for x in F.itertuples():
    gt = pd.read_csv(H / f"snp_sets/{x.key}/genes.tsv", sep="\t")
    for s in SETS:
        d = H / "scores" / f"{x.key}__{s}"
        cov.append({"key": x.key, "set": s, "genes": len(gt), "set_snps": sum(1 for _ in open(H / f"snp_sets/{x.key}/{s}_snps.txt")),
                    "snps_shared_with_GWAS_LDref_genotypes": int(pd.read_csv(d / "shared_snps_by_chr.tsv", sep="\t", header=None)[1].sum()),
                    "index_snps_after_clumping": int(pd.read_csv(d / "nsnp_by_threshold.tsv", sep="\t", index_col=0).loc["P1"].iloc[0])})
C = pd.DataFrame(cov); C.to_csv(H / "r13_final_snp_coverage.csv", index=False)
with pd.option_context("display.width", 280, "display.max_columns", 40, "display.max_colwidth", 48, "display.float_format", "{:.3f}".format):
    print(C.to_string(index=False)); print()
    show = ["run", "unit", "model", "threshold", "n_snps", "VAL", "TEST", "CAMP_BAL", "vsPTRS_dTEST", "vsPTRS_dCAMP_BAL", "vsPTRS_dCAMP_BAL_lo", "vsPTRS_dCAMP_BAL_hi",
            "PTRS_adds_dTEST", "PTRS_adds_dCAMP_BAL", "PTRS_adds_dCAMP_BAL_lo", "PTRS_adds_dCAMP_BAL_hi", "LRT_p_PTRS_given_SNP_CAMP", "LRT_p_SNP_given_PTRS_CAMP"]
    print(T[[c for c in show if c in T]].to_string(index=False))
