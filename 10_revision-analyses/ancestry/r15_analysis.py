#!/usr/bin/env python3
"""R1.5 diagnostics on frozen per-sample predictions (no refitting, no recalibration).

For every model in MODELS (a per-sample prediction file: sample_id, score=P(asthma), y_true,
eval_set), on GACRS test and CAMP-only:
  1. Ancestry-stratified discrimination — AUC with DeLong 95% CI per pre-declared stratum
     (strata from build_ancestry_table.py); 'not estimable' if < 20 cases or < 20 controls.
  2. Calibration — calibration-in-the-large (intercept with logit(p) as offset), calibration
     slope (logistic recalibration on logit(p)), Brier and scaled Brier. Overall, plus GACRS strata.
     Both cohorts are case-control ascertained (GACRS test ~54% cases, CAMP-only ~90%): these are
     NOT absolute-risk calibration, and nothing is recalibrated in CAMP.
  3. Residual population structure — within each cohort:
     (a) score ~ PC1-10: R^2 and F-test p, in all samples and in controls only;
     (b) asthma ~ score vs asthma ~ score + PC1-10: OR per SD of score (95% CI) and LRT p for
         the score given PCs.
     The score is logit(p): for single-predictor models this is a linear function of the raw
     PRS/PTRS, so per-SD results equal those of the raw score.
Diagnostics only; they cannot prove that all confounding is removed.

Usage: r15_analysis.py <out_tag>      (models are listed in MODELS below; missing files skipped)
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

R = Path(REVISION_ROOT)
HERE = R / "r15_ancestry"
ANC = pd.read_csv(HERE / "ancestry_covariates.csv", index_col=0)
PCS = [f"PC{i}" for i in range(1, 11)]
MIN_N = 20
ARCH_PRS = R / "pre_rescore_snapshot/data/predictions/prscs_evaluation/prs_predictions.csv"
PT = R / "prs_snp_pt_ptrspanel/evaluation_v2/pt_predictions.csv"

# name -> (file, filter dict, {canonical eval set: label in file}); extended as 09 outputs land
MODELS = {
    "PRS-CS (phi=auto) [original config]": (ARCH_PRS, {"method": "PRS-CS", "config": "PRS only"},
                                            {"GACRS test": "GACRS Test", "CAMP-only": "CAMP-only (OneK1K)"}),
    "PRS-CSx (phi=auto, META) [original config]": (ARCH_PRS, {"method": "PRS-CSx", "config": "PRS only"},
                                                   {"GACRS test": "GACRS Test", "CAMP-only": "CAMP-only (OneK1K)"}),
}
GT_PRS = R / "09_eval/gacrs_tuned/prscs_run/data/predictions/prscs_evaluation/prs_predictions.csv"
for m, cfg in [("PRS-CS", "phi=1e-02"), ("PRS-CSx", "phi=auto, EUR")]:
    MODELS[f"{m} ({cfg}) [GACRS-tuned config]"] = (GT_PRS, {"method": m, "config": "PRS only"},
                                                   {"GACRS test": "GACRS Test", "CAMP-only": "CAMP-only (OneK1K)"})
# final (cross-modal) models of each design: the design's own rank-1 / selected model
XM = lambda d: R / f"09_eval/{d}/data/predictions/integrated_ptrs_prs_combined/direct_predictions.csv"
XS = {"GACRS test": "GACRS Test", "CAMP-only": "CAMP-only"}
MODELS["Cross-modal [original]: cd4_naive+Esophagus_Mucosa, GB + PRS-CSx"] = (XM("original"), {"method": "Gradient Boosting (tuned)", "prs_type": "PRS-CSx"}, XS)
MODELS["Cross-modal [original re-selected]: b_naive+Esophagus_Muscularis, GB + PRS-CSx"] = (XM("original_reselected"), {"method": "Gradient Boosting (tuned)", "prs_type": "PRS-CSx"}, XS)
MODELS["Cross-modal [GACRS-tuned]: Lung+cd8_tcm, Rank Addition + PRS-CS"] = (XM("gacrs_tuned"), {"method": "Rank Addition", "prs_type": "PRS-CS"}, XS)
NOT_PROB = {"Cross-modal [GACRS-tuned]: Lung+cd8_tcm, Rank Addition + PRS-CS"}   # rank-sum score, no probability scale
for panel, camp in [("onek1k", "CAMP-only (OneK1K)"), ("gtex", "CAMP-only (GTEx)")]:
    for strat in ["original", "gacrs_val"]:
        MODELS[f"SNP P+T {panel} [{strat}]"] = (PT, {"method": f"SNP P+T ({panel})", "strategy": strat},
                                                {"GACRS test": "GACRS Test", "CAMP-only": camp})


# ---------------------------------------------------------------- statistics
def delong(y, s):
    """AUC and DeLong variance (Sun & Xu 2014 fast algorithm)."""
    y = np.asarray(y); s = np.asarray(s, float)
    pos, neg = s[y == 1], s[y == 0]; m, n = len(pos), len(neg)
    allr = stats.rankdata(np.r_[pos, neg]); rp = stats.rankdata(pos); rn = stats.rankdata(neg)
    auc = (allr[:m].sum() - m * (m + 1) / 2) / (m * n)
    v10 = (allr[:m] - rp) / n; v01 = 1 - (allr[m:] - rn) / m
    var = np.var(v10, ddof=1) / m + np.var(v01, ddof=1) / n
    return auc, var


def auc_ci(y, s):
    a, v = delong(y, s); se = np.sqrt(v)
    return a, max(0, a - 1.96 * se), min(1, a + 1.96 * se)


def logit_fit(X, y, offset=None, iters=100):
    """Logistic regression by Newton-Raphson; returns beta, se, loglik."""
    X = np.asarray(X, float); y = np.asarray(y, float)
    off = np.zeros(len(y)) if offset is None else np.asarray(offset, float)
    b = np.zeros(X.shape[1])
    for _ in range(iters):
        eta = X @ b + off; p = 1 / (1 + np.exp(-eta))
        W = p * (1 - p); H = X.T @ (X * W[:, None]); g = X.T @ (y - p)
        step = np.linalg.solve(H + 1e-10 * np.eye(len(b)), g); b += step
        if np.max(np.abs(step)) < 1e-10: break
    eta = X @ b + off; p = np.clip(1 / (1 + np.exp(-eta)), 1e-12, 1 - 1e-12)
    ll = np.sum(y * np.log(p) + (1 - y) * np.log(1 - p))
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ (X * (p * (1 - p))[:, None]))))
    return b, se, ll


def calibration(y, p):
    y = np.asarray(y, float); p = np.clip(np.asarray(p, float), 1e-9, 1 - 1e-9); lp = np.log(p / (1 - p))
    citl, _, _ = logit_fit(np.ones((len(y), 1)), y, offset=lp)
    (a, slope), _, _ = logit_fit(np.c_[np.ones(len(y)), lp], y)
    brier = np.mean((p - y) ** 2); prev = y.mean(); ref = prev * (1 - prev)
    return {"n": len(y), "prevalence": prev, "mean_pred": p.mean(), "CITL_intercept": citl[0],
            "cal_slope": slope, "Brier": brier, "scaled_Brier": 1 - brier / ref}


def structure(df):
    """df: score (logit p), asthma, PC1-10 for one cohort."""
    z = (df.score - df.score.mean()) / df.score.std()
    out = {}
    for lab, d in [("all", df), ("controls", df[df.asthma == 0])]:
        X = np.c_[np.ones(len(d)), d[PCS].values]; yv = z.loc[d.index].values
        beta, *_ = np.linalg.lstsq(X, yv, rcond=None); res = yv - X @ beta
        r2 = 1 - res.var() / yv.var(); k = len(PCS); dfree = len(d) - k - 1
        F = (r2 / k) / ((1 - r2) / dfree); out[f"R2_score~PCs_{lab}"] = r2
        out[f"p_score~PCs_{lab}"] = stats.f.sf(F, k, dfree)
    y = df.asthma.values
    b0, se0, _ = logit_fit(np.c_[np.ones(len(df)), z], y)
    b1, se1, ll1 = logit_fit(np.c_[np.ones(len(df)), z, df[PCS].values], y)
    _, _, llp = logit_fit(np.c_[np.ones(len(df)), df[PCS].values], y)
    out.update({"OR_perSD_unadj": np.exp(b0[1]), "OR_unadj_lo": np.exp(b0[1] - 1.96 * se0[1]), "OR_unadj_hi": np.exp(b0[1] + 1.96 * se0[1]),
                "OR_perSD_PCadj": np.exp(b1[1]), "OR_adj_lo": np.exp(b1[1] - 1.96 * se1[1]), "OR_adj_hi": np.exp(b1[1] + 1.96 * se1[1]),
                "LRT_p_score_given_PCs": stats.chi2.sf(2 * (ll1 - llp), 1), "n": len(df)})
    return out


# ---------------------------------------------------------------- main
def load(name):
    f, filt, sets = MODELS[name]
    if not Path(f).exists(): return None
    d = pd.read_csv(f)
    for k, v in filt.items(): d = d[d[k] == v]
    rows = []
    for canon, lab in sets.items():
        s = d[d.eval_set == lab][["sample_id", "score", "y_true"]].drop_duplicates("sample_id").set_index("sample_id")
        s["eval_set"] = canon; rows.append(s)
    out = pd.concat(rows).join(ANC, how="inner")
    assert (out.y_true == out.asthma).all(), f"{name}: labels disagree with ancestry table"
    return out


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "run"
    od = HERE / f"results_{tag}"; od.mkdir(exist_ok=True)
    strat_rows, cal_rows, struct_rows = [], [], []
    for name in MODELS:
        d = load(name)
        if d is None or d.empty: print("skip (no predictions yet):", name); continue
        for es, g in d.groupby("eval_set"):
            # 1. stratified AUC
            a, lo, hi = auc_ci(g.y_true, g.score)
            strat_rows.append({"model": name, "eval_set": es, "stratum": "ALL", "n": len(g), "cases": int(g.y_true.sum()),
                               "controls": int((g.y_true == 0).sum()), "AUC": a, "CI_lo": lo, "CI_hi": hi})
            for st, h in g.groupby("stratum"):
                nc, nn = int(h.y_true.sum()), int((h.y_true == 0).sum())
                row = {"model": name, "eval_set": es, "stratum": st, "n": len(h), "cases": nc, "controls": nn}
                if nc >= MIN_N and nn >= MIN_N:
                    a, lo, hi = auc_ci(h.y_true, h.score); row.update(AUC=a, CI_lo=lo, CI_hi=hi)
                else:
                    row.update(AUC=np.nan, CI_lo=np.nan, CI_hi=np.nan, note="not estimable (<20 cases or controls)")
                strat_rows.append(row)
            # 2. calibration (overall; GACRS strata too) — only for probability outputs
            if name in NOT_PROB:
                cal_rows.append({"model": name, "eval_set": es, "stratum": "ALL", "note": "rank-sum score: calibration not applicable"})
            else:
              cal_rows.append({"model": name, "eval_set": es, "stratum": "ALL", **calibration(g.y_true, g.score)})
            if es == "GACRS test" and name not in NOT_PROB:
                for st, h in g.groupby("stratum"):
                    cal_rows.append({"model": name, "eval_set": es, "stratum": st, **calibration(h.y_true, h.score)})
            # 3. residual structure (logit score)
            gg = g.copy()
            if name not in NOT_PROB:
                p = gg.score.clip(1e-9, 1 - 1e-9); gg["score"] = np.log(p / (1 - p))
            struct_rows.append({"model": name, "eval_set": es, **structure(gg)})
    S, C, T = pd.DataFrame(strat_rows), pd.DataFrame(cal_rows), pd.DataFrame(struct_rows)
    S.to_csv(od / "stratified_auc.csv", index=False); C.to_csv(od / "calibration.csv", index=False); T.to_csv(od / "population_structure.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.float_format", "{:.3f}".format):
        print("== stratified AUC ==\n", S.drop(columns=[c for c in ["note"] if c in S]).to_string(index=False))
        print("\n== calibration (ALL) ==\n", C[C.stratum == "ALL"].drop(columns=[c for c in ["note"] if c in C]).to_string(index=False))
        print("\n== population structure ==\n", T.to_string(index=False))


if __name__ == "__main__":
    main()
