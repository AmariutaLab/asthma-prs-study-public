#!/usr/bin/env python3
"""R1.2 — evaluate the SNP-level P+T PRS with the same protocol as prscs_evaluation.ipynb.

Two threshold-selection strategies, reported side by side (everything else identical):
  original   : threshold with the highest CAMP-only Balanced AUC — the strategy behind the
               manuscript's PRS-CS/PRS-CSx configs (phi=auto/META). NOT independent validation.
  gacrs_val  : threshold with the highest raw-score AUC on the GACRS validation split (n=364)
               (the criterion prscs_evaluation uses to tune phi) — R1.4 version.
  1. p-value threshold chosen by the strategy, then frozen.
  2. LogisticRegression(solver='liblinear') on [PRS] fit on GACRS train only.
  3. Evaluated on GACRS test, GACRS val and CAMP-only, plus CAMP-only
     Balanced: cases down-sampled to the number of controls, 100 resamples (seeds 0-99,
     without replacement) — identical to prscs_evaluation cell 22.
Per-threshold test/CAMP AUCs are written for transparency only; they play no part in selection.

Sample sets / phenotype are taken from the pre-fix PRS-CS evaluation outputs (PTRS-independent),
so P+T is scored on exactly the GACRS val/test and CAMP samples used for PRS-CS:
  val, test, CAMP sets, y      : archive .../predictions/prscs_evaluation/prs_predictions.csv
  train = GACRS train_test - test, y : archive .../ptrs_results-concat_17CT_gacrs_train_test

Panels (genotypes = the PTRS sets):  onek1k = GACRS_1kg + CAMP_onek1k (pre-declared primary),
                                     gtex   = GACRS_1kg + CAMP_GTEX.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.utils import resample

HERE = Path(__file__).resolve().parent
ARCH = HERE.parent / "pre_rescore_snapshot" / "data"
OUT = HERE / "evaluation_v2"
N_REPEATS = 100
PANELS = {"onek1k": {"camp_only": "CAMP-only (OneK1K)"},
          "gtex":   {"camp_only": "CAMP-only (GTEx)"}}
STRATEGIES = ["original", "gacrs_val"]


def load_sets():
    p = pd.read_csv(ARCH / "predictions/prscs_evaluation/prs_predictions.csv")
    p = p[(p.method == "PRS-CS") & (p.config == "PRS only")]
    y = {k: g.set_index("sample_id").y_true.astype(int) for k, g in p.groupby("eval_set")}
    tt = pd.read_csv(ARCH / "ptrs_results-concat_17CT_gacrs_train_test/mait_results.csv").set_index("Sample_ID").asthma
    test = y["GACRS Test"]
    assert (tt.reindex(test.index) == test).all(), "phenotype mismatch between sources"
    sets = {"train": tt.drop(test.index).astype(int), "val": y["GACRS Val"], "test": test}
    for v in PANELS.values():
        sets[v["camp_only"]] = y[v["camp_only"]]
    return sets


def balanced_auc(score, y):
    cases, ctrls = score[y == 1], score[y == 0]
    aucs = []
    for seed in range(N_REPEATS):
        c = resample(cases, n_samples=len(ctrls), random_state=seed, replace=False)
        s = pd.concat([c, ctrls]); t = np.r_[np.ones(len(c)), np.zeros(len(ctrls))]
        aucs.append(roc_auc_score(t, s.values))
    return float(np.mean(aucs)), float(np.std(aucs)), len(ctrls)


def fit(g, ytr, t):
    return LogisticRegression(solver="liblinear", max_iter=1000).fit(g.loc[ytr.index, [t]].values, ytr.values)


def main():
    OUT.mkdir(exist_ok=True)
    sets = load_sets()
    summary, sel_rows, pred_rows = [], [], []
    for panel, v in PANELS.items():
        g = pd.read_csv(HERE / panel / "pt_scores_gacrs.tsv", sep="\t", index_col=0)
        c = pd.read_csv(HERE / panel / "pt_scores_camp.tsv", sep="\t", index_col=0)
        thresholds = [x for x in g.columns if not x.startswith("nallele")]
        nsnp = pd.read_csv(HERE / panel / "pt_nsnp_by_threshold.tsv", sep="\t", index_col=0).n_snps
        ytr, yv, yc = sets["train"], sets["val"], sets[v["camp_only"]]

        # selection criteria for every threshold (model always fit on GACRS train)
        crit = {}
        for t in thresholds:
            m = fit(g, ytr, t)
            bal, bal_sd, n = balanced_auc(pd.Series(m.predict_proba(c.loc[yc.index, [t]].values)[:, 1], index=yc.index), yc)
            crit[t] = {"val_raw_auc": roc_auc_score(yv, g.loc[yv.index, t]), "camp_only_bal_auc": bal}
            sel_rows.append({"panel": panel, "threshold": t, "n_snps": int(nsnp[t]), **crit[t]})
        pick = {"original": max(thresholds, key=lambda t: crit[t]["camp_only_bal_auc"]),
                "gacrs_val": max(thresholds, key=lambda t: crit[t]["val_raw_auc"])}

        for strat in STRATEGIES:
            t = pick[strat]; m = fit(g, ytr, t)
            res = {"panel": panel, "strategy": strat, "threshold": t, "n_snps": int(nsnp[t])}
            for name, label, X in [("test", "GACRS Test", g), ("val", "GACRS Val", g), (v["camp_only"], v["camp_only"], c)]:
                y = sets[name]; pr = pd.Series(m.predict_proba(X.loc[y.index, [t]].values)[:, 1], index=y.index)
                res[f"AUC {label}"] = roc_auc_score(y, pr)
                pred_rows += [{"sample_id": s, "score": float(pr[s]), "y_true": int(y[s]), "method": f"SNP P+T ({panel})",
                               "config": "PRS only", "strategy": strat, "threshold": t, "eval_set": label} for s in y.index]
                if label.startswith("CAMP-only"):
                    mb, sd, n = balanced_auc(pr, y)
                    res[f"AUC CAMP-only Balanced ({n}v{n})"] = mb; res["AUC CAMP-only Balanced sd"] = sd
            summary.append(res)

    pd.DataFrame(sel_rows).to_csv(OUT / "threshold_selection_criteria.csv", index=False)
    S = pd.DataFrame(summary); S.to_csv(OUT / "pt_frozen_results.csv", index=False)
    pd.DataFrame(pred_rows).to_csv(OUT / "pt_predictions.csv", index=False)
    json.dump({f"{r['panel']}|{r['strategy']}": r["threshold"] for r in summary}, open(OUT / "selected_thresholds.json", "w"), indent=1)
    with pd.option_context("display.width", 220, "display.max_columns", 20, "display.float_format", "{:.4f}".format):
        print(pd.DataFrame(sel_rows).to_string(index=False)); print(); print(S.to_string(index=False))


if __name__ == "__main__":
    main()
