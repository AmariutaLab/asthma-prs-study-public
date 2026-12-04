#!/usr/bin/env python3
"""Revised Supplementary Tables S3-S7 (data step; the workbook is written by write_workbook.py).

All numbers come from the bim-corrected revision outputs:
  S3  per-feature settings retained by the selection rule      final_comparison/final_comparison_per_feature.csv
      (+ unified-stage shortlist membership)                    v1_paper_pipeline/runs/<run>/data/predictions/meta_model_<mv>/shortlist.csv
  S4/S5 fixed-classifier per-feature results, every feature x threshold x classifier
      TWAS P+T (linear only)                                    twas_pt_linear/{original,gacrs_tuned}/.../individual_3way_results.csv
      FOCUS                                                     09_eval/{original,gacrs_tuned}/.../individual_3way_results.csv
      FOCUS ∩ TWAS P+T                                          overlap_focus_pt/eval/{original,gacrs_tuned}/.../individual_3way_results.csv
      (+ best setting per classifier family from the hyperparameter scan)  focus_tuning/results_summary/all_settings.csv + stacking;
      ORs / P values of those settings from their refit   supp_tables_rev/scan_refit (refit_scan_best.py)
  S6  third-feature ablation of the cross-modal models          v1_paper_pipeline/wide_tuning/ablation_all.csv
  S7  best model per category, recomputed from frozen per-sample predictions
      (final models: v1_paper_pipeline/final_models/final_predictions.csv; PRS: 09_eval/*/prscs_run; SNP P+T:
      prs_snp_pt_ptrspanel/evaluation_v2; TWAS P+T: v1_paper_pipeline/twas_pt individual_ptrs_long.csv)
CAMP = CAMP-only (no reference samples). CAMP-Balanced = all 64 controls + 64 cases resampled without replacement,
100 iterations (seed = iteration), as in the pipeline.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from sklearn.metrics import roc_auc_score

R = Path(REVISION_ROOT); H = R / "v1_paper_pipeline"; OUT = R / "supp_tables_rev"
sys.path.insert(0, str(H / "wide_tuning")); sys.argv = ["x"]
import wide_integration as W   # noqa: E402  (bal, or_q, run_info: identical to the pipeline)

PV = ["5e-05", "5e-04", "0_005", "0_05"]
THR = {"5e-05": "5 x 10^-5", "5e-04": "5 x 10^-4", "0_005": "5 x 10^-3", "0_05": "5 x 10^-2", "1": "- (P = 1)"}
GL = {"TWAS-P+T": "TWAS P+T", "FOCUS∩TWAS-P+T": "FOCUS ∩ TWAS P+T", "FOCUS": "FOCUS"}
SRC = {"linear-only rerun": "Fixed classifier set (linear)", "original 7 models": "Fixed classifier set", "tuning scan": "Hyperparameter scan"}
VER = {1: "Primary (two-cohort selection)", 2: "GACRS-only selection"}

# ------------------------------------------------------------------ S3
F = pd.read_csv(R / "final_comparison/final_comparison_per_feature.csv"); F = F[F.kept].copy()
SL = []
for run in ["focus_v1", "focus_v2", "overlap_v1", "overlap_v2"]:
    for mv in ["tissue", "ct"]:
        s = pd.read_csv(H / f"runs/{run}/data/predictions/meta_model_{mv}/shortlist.csv")
        SL.append(s.assign(version=int(run[-1]), approach="FOCUS" if run.startswith("focus") else "FOCUS∩TWAS-P+T", modality=mv))
SL = pd.concat(SL); SL["Threshold"] = SL.Threshold.astype(str)
key = set(zip(SL.version, SL.approach, SL.modality, SL.Feature, SL.Threshold))
rows = []
for r in F.itertuples():
    inshort = (r.version, r.approach, r.modality, r.feature, str(r.threshold)) in key
    rows.append({"Selection": VER[r.version], "Gene list": GL[r.approach], "Modality": "GTEx tissue" if r.modality == "tissue" else "OneK1K cell type",
                 "TWAS_p_threshold": THR[str(r.threshold)], "Feature": r.feature, "Selected_classifier": r.model,
                 "Hyperparameters": r.params if r.source == "tuning scan" else "default (fixed set)", "Candidate_source": SRC[r.source],
                 "GACRS_val_AUROC": r.VAL, "GACRS_test_AUROC": r.TEST, "CAMP_Balanced_AUROC": r.CAMP_BAL, "CAMP_Balanced_AUROC_SD": r.CAMP_BAL_SD,
                 "In_unified_shortlist": "baseline only" if r.approach == "TWAS-P+T" else ("yes" if inshort else "no (other threshold)"),
                 "_v": r.version, "_a": ["FOCUS", "FOCUS∩TWAS-P+T", "TWAS-P+T"].index(r.approach), "_m": r.modality != "tissue",
                 "_t": ["1"] + PV, "_k": r.CAMP_BAL if r.version == 1 else r.VAL})
S3 = pd.DataFrame(rows)
S3["_t"] = [(["1"] + PV).index(str(t)) for t in F.threshold]
S3 = S3.sort_values(["_v", "_a", "_m", "_t", "_k"], ascending=[True, True, True, True, False]).drop(columns=["_v", "_a", "_m", "_t", "_k"])
for (v, a, m), g in S3.groupby(["Selection", "Gene list", "Modality"], sort=False):
    pass
S3.to_csv(OUT / "S3.csv", index=False)
# sanity: every unified-shortlist feature appears in S3 as "yes"
assert (S3.In_unified_shortlist == "yes").sum() == len(SL), ((S3.In_unified_shortlist == "yes").sum(), len(SL))

# ------------------------------------------------------------------ S4 / S5
def fixed(approach, mv, thr):
    sub = "" if thr == "1" else f"__pval-{thr}"
    base = {"TWAS-P+T": R / "twas_pt_linear/{}/data/predictions/meta_model_{}{}/individual_3way_results.csv",
            "FOCUS": R / "09_eval/{}/data/predictions/meta_model_{}{}/individual_3way_results.csv",
            "FOCUS∩TWAS-P+T": R / "overlap_focus_pt/eval/{}/data/predictions/meta_model_{}{}/individual_3way_results.csv"}[approach]
    o = pd.read_csv(str(base).format("original", mv, sub)); g = pd.read_csv(str(base).format("gacrs_tuned", mv, sub))
    m = o.merge(g[["Feature", "Model", "VAL_AUC"]], on=["Feature", "Model"], how="left", validate="one_to_one")
    # degenerate fits (all coefficients shrunk to zero -> constant predictions): Welch P undefined, reported blank
    m.loc[(m.GACRS_AUC == 0.5) & (m.CAMP_ONLY_BAL_AUC_std == 0), "GACRS_P"] = np.nan
    return pd.DataFrame({"Gene list": GL[approach], "Feature": m.Feature, "TWAS_p_threshold": THR[thr], "Classifier": m.Model,
                         "GACRS_val_AUROC": m.VAL_AUC, "GACRS_test_AUROC": m.GACRS_AUC, "GACRS_test_OR": m.GACRS_OR, "GACRS_test_P": m.GACRS_P,
                         "CAMP_Balanced_AUROC": m.CAMP_ONLY_BAL_AUC, "CAMP_Balanced_AUROC_SD": m.CAMP_ONLY_BAL_AUC_std,
                         "CAMP_Balanced_OR": m.CAMP_ONLY_BAL_OR, "Delta_Balanced_minus_GACRS": m.CAMP_ONLY_BAL_AUC - m.GACRS_AUC,
                         "Passes_primary_filter": np.where((m.GACRS_AUC > 0.53) & (m.CAMP_ONLY_BAL_AUC > 0.52), "yes", "")})


# hyperparameter scan (FOCUS, FOCUS ∩ TWAS P+T): per feature x threshold x classifier family, only the best setting —
# chosen with the primary rule (among settings passing GACRS test > 0.53 & CAMP-bal > 0.52, the highest CAMP-bal;
# if none passes, the highest CAMP-bal). k-nearest neighbours not included.
SCAN = pd.read_csv(R / "focus_tuning/results_summary/all_settings.csv")
SCAN = pd.concat([SCAN] + [pd.read_csv(f) for f in sorted((H / "stacking_perfeature/results").glob("*.csv"))], ignore_index=True)
SCAN = SCAN[(~SCAN.null.astype(bool)) & (SCAN.model != "k-nearest neighbours")]
NSET = SCAN.groupby("model").params.nunique().to_dict()
REFIT = pd.concat([pd.read_csv(f) for f in sorted((OUT / "scan_refit").glob("[0-9]*.csv"))], ignore_index=True)
REFIT = REFIT[["feature", "modality", "genes", "model", "params", "GACRS_TEST_AUC", "GACRS_OR", "GACRS_P", "CAMP_BAL_OR"]].rename(columns={"GACRS_TEST_AUC": "GACRS_TEST_AUC_refit"})


def scan_best(approach, mv, thr, feats):
    genes = "FOCUS" if approach == "FOCUS" else f"FOCUS∩P+T {thr}"
    a = SCAN[(SCAN.genes == genes) & (SCAN.modality == mv) & SCAN.feature.isin(feats)].copy()
    a["_pass"] = (a.GACRS_TEST_AUC > 0.53) & (a.CAMP_BAL_AUC > 0.52)
    a = a.sort_values(["_pass", "CAMP_BAL_AUC", "params"], ascending=[False, False, True], kind="mergesort").drop_duplicates(["feature", "model"])
    # ORs and P values from the refit of each best setting (refit_scan_best.py; refit AUROCs identical to the scan)
    a = a.merge(REFIT, on=["feature", "modality", "genes", "model", "params"], how="left", validate="one_to_one")
    assert a.GACRS_P.notna().all() and (a.GACRS_TEST_AUC - a.GACRS_TEST_AUC_refit).abs().max() < 1e-9, (approach, mv, thr)
    return pd.DataFrame({"Gene list": GL[approach], "Feature": a.feature, "TWAS_p_threshold": THR[thr], "Classifier": a.model,
                         "Hyperparameters": a.params.where(a.model != "Stacking (LR+RF+GB)", "fixed (ridge + random forest + gradient boosting; logistic meta-learner)"),
                         "Settings_tested": a.model.map(NSET), "GACRS_val_AUROC": a.VAL_AUC, "GACRS_test_AUROC": a.GACRS_TEST_AUC,
                         "GACRS_test_OR": a.GACRS_OR, "GACRS_test_P": a.GACRS_P,
                         "CAMP_Balanced_AUROC": a.CAMP_BAL_AUC, "CAMP_Balanced_AUROC_SD": a.CAMP_BAL_SD, "CAMP_Balanced_OR": a.CAMP_BAL_OR,
                         "Delta_Balanced_minus_GACRS": a.CAMP_BAL_AUC - a.GACRS_TEST_AUC, "Passes_primary_filter": np.where(a._pass, "yes", "")})


for mv, name in [("tissue", "S4"), ("ct", "S5")]:
    parts = [fixed(a, mv, t) for a in ["TWAS-P+T", "FOCUS∩TWAS-P+T"] for t in PV] + [fixed("FOCUS", mv, "1")]
    parts = [p.assign(Hyperparameters="fixed (default)", Settings_tested=1) for p in parts]
    parts += [scan_best(a, mv, t, set(fixed(a, mv, t).Feature)) for a, ts in [("FOCUS∩TWAS-P+T", PV), ("FOCUS", ["1"])] for t in ts]
    d = pd.concat(parts, ignore_index=True)
    d = d[["Gene list", "Feature", "TWAS_p_threshold", "Classifier", "Hyperparameters", "Settings_tested", "GACRS_val_AUROC", "GACRS_test_AUROC",
           "GACRS_test_OR", "GACRS_test_P", "CAMP_Balanced_AUROC", "CAMP_Balanced_AUROC_SD", "CAMP_Balanced_OR", "Delta_Balanced_minus_GACRS",
           "Passes_primary_filter"]]
    d = d.sort_values(["Gene list", "TWAS_p_threshold", "Feature", "Classifier"], key=lambda s: s.map({"TWAS P+T": 0, "FOCUS ∩ TWAS P+T": 1, "FOCUS": 2}) if s.name == "Gene list" else s,
                      kind="mergesort")
    d.to_csv(OUT / f"{name}.csv", index=False)
    print(name, d.groupby(["Gene list", "TWAS_p_threshold"]).size().to_dict(), "classifiers:", sorted(d.Classifier.unique()))

# ------------------------------------------------------------------ S6
A = pd.read_csv(H / "wide_tuning/ablation_all.csv")
names = {}
for run in ["focus_v1", "focus_v2", "overlap_v1", "overlap_v2"]:
    names[run] = W.run_info(run)[2]["features"]
rows = []
for r in A.itertuples():
    pair = " + ".join(names[r.run]); pairrow = r.third_feature == "(pair only)"
    rows.append({"Selection": VER[r.version], "Gene list": "FOCUS" if r.run.startswith("focus") else "FOCUS ∩ TWAS P+T", "PRS_variant": r.prs,
                 "Experiment_Type": "Baseline (2-feature pair + PRS)" if pairrow else "3-feature (pair + candidate + PRS)",
                 "Anchor_pair": pair, "Integration_model": r.integration, "Third_Feature": "-" if pairrow else r.third_feature,
                 "Third_Feature_threshold": "-" if pairrow or pd.isna(r.threshold) else THR.get(str(r.threshold).replace("1.0", "1"), str(r.threshold)),
                 "Modality": "-" if pairrow else ("GTEx tissue" if r.modality == "tissue" else "OneK1K cell type"),
                 "GACRS_val_AUROC": r.VAL_AUC, "GACRS_test_AUROC": r.GACRS_TEST_AUC, "CAMP_Balanced_AUROC": r.CAMP_BAL_AUC, "CAMP_Balanced_AUROC_SD": r.CAMP_BAL_SD,
                 "CAMP_Balanced_OR": r.CAMP_BAL_OR, "Delta_CAMP_Balanced_vs_pair": 0.0 if pairrow else r.dCAMP_BAL,
                 "Delta_95pct_interval": "" if pairrow else f"({r.dCAMP_BAL_lo:+.3f}, {r.dCAMP_BAL_hi:+.3f})",
                 "Fraction_iterations_improved": np.nan if pairrow else r.frac_iter_improved,
                 "Delta_GACRS_val": 0.0 if pairrow else r.dVAL, "Delta_GACRS_test": 0.0 if pairrow else r.dTEST})
S6 = pd.DataFrame(rows)
S6["_p"] = S6.Experiment_Type.str.startswith("3"); S6["_o"] = S6["Gene list"].map({"FOCUS": 0, "FOCUS ∩ TWAS P+T": 1})
S6 = S6.sort_values(["Selection", "_o", "PRS_variant", "_p", "Delta_CAMP_Balanced_vs_pair"], ascending=[False, True, True, True, False]).drop(columns=["_p", "_o"])
S6.to_csv(OUT / "S6.csv", index=False)
print("S6", S6.groupby(["Selection", "Gene list", "PRS_variant"]).size().to_dict())


# ------------------------------------------------------------------ S7
def welch(y, s):
    y = np.asarray(y); s = np.asarray(s)
    return ttest_ind(s[y == 0], s[y == 1], equal_var=False).pvalue if s[y == 0].std() + s[y == 1].std() > 0 else np.nan


def metrics(val, test, camp):
    """val/test/camp: DataFrames with y_true, score."""
    aucs, _ = W.bal(camp.y_true.values, camp.score.values)
    y, p = camp.y_true.values, camp.score.values; ca, ct = np.where(y == 1)[0], np.where(y == 0)[0]; ors = []
    for s in range(100):
        idx = np.concatenate([np.random.RandomState(s).choice(ca, size=len(ct), replace=False), ct]); ors.append(W.or_q(y[idx], p[idx]))
    ors = np.array(ors)
    return {"GACRS_val_AUROC": roc_auc_score(val.y_true, val.score) if val is not None else np.nan,
            "GACRS_test_AUROC": roc_auc_score(test.y_true, test.score), "GACRS_test_OR": W.or_q(test.y_true.values, test.score.values),
            "GACRS_test_P": welch(test.y_true, test.score),
            "CAMP_Balanced_AUROC": aucs.mean(), "CAMP_Balanced_AUROC_SD": aucs.std(), "CAMP_Balanced_OR": ors[np.isfinite(ors)].mean(),
            "CAMP_only_full_AUROC": roc_auc_score(camp.y_true, camp.score), "CAMP_only_full_P": welch(camp.y_true, camp.score)}


rows = []
# variant-level baselines
for v, f in [(1, "original"), (2, "gacrs_tuned")]:
    Q = pd.read_csv(R / f"09_eval/{f}/prscs_run/data/predictions/prscs_evaluation/prs_predictions.csv")
    for m in ["PRS-CS", "PRS-CSx"]:
        cfg = {"PRS-CS": "phi = auto, EUR LD", "PRS-CSx": "phi = auto, META"}[m]   # software defaults in both procedures (no PRS tuning)
        # with ancestry proportions (main text, Figure 4; CAMP scored on the OneK1K-panel genotypes) and PRS score alone.
        # Covariates = ADMIXTURE K=5 proportions vs 1000 Genomes (AFR, AMR, EAS, EUR, SAS); the notebook config name says "PCs".
        for config, tag, campset, clf in [("PRS + Ancestry PCs", "with ancestry proportions", "CAMP-only (OneK1K)", f"Logistic regression, PRS ({cfg}) + ADMIXTURE ancestry proportions"),
                                          ("PRS only", "PRS only", "CAMP-only (GTEx)", f"PRS score only ({cfg}); no ancestry covariates")]:
            q = Q[(Q.method == m) & (Q.config == config)]
            g = lambda es: q[q.eval_set == es].drop_duplicates("sample_id")
            rows.append({"_v": v, "Category": f"{m} (variant-level baseline, {tag})", "Gene list": "-", "Features": "-", "Classifier": clf,
                         **metrics(g("GACRS Val"), g("GACRS Test"), g(campset))})
    p = pd.read_csv(R / "prs_snp_pt_ptrspanel/evaluation_v2/pt_predictions.csv")
    for panel, camp, lab in [("onek1k", "CAMP-only (OneK1K)", "tissue genotype set"), ("gtex", "CAMP-only (GTEx)", "cell-type genotype set")]:
        g = lambda es: p[(p.method == f"SNP P+T ({panel})") & (p.strategy == ("original" if v == 1 else "gacrs_val")) & (p.eval_set == es)].drop_duplicates("sample_id")
        rows.append({"_v": v, "Category": f"SNP P+T, {lab} (variant-level baseline)", "Gene list": "-", "Features": "-",
                     "Classifier": f"GWAS-weighted SNP score, {'primary' if v == 1 else 'GACRS-only'} threshold", **metrics(g("GACRS Val"), g("GACRS Test"), g(camp))})
# best TWAS P+T single feature (linear only), per version and modality
FS = pd.read_csv(R / "final_comparison/final_comparison_summary.csv")
for r in FS[(FS.approach == "TWAS-P+T") & (FS.threshold == "ALL (best across 4)")].itertuples():
    feat, thr = r.top_feature.split(" [P<"); thr = thr.rstrip("]")
    L = pd.read_csv(H / f"twas_pt/data/predictions/meta_model_{r.modality}__pval-{thr}/individual_ptrs_long.csv")
    L = L[(L.feature == feat) & (L.model == r.top_model)]
    g = lambda c: L[L.cohort == c].drop_duplicates("sample_id") if (L.cohort == c).any() else None
    mm = metrics(g("GACRS_val"), g("GACRS_test"), g("CAMP_only"))
    assert abs(mm["GACRS_test_AUROC"] - r.top_TEST) < 1e-6 and abs(mm["CAMP_Balanced_AUROC"] - r.top_CAMP_BAL) < 1e-6, (feat, mm, r.top_TEST, r.top_CAMP_BAL)
    if np.isnan(mm["GACRS_val_AUROC"]): mm["GACRS_val_AUROC"] = r.top_VAL
    rows.append({"_v": r.version, "Category": f"Single-{'tissue' if r.modality == 'tissue' else 'cell-type'} PTRS (TWAS P+T, linear)", "Gene list": f"TWAS P+T, P < {THR[thr]}",
                 "Features": feat, "Classifier": r.top_model, **mm})
# final models (frozen predictions)
P = pd.read_csv(H / "final_models/final_predictions.csv"); M = pd.read_csv(H / "final_models/final_models.csv")
STAGE = {"single feature": "Single-feature PTRS", "unified PTRS": "Unified PTRS", "unified PTRS + PRS": "Unified PTRS + PRS", "cross-modal": "Cross-modal PTRS + PRS"}
for m in M.itertuples():
    d = P[P.model == m.model]; g = lambda es: d[d.eval_set == es]
    R_, v, cm = W.run_info(m.run)
    if m.stage == "cross-modal": feats = " + ".join(cm["features"])
    elif m.stage == "single feature": feats = m.modality
    else:
        sl = pd.read_csv(R_ / f"data/predictions/meta_model_{m.modality}/shortlist.csv"); feats = f"{len(sl)} {'tissues' if m.modality == 'tissue' else 'cell types'}"
    mod = {"tissue": " (tissue)", "ct": " (cell type)", "tissue+ct": ""}.get(m.modality, " (tissue)" if m.modality[0].isupper() else " (cell type)")
    cat = STAGE[m.stage] + mod + (f", {m.prs}" if isinstance(m.prs, str) and m.prs else "")
    mm = metrics(g("GACRS val"), g("GACRS test"), g("CAMP-only"))
    if abs(mm["CAMP_Balanced_AUROC"] - m.CAMP_BAL_AUC) > 1e-6 or abs(mm["GACRS_test_AUROC"] - m.GACRS_TEST_AUC) > 1e-6:
        print("MISMATCH", m.model, mm["CAMP_Balanced_AUROC"], m.CAMP_BAL_AUC, mm["GACRS_test_AUROC"], m.GACRS_TEST_AUC)
    rows.append({"_v": v, "Category": cat, "Gene list": GL[m.genes.replace("FOCUS∩TWAS-P+T", "FOCUS∩TWAS-P+T")] if m.genes in GL else m.genes, "Features": feats, "Classifier": m.setting, **mm})
S7 = pd.DataFrame(rows)
for v in [1, 2]:
    ref = S7[(S7._v == v) & (S7.Category == "PRS-CSx (variant-level baseline, with ancestry proportions)")].CAMP_Balanced_AUROC.iloc[0]
    S7.loc[S7._v == v, "Delta_CAMP_Balanced_vs_PRS_CSx"] = S7.loc[S7._v == v, "CAMP_Balanced_AUROC"] - ref
S7.insert(0, "Selection", S7._v.map(VER))
S7 = S7.drop(columns="_v")
S7.to_csv(OUT / "S7.csv", index=False)
with pd.option_context("display.width", 250, "display.max_colwidth", 45, "display.float_format", "{:.3f}".format):
    print(S7[["Selection", "Category", "Gene list", "Features", "GACRS_test_AUROC", "CAMP_Balanced_AUROC", "CAMP_only_full_AUROC", "CAMP_only_full_P"]].to_string(index=False))
    print(S3.groupby(["Selection", "Gene list", "Modality"], sort=False).size())
