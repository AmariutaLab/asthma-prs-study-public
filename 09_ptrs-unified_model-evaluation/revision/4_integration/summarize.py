#!/usr/bin/env python3
"""Summarise the wide integration scans and the feature-count ablation.

  wide_selected.csv   per run x stage: setting selected by the version rule (V1 max CAMP-only Bal, V2 max GACRS val)
                      next to the notebook (paper-grid) model from the same run
  wide_top5.csv       top-5 settings per run x stage by the version key
  ablation_summary.csv / ablation_all.csv   3rd-feature ablation: delta vs the pair (paired bootstrap)
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import glob
import json
from pathlib import Path

import pandas as pd

H = Path(REVISION_ROOT + "/v1_paper_pipeline")
W = H / "wide_tuning"; RES = W / "results"
# unified / unified+PRS / cross-modal scans only (R1.3 cross_noprs__ / cross_pt__ files are summarized in r13_final)
A = pd.concat([pd.read_csv(f) for f in glob.glob(str(RES / "*.csv")) if Path(f).name.split("__")[0] in ("unified", "uniprs", "cross")], ignore_index=True)
A.to_csv(W / "wide_all_settings.csv", index=False)


def order(d, key):
    return d.assign(_p=d.params.astype(str)).sort_values([key, "family", "_p"], ascending=[False, True, True], kind="mergesort")


def notebook(run, stage, mv, prs):
    """Paper-grid model selected in the notebook run (same version rule)."""
    P = H / "runs" / run / "data/predictions"
    if stage == "unified":
        s = json.load(open(P / f"meta_model_{mv}/unified_selected.json"))
        return s["method"], s["VAL_AUC"], s["GACRS_AUC"], s["CAMP_ONLY_BAL_AUC"]
    if stage == "unified+PRS":
        a = pd.read_csv(P / f"integrated_ptrs_prs_{mv}/all_results.csv"); ap = f"Unified PTRS + {prs}"
    else:
        a = pd.read_csv(P / "integrated_ptrs_prs_combined/all_results.csv"); ap = "Direct"
        a = a[a.Method.str.startswith(f"Direct ({prs})")]
    es = "CAMP-only Balanced" if run.endswith("1") else "GACRS Val"
    b = a[(a.Approach == ap) & (a.Eval_Set == es)].sort_values("AUC", ascending=False).iloc[0]
    m = a[(a.Approach == ap) & (a.Method == b.Method)].set_index("Eval_Set").AUC
    return b.Method, m.get("GACRS Val"), m.get("GACRS Test"), m.get("CAMP-only Balanced")


sel, top = [], []
for (run, stage, mv, prs), d in A.groupby(["run", "stage", "modality", "prs"], dropna=False):
    v = int(run[-1]); key = "CAMP_BAL_AUC" if v == 1 else "VAL_AUC"
    o = order(d, key); s = o.iloc[0]
    nm, nv, nt, nc = notebook(run, stage, mv, prs)
    sel.append({"version": v, "genes": "FOCUS" if run.startswith("focus") else "FOCUS∩TWAS-P+T", "stage": stage, "modality": mv,
                "prs": prs, "n_settings": len(d), "wide_selected": f"{s.family} {s.params}", "wide_VAL": s.VAL_AUC,
                "wide_TEST": s.GACRS_TEST_AUC, "wide_CAMP_BAL": s.CAMP_BAL_AUC, "wide_CAMP_BAL_SD": s.CAMP_BAL_SD,
                "notebook_model": nm, "nb_VAL": nv, "nb_TEST": nt, "nb_CAMP_BAL": nc,
                "max_CAMP_BAL_any_setting": d.CAMP_BAL_AUC.max(), "median_CAMP_BAL_all_settings": d.CAMP_BAL_AUC.median()})
    top.append(o.head(5)[["run", "stage", "modality", "prs", "family", "params", "INNER_CV_AUC", "VAL_AUC", "GACRS_TEST_AUC", "CAMP_BAL_AUC", "CAMP_BAL_SD"]])
S = pd.DataFrame(sel).sort_values(["version", "genes", "stage", "modality", "prs"]); S.to_csv(W / "wide_selected.csv", index=False)
pd.concat(top).to_csv(W / "wide_top5.csv", index=False)

ab = [pd.read_csv(f) for f in glob.glob(str(RES / "ablation__*.csv"))]
if ab:
    B = pd.concat(ab, ignore_index=True); B.to_csv(W / "ablation_all.csv", index=False)
    X = B[B.third_feature != "(pair only)"]
    base = B[B.third_feature == "(pair only)"].set_index(["run", "prs"])
    AS = X.groupby(["run", "prs"]).agg(n_third=("third_feature", "size"), mean_dCAMP=("dCAMP_BAL", "mean"),
                                       n_improved=("dCAMP_BAL", lambda s: int((s > 0).sum())),
                                       n_sig_improved=("dCAMP_BAL_lo", lambda s: int((s > 0).sum())),
                                       n_sig_worse=("dCAMP_BAL_hi", lambda s: int((s < 0).sum())),
                                       mean_dVAL=("dVAL", "mean"), mean_dTEST=("dTEST", "mean"),
                                       best_third=("dCAMP_BAL", lambda s: X.loc[s.idxmax(), "third_feature"]), best_d=("dCAMP_BAL", "max")).reset_index()
    AS["integration"] = AS.apply(lambda r: base.loc[(r.run, r.prs), "integration"], axis=1)
    AS["pair_CAMP_BAL"] = AS.apply(lambda r: base.loc[(r.run, r.prs), "CAMP_BAL_AUC"], axis=1)
    AS.to_csv(W / "ablation_summary.csv", index=False)
with pd.option_context("display.width", 280, "display.max_colwidth", 70, "display.float_format", "{:.3f}".format):
    print(S.to_string(index=False))
    if ab: print("\n== ablation ==\n", AS.to_string(index=False))
