#!/usr/bin/env python3
"""Shortlists + per-run input trees for the unified / cross-modal stage (public-code pipeline, revision 2026-10).

Source: final_comparison/final_comparison_per_feature.csv (per-feature candidate pool = original 7 models + tuning
scan [kNN excluded] + per-feature stacking; each row = the setting chosen for that feature by the version's rule).
  Version 1 (paper rule): settings passing GACRS test > 0.53 AND CAMP-only Bal > 0.52; per feature the passing setting
            with the highest CAMP-bal; shortlist ranked by CAMP-bal.
  Version 2 (GACRS-tuned): per feature the setting with the highest GACRS-val AUC; keep VAL > 0.5; ranked by VAL.
FOCUS∩TWAS-P+T: one row per feature at its best threshold (by the version's key), as for TWAS P+T in the paper.
All passing features are kept (no cap).

Writes, for run = {focus,overlap}_v{1,2}:
  runs/<run>/data/predictions/meta_model_<mv>/shortlist.csv     (read by the patched meta notebook)
  runs/<run>/inputs/combine/data/1/ptrs_results-concat_<tag>_<split>/<feat>_results.csv  -> chosen-threshold PTRS
  runs/<run>/inputs/{files, combine/gacrs-only-with-1kg}         -> PRS inputs (read-only symlinks)
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import os
from pathlib import Path

import pandas as pd

R = Path(REVISION_ROOT)
H = R / "v1_paper_pipeline"
F = pd.read_csv(R / "final_comparison/final_comparison_per_feature.csv")
F = F[F.kept]
SPLITS = {"tissue": ("39", ["gacrs_train_test", "gacrs_val", "camp_1k1k"]),
          "ct": ("17CT", ["gacrs_train_test", "gacrs_val", "camp_gtex"])}


def src_dir(approach, thr):
    return R / "09_inputs_fixed/data/1" if approach == "FOCUS" else R / f"09_inputs_overlap/data/{thr}"


def link(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.is_symlink() or dst.exists(): dst.unlink()
    assert src.exists(), src
    os.symlink(src, dst)


summary = []
for approach, tag in [("FOCUS", "focus"), ("FOCUS∩TWAS-P+T", "overlap")]:
    for v in [1, 2]:
        run = H / "runs" / f"{tag}_v{v}"; key = "CAMP_BAL" if v == 1 else "VAL"
        link(R / "prscs_inputs/score/files", run / "inputs/files")
        link(R / "prscs_inputs/score/combine/gacrs-only-with-1kg", run / "inputs/combine/gacrs-only-with-1kg")
        for mv in ["tissue", "ct"]:
            d = F[(F.version == v) & (F.approach == approach) & (F.modality == mv)]
            d = d.sort_values(key, ascending=False).drop_duplicates("feature")   # overlap: best threshold per feature
            sl = pd.DataFrame({"Feature": d.feature, "Model": d.model,
                               "Params": d.params.where(d.source == "tuning scan", ""), "Source": d.source,
                               "Threshold": d.threshold.astype(str), "VAL_AUC": d.VAL, "GACRS_AUC": d.TEST,
                               "CAMP_ONLY_BAL_AUC": d.CAMP_BAL, "CAMP_ONLY_BAL_AUC_std": d.CAMP_BAL_SD})
            sl["Params"] = sl.Params.fillna("")
            out = run / f"data/predictions/meta_model_{mv}"; out.mkdir(parents=True, exist_ok=True)
            sl.to_csv(out / "shortlist.csv", index=False)
            t, splits = SPLITS[mv]
            for r in sl.itertuples():
                for sp in splits:
                    link(src_dir(approach, r.Threshold) / f"ptrs_results-concat_{t}_{sp}" / f"{r.Feature}_results.csv",
                         run / f"inputs/combine/data/1/ptrs_results-concat_{t}_{sp}/{r.Feature}_results.csv")
            top = sl.iloc[0]
            summary.append({"run": run.name, "modality": mv, "n_shortlist": len(sl), "top1": top.Feature,
                            "top1_thr": top.Threshold, "top1_model": f"{top.Model} {top.Params}".strip(),
                            "top1_VAL": top.VAL_AUC, "top1_TEST": top.GACRS_AUC, "top1_CAMP_BAL": top.CAMP_ONLY_BAL_AUC})
S = pd.DataFrame(summary); S.to_csv(H / "shortlist_summary.csv", index=False)
with pd.option_context("display.width", 250, "display.max_colwidth", 90, "display.float_format", "{:.3f}".format):
    print(S.to_string(index=False))
