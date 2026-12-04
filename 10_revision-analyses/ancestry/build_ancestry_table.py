#!/usr/bin/env python3
"""R1.5 step 1 — per-sample ancestry covariates + PRE-DECLARED ancestry strata.

Written before any model performance is inspected; uses ancestry + case/control labels only.

Sources (under ANCESTRY_SOURCE_DIR, the data-harmonization and ancestry outputs of steps 02-03):
  PCs        : data-preprocessing/outputs/plink_combined-cohorts-pca/
               1000G_allpop_allchr.merged.{gacrs,camp}_frz10b_allchr.grievous-filt.pca.eigenvec
               (cohort + 2,504 1000G jointly, 10 PCs; axes are cohort-specific -> used within cohort only)
  ADMIXTURE  : K=5 proportions, identical to the 1000G AFR/AMR/EAS/EUR/SAS columns of the PRS-CS
               melt CSVs used in the manuscript (verified: max |diff| = 0)
Evaluation samples / labels: GACRS val (364), train (1090), test (364) from the 09 split files;
CAMP-only (661) from the archived PRS-CS predictions.

Pre-declared strata (fixed here, not tuned on performance):
  GACRS : tertiles of ADMIXTURE AMR proportion, cut-points from all 1,818 GACRS samples
          (GACRS is admixed throughout; EUR<->AMR is the main axis of variation)
  CAMP  : 'EUR-major' (EUR >= 0.5), 'AFR-major' (AFR >= 0.5), 'other' (neither)
  Reporting rule: stratum AUC only if >= 20 cases AND >= 20 controls; otherwise 'not estimable'.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import json
from pathlib import Path

import pandas as pd

HB = Path(os.environ.get("ANCESTRY_SOURCE_DIR", os.path.join(PROJECT_ROOT, "hartwell-asthma")))
R = Path(REVISION_ROOT)
OUT = R / "r15_ancestry"
PCA = {c: HB / f"data-preprocessing/outputs/plink_combined-cohorts-pca/1000G_allpop_allchr.merged.{c}_frz10b_allchr.grievous-filt.pca.eigenvec"
       for c in ("gacrs", "camp")}
MELT = str(R / "prscs_inputs/score/files/03_prscs-prscsx-camp-gtex-onek1k-visualization_{}-data-melt-admixture.csv")
SPLIT = str(R / "prscs_inputs/score/combine/data/updated_pheno_gacrs_{}.txt")
PRED = R / "pre_rescore_snapshot/data/predictions/prscs_evaluation/prs_predictions.csv"
ANC = ["AFR", "AMR", "EAS", "EUR", "SAS"]
MIN_N = 20


def main():
    # ---- samples and labels
    p = pd.read_csv(PRED); p = p[(p.method == "PRS-CS") & (p.config == "PRS only")]
    test = p[p.eval_set == "GACRS Test"].set_index("sample_id").y_true
    val = pd.read_csv(SPLIT.format("val"), sep=" ").set_index("V2").asthma
    tt = pd.read_csv(SPLIT.format("train_test"), sep=" ").set_index("V2").asthma
    camp = p[p.eval_set == "CAMP-only (OneK1K)"].set_index("sample_id").y_true
    lab = pd.concat([
        pd.DataFrame({"cohort": "GACRS", "split": "val", "asthma": val}),
        pd.DataFrame({"cohort": "GACRS", "split": "train", "asthma": tt.drop(test.index)}),
        pd.DataFrame({"cohort": "GACRS", "split": "test", "asthma": test}),
        pd.DataFrame({"cohort": "CAMP", "split": "camp_only", "asthma": camp}),
    ])
    lab.index.name = "sample_id"

    # ---- ADMIXTURE (from the melt CSVs, == K=5 .Q)
    adm = pd.concat([pd.read_csv(MELT.format(k)).drop_duplicates("IID").set_index("IID")
                     for k in ("prscs-gacrs-only", "prscs_camp-1k1k")])
    adm = adm[~adm.index.duplicated()][[f"1000G {a}" for a in ANC]]
    adm.columns = [f"ADMIX_{a}" for a in ANC]

    # ---- PCs (cohort-specific joint PCA with 1000G)
    pcs = pd.concat([pd.read_csv(PCA[c], sep=r"\s+").drop(columns="FID").set_index("IID") for c in PCA])
    pcs = pcs[~pcs.index.str.match(r"^(HG|NA)\d+")]

    t = lab.join(adm, how="left").join(pcs, how="left")
    miss = t[[c for c in t.columns if c.startswith(("ADMIX_", "PC"))]].isna().any(axis=1)
    assert not miss.any(), f"{miss.sum()} samples missing ancestry"

    # ---- pre-declared strata
    g = t.cohort == "GACRS"
    cuts = t.loc[g, "ADMIX_AMR"].quantile([1 / 3, 2 / 3]).tolist()
    t.loc[g, "stratum"] = pd.cut(t.loc[g, "ADMIX_AMR"], [-1, cuts[0], cuts[1], 2],
                                 labels=["AMR T1 (lowest)", "AMR T2", "AMR T3 (highest)"]).astype(str)
    c = t.cohort == "CAMP"
    t.loc[c, "stratum"] = "other"
    t.loc[c & (t.ADMIX_EUR >= 0.5), "stratum"] = "EUR-major"
    t.loc[c & (t.ADMIX_AFR >= 0.5), "stratum"] = "AFR-major"

    t.to_csv(OUT / "ancestry_covariates.csv")
    json.dump({"gacrs_amr_tertile_cutpoints": cuts, "camp_rule": "EUR-major: EUR>=0.5; AFR-major: AFR>=0.5; else other",
               "min_cases_controls_for_auc": MIN_N, "pcs": "cohort+1000G joint PCA, 10 PCs (within-cohort use only)"},
              open(OUT / "strata_definition.json", "w"), indent=1)

    # ---- counts per evaluation set x stratum (labels only, no performance)
    ev = t[t.split.isin(["test", "camp_only"])]
    cnt = ev.groupby(["cohort", "split", "stratum"]).asthma.agg(n="size", cases="sum").reset_index()
    cnt["controls"] = cnt.n - cnt.cases
    cnt["auc_estimable"] = (cnt.cases >= MIN_N) & (cnt.controls >= MIN_N)
    cnt.to_csv(OUT / "strata_counts.csv", index=False)
    print("AMR tertile cut-points (GACRS):", [round(x, 3) for x in cuts])
    print(cnt.to_string(index=False))
    print("\nancestry means by cohort:\n", t.groupby("cohort")[[f"ADMIX_{a}" for a in ANC]].mean().round(3).to_string())


if __name__ == "__main__":
    main()
