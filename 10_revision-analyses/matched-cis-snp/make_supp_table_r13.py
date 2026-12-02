#!/usr/bin/env python3
"""Supplementary Table (R1.3): PTRS vs SNP-level P+T scores built from the same genes.
Input: r13_final_results.csv, r13_final_snp_coverage.csv, final_features.tsv, genome-wide P+T SNP counts (R1.2).
Output: SuppTable_R13_PTRS_vs_SNP.csv (one row per feature x score; Panel A = Version 1, Panel B = Version 2)
        SuppTable_R13_PTRS_vs_SNP.md  (formatted preview) + summary counts printed.
Single features only; the tissue + cell-type pair results are summarised in the footnote.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
from pathlib import Path

import pandas as pd

R = Path(REVISION_ROOT); H = R / "r13_final"
T = pd.read_csv(H / "r13_final_results.csv"); T = T[~T.unit.str.startswith("PAIR")]
F = pd.read_csv(H / "final_features.tsv", sep="\t")
COV = pd.read_csv(H / "r13_final_snp_coverage.csv").set_index(["key", "set"])
GW = {p: pd.read_csv(R / f"prs_snp_pt_ptrspanel/{p}/pt_nsnp_by_threshold.tsv", sep="\t", index_col=0).n_snps for p in ["onek1k", "gtex"]}

NICE = {"Esophagus_Muscularis": "Esophagus muscularis", "Esophagus_Mucosa": "Esophagus mucosa", "Brain_Substantia_nigra": "Brain substantia nigra",
        "Adipose_Visceral_Omentum": "Adipose visceral omentum", "mait": "MAIT", "cd4_tem": "CD4 TEM", "cd4_ctl": "CD4 CTL", "cd8_tcm": "CD8 TCM"}
SCORES = [("cis-window SNP P+T", "Cis-window P+T", "window"),
          ("eQTL-significant SNP P+T (Bonferroni)", "eQTL-restricted P+T (Bonferroni)", "eqtl_bonf"),
          ("eQTL-significant SNP P+T (P<1e-3)", "eQTL-restricted P+T (P<10^-3)", "eqtl_p1e3"),
          ("genome-wide SNP P+T", "Genome-wide P+T", None)]


def thr(t):
    if not isinstance(t, str): return ""
    v = float(t[1:].replace("_", ".")); return "1" if v == 1 else f"{v:.0e}".replace("e-0", "e-")


def ci(d, lo, hi): return f"{d:+.3f} ({lo:+.3f}, {hi:+.3f})"


def p(x): return f"{x:.2g}" if x >= 0.001 else f"{x:.1e}"


rows = []
for f in F.itertuples():
    u = T[(T.run == f.run) & T.unit.str.startswith(f.feature + " (")].set_index("model")
    v = int(f.run[-1]); genes = "FOCUS" if f.run.startswith("focus") else "FOCUS∩TWAS-P+T"
    base = {"Panel": "A: two-cohort selection (primary)" if v == 1 else "B: GACRS-only selection",
            "Gene set": genes, "Feature": f"{NICE[f.feature]} ({'tissue' if f.modality == 'tissue' else 'cell type'})", "Genes (n)": f.n_genes}
    pt = u.loc["PTRS"]
    rows.append({**base, "Score": "PTRS", "P+T threshold": "", "Index SNPs (n)": "",
                 "GACRS test AUROC": f"{pt.TEST:.3f}", "CAMP-Bal AUROC": f"{pt.CAMP_BAL:.3f} ± {pt.CAMP_BAL_SD:.3f}"})
    for m, lab, s in SCORES:
        r, c = u.loc[m], u.loc[f"{m} + PTRS"]
        n = int(r.n_snps) if s else int(GW[f.panel][r.threshold])
        rows.append({**base, "Score": lab, "P+T threshold": thr(r.threshold), "Index SNPs (n)": n,
                     "GACRS test AUROC": f"{r.TEST:.3f}", "CAMP-Bal AUROC": f"{r.CAMP_BAL:.3f} ± {r.CAMP_BAL_SD:.3f}",
                     "ΔCAMP-Bal, SNP score − PTRS (95% interval)": ci(r.vsPTRS_dCAMP_BAL, r.vsPTRS_dCAMP_BAL_lo, r.vsPTRS_dCAMP_BAL_hi),
                     "CAMP-Bal AUROC, SNP score + PTRS": f"{c.CAMP_BAL:.3f} ± {c.CAMP_BAL_SD:.3f}",
                     "ΔCAMP-Bal from adding PTRS (95% interval)": ci(c.PTRS_adds_dCAMP_BAL, c.PTRS_adds_dCAMP_BAL_lo, c.PTRS_adds_dCAMP_BAL_hi),
                     "ΔGACRS test from adding PTRS (95% CI)": ci(c.PTRS_adds_dTEST, c.PTRS_adds_dTEST_lo, c.PTRS_adds_dTEST_hi),
                     "LRT P, PTRS | SNP score (CAMP)": p(c.LRT_p_PTRS_given_SNP_CAMP), "LRT P, SNP score | PTRS (CAMP)": p(c.LRT_p_SNP_given_PTRS_CAMP),
                     "LRT P, PTRS | SNP score (GACRS test)": p(c.LRT_p_PTRS_given_SNP_TEST), "LRT P, SNP score | PTRS (GACRS test)": p(c.LRT_p_SNP_given_PTRS_TEST),
                     "Cis-window / eQTL SNPs before clumping (n)": int(COV.loc[(f.key, s), "snps_shared_with_GWAS_LDref_genotypes"]) if s else ""})
O = pd.DataFrame(rows).fillna("").sort_values(["Panel"], kind="mergesort")
O.to_csv(H / "SuppTable_R13_PTRS_vs_SNP.csv", index=False)
with open(H / "SuppTable_R13_PTRS_vs_SNP.md", "w") as fh:
    for pn, g in O.groupby("Panel"):
        g = g.drop(columns="Panel").astype(str)
        fh.write(f"\n### Panel {pn}\n\n| " + " | ".join(g.columns) + " |\n|" + "---|" * g.shape[1] + "\n")
        fh.writelines("| " + " | ".join(r) + " |\n" for r in g.values)
print(O.drop(columns=[c for c in O if "GACRS test)" in c or "before clumping" in c]).to_string(index=False))
