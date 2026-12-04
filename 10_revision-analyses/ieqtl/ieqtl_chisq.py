#!/usr/bin/env python3
"""GTEx v8 whole-blood neutrophil cell-type interaction eQTLs (Kim-Hellmuth et al. 2020): per-gene chi-square of the
top interaction variant, compared between gene groups relevant to this study.
File: one row per gene = the top ieQTL variant (pval_gi), with genotype main effect (b_g), interaction effect (b_gi).
chi2_interaction = (b_gi / b_gi_se)^2 ;  chi2_genotype = (b_g / b_g_se)^2  (1 d.f. each).
Groups: all genes tested; genes with a QC-passing whole-blood FUSION expression model (this study's TWAS set);
whole-blood TWAS genes associated with asthma (FDR 5% and nominal P < 0.05); other modelled genes.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

H = Path(__file__).resolve().parent; T = Path(PROJECT_ROOT + "/TWAS")
d = pd.read_csv(H / "GTEx_Analysis_v8_ieQTL/Whole_Blood.Neutrophils.ieQTL.eigenMT.annotated.txt.gz", sep="\t")
d["ensg"] = d.gene_id.str.replace(r"\.\d+$", "", regex=True)
d["chi2_interaction"] = (d.b_gi / d.b_gi_se) ** 2; d["chi2_genotype"] = (d.b_g / d.b_g_se) ** 2
d["ieQTL_FDR05"] = d.pval_adj_bh < 0.05
t = pd.read_csv(T / "TWAS_results/twas_whole_blood_all.dat", sep="\t")
for c in ["HSQ", "MODELCV.R2", "TWAS.Z", "TWAS.P"]: t[c] = pd.to_numeric(t[c], errors="coerce")
t = t[t["TWAS.P"].notna() & (t.HSQ > 0) & (t["MODELCV.R2"] > 0)].drop_duplicates("ID")
t["ensg"] = t.FILE.str.extract(r"\.(ENSG\d+)\.\d+\.wgt\.RDat$")[0]
t["fdr"] = stats.false_discovery_control(t["TWAS.P"].values, method="bh")
d = d.merge(t[["ensg", "TWAS.Z", "TWAS.P", "fdr", "MODELCV.R2", "HSQ"]], on="ensg", how="left")
d["group"] = np.select([d["TWAS.P"].isna(), d.fdr < 0.05, d["TWAS.P"] < 0.05], ["no whole-blood expression model", "asthma TWAS gene (FDR 5%)", "asthma TWAS gene (nominal only)"], "modelled, not asthma-associated")
d.to_csv(H / "whole_blood_neutrophil_ieqtl_per_gene.csv", index=False)
G = {"all genes tested": d, "with whole-blood expression model": d[d["TWAS.P"].notna()], "asthma TWAS genes (FDR 5%)": d[d.fdr < 0.05],
     "asthma TWAS genes (nominal P<0.05)": d[d["TWAS.P"] < 0.05], "modelled, not asthma-associated (P>=0.05)": d[d["TWAS.P"] >= 0.05],
     "no whole-blood expression model": d[d["TWAS.P"].isna()]}
rows = []
for k, g in G.items():
    rows.append({"group": k, "n_genes": len(g), "median_chi2_interaction": g.chi2_interaction.median(), "mean_chi2_interaction": g.chi2_interaction.mean(),
                 "pct_chi2_int_gt_20": 100 * (g.chi2_interaction > 20).mean(), "n_ieQTL_FDR05": int(g.ieQTL_FDR05.sum()), "pct_ieQTL_FDR05": 100 * g.ieQTL_FDR05.mean(),
                 "median_chi2_genotype": g.chi2_genotype.median()})
S = pd.DataFrame(rows); S.to_csv(H / "ieqtl_chisq_summary.csv", index=False)
a, b = G["asthma TWAS genes (FDR 5%)"], G["modelled, not asthma-associated (P>=0.05)"]
a2 = G["asthma TWAS genes (nominal P<0.05)"]
mw = stats.mannwhitneyu(a.chi2_interaction, b.chi2_interaction); ks = stats.ks_2samp(a.chi2_interaction, b.chi2_interaction)
mw2 = stats.mannwhitneyu(a2.chi2_interaction, b.chi2_interaction); ks2 = stats.ks_2samp(a2.chi2_interaction, b.chi2_interaction)
fe = stats.fisher_exact([[a.ieQTL_FDR05.sum(), (~a.ieQTL_FDR05).sum()], [b.ieQTL_FDR05.sum(), (~b.ieQTL_FDR05).sum()]])
m = d[d["TWAS.P"].notna()]
with pd.option_context("display.width", 220, "display.float_format", "{:.2f}".format):
    print(f"genes in ieQTL file: {len(d)}; whole-blood QC model genes: {len(t)}; matched: {int(d['TWAS.P'].notna().sum())}")
    print(S.to_string(index=False))
    print(f"\nasthma TWAS (FDR 5%) vs non-associated modelled genes — interaction chi2: Mann-Whitney P = {mw.pvalue:.3g}; KS D = {ks.statistic:.3f}, P = {ks.pvalue:.3g}")
    print(f"asthma TWAS (nominal) vs non-associated — Mann-Whitney P = {mw2.pvalue:.3g}; KS D = {ks2.statistic:.3f}, P = {ks2.pvalue:.3g}")
    print(f"ieQTL (FDR 5%) enrichment among asthma TWAS (FDR 5%) genes: OR = {fe.statistic:.2f}, Fisher P = {fe.pvalue:.3g}")
    print(f"Spearman, interaction chi2 vs |TWAS Z| among modelled genes: rho = {stats.spearmanr(m.chi2_interaction, m['TWAS.Z'].abs())[0]:.3f}, P = {stats.spearmanr(m.chi2_interaction, m['TWAS.Z'].abs())[1]:.3g}")
    print(f"Spearman, interaction chi2 vs genotype chi2 (all genes): rho = {stats.spearmanr(d.chi2_interaction, d.chi2_genotype)[0]:.3f}")
