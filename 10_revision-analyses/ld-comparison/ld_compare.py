#!/usr/bin/env python3
"""R1.4 — local LD and allele-frequency differences between GACRS and CAMP at the PTRS gene loci of the four
primary-selection (Version 1) features.

SNPs   : cis-window SNPs of each gene's FUSION weight file (export_gene_snps.R), present in both cohorts' genotypes,
         MAF >= 0.01 in both. Samples: analysis samples (GACRS n=1,818; CAMP n=661).
Compare: GACRS vs CAMP at EQUAL sample size (random GACRS subsample of 661) against a sampling-noise baseline of two
         disjoint random GACRS subsamples of 661 (same comparison, no cohort difference). 20 draws, averaged.
Per gene: mean |Δr²| over SNP pairs (all pairs; and pairs with r² >= 0.2 in either set), fraction of pairs with
         |Δr²| > 0.2, mean |Δ allele frequency|, |log2 ratio| of the variance of the gene's PTRS predicted expression
         (score = dosage x PTRS weight, i.e. the scoring actually used).
Outputs: ld_gene_metrics.csv, ld_summary.csv, FigS_LD_GACRS_vs_CAMP.{png,pdf}.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

H = Path(REVISION_ROOT + "/r14_ld"); G = H / "geno"
N_DRAW, N_SUB, SEED = 20, 661, 2026
S = pd.read_csv(H / "gene_snps.tsv.gz", sep="\t")


def load(cohort):
    X, A = [], {}
    for c in range(1, 23):
        f = G / f"{cohort}_chr{c}.raw"
        if not f.exists(): continue
        d = pd.read_csv(f, sep=r"\s+").set_index("IID").iloc[:, 5:]
        snp = [x.rsplit("_", 1)[0] for x in d.columns]; A |= {s: x.rsplit("_", 1)[1] for s, x in zip(snp, d.columns)}
        d.columns = snp; X.append(d.loc[:, ~d.columns.duplicated(keep=False)])
    return pd.concat(X, axis=1), A


Xg, Ag = load("gacrs"); Xc, Ac = load("camp")
common = Xg.columns.intersection(Xc.columns)
# align the counted allele (CAMP flipped to GACRS's counted allele where they differ); drop non-matching alleles
flip = pd.Series({s: Ac[s] != Ag[s] for s in common})
Xc = Xc[common].copy(); Xc.loc[:, flip[flip].index] = 2 - Xc.loc[:, flip[flip].index]
Xg = Xg[common]
print(f"GACRS {Xg.shape}  CAMP {Xc.shape}  flipped {flip.sum()}  missing g {Xg.isna().mean().mean():.4f} c {Xc.isna().mean().mean():.4f}")
Xg = Xg.fillna(Xg.mean()); Xc = Xc.fillna(Xc.mean())
afg, afc = Xg.mean() / 2, Xc.mean() / 2
ok = ((afg.clip(upper=1 - afg) >= 0.01) & (afc.clip(upper=1 - afc) >= 0.01)).pipe(lambda s: s[s].index)
rng = np.random.default_rng(SEED); ng = len(Xg)
draws = []
for _ in range(N_DRAW):
    p = rng.permutation(ng); draws.append((p[:N_SUB], p[N_SUB:2 * N_SUB]))


def r2(M): return np.corrcoef(M, rowvar=False) ** 2


def pair_stats(a, b):
    iu = np.triu_indices_from(a, 1); x, y = a[iu], b[iu]; d = np.abs(x - y); m = np.maximum(x, y) >= 0.2
    return d.mean(), (d[m].mean() if m.any() else np.nan), (d > 0.2).mean()


def wvar(M, w): return np.var(M @ w)


rows = []
for (key, gene), g in S.groupby(["key", "gene"], sort=False):
    g = g[g.snp.isin(ok)].drop_duplicates("snp").sort_values("pos"); s = g.snp.tolist()
    if len(s) < 10: continue
    MG, MC = Xg[s].values, Xc[s].values
    keepv = (MG.std(0) > 0) & (MC.std(0) > 0)
    for (a, b) in draws[:1]: keepv &= (MG[a].std(0) > 0) & (MG[b].std(0) > 0)
    s = [x for x, k in zip(s, keepv) if k]; g = g.set_index("snp").loc[s]; MG, MC = Xg[s].values, Xc[s].values
    # PTRS weights on the GACRS counted allele (weight file allele vs counted allele)
    w = g.weight.fillna(0).values * np.where(g.w_allele.fillna("") == pd.Series(Ag).reindex(s).values, 1, -1)
    rC = r2(MC); cross, base, vr_c, vr_b = [], [], [], []
    for a, b in draws:
        rA, rB = r2(MG[a]), r2(MG[b]); cross.append(pair_stats(rA, rC)); base.append(pair_stats(rA, rB))
        if np.any(w != 0):
            vr_c.append(abs(np.log2(wvar(MC, w) / wvar(MG[a], w)))); vr_b.append(abs(np.log2(wvar(MG[b], w) / wvar(MG[a], w))))
    cross, base = np.nanmean(cross, 0), np.nanmean(base, 0)
    afA = [MG[a].mean(0) / 2 for a, _ in draws]; afB = [MG[b].mean(0) / 2 for _, b in draws]; afC = MC.mean(0) / 2
    rows.append({"key": key, "feature": g.feature.iloc[0], "gene": gene, "chr": int(g.chr.iloc[0]), "n_snps": len(s), "n_weighted": int((w != 0).sum()),
                 "mean_abs_dr2_cross": cross[0], "mean_abs_dr2_base": base[0], "mean_abs_dr2_LDpairs_cross": cross[1], "mean_abs_dr2_LDpairs_base": base[1],
                 "frac_dr2_gt0.2_cross": cross[2], "frac_dr2_gt0.2_base": base[2],
                 "mean_abs_dAF_cross": np.mean([np.abs(x - afC).mean() for x in afA]), "mean_abs_dAF_base": np.mean([np.abs(x - y).mean() for x, y in zip(afA, afB)]),
                 "frac_dAF_gt0.1_cross": np.mean([(np.abs(x - afC) > 0.1).mean() for x in afA]),
                 "abs_log2_PTRSvar_ratio_cross": np.mean(vr_c) if vr_c else np.nan, "abs_log2_PTRSvar_ratio_base": np.mean(vr_b) if vr_b else np.nan})
M = pd.DataFrame(rows); M.to_csv(H / "ld_gene_metrics.csv", index=False)
summ = []
for m in ["mean_abs_dr2", "mean_abs_dr2_LDpairs", "frac_dr2_gt0.2", "mean_abs_dAF", "abs_log2_PTRSvar_ratio"]:
    d = M[[f"{m}_cross", f"{m}_base"]].dropna()
    summ.append({"metric": m, "genes": len(d), "median_cross": d.iloc[:, 0].median(), "median_base": d.iloc[:, 1].median(),
                 "median_ratio": (d.iloc[:, 0] / d.iloc[:, 1]).median(), "genes_cross_gt_base": int((d.iloc[:, 0] > d.iloc[:, 1]).sum()),
                 "wilcoxon_p": wilcoxon(d.iloc[:, 0], d.iloc[:, 1]).pvalue})
summ = pd.DataFrame(summ); summ.to_csv(H / "ld_summary.csv", index=False)
with pd.option_context("display.width", 250, "display.float_format", "{:.4g}".format):
    print(summ.to_string(index=False)); print()
    print(M.sort_values("mean_abs_dr2_LDpairs_cross", ascending=False).head(15).to_string(index=False))
    print(M[M.gene.isin(["ENSG00000108306.11", "BTN3A2"])].to_string(index=False))
