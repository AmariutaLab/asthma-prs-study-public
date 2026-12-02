#!/usr/bin/env python3
"""R1.1 — expression-prediction accuracy and TWAS statistics on COMMON gene sets (no PTRS scoring needed).
QC in every context = the paper's TWAS QC (HSQ > 0, MODELCV.R2 > 0, non-missing TWAS Z); genes matched by symbol.
  Set A: genes common to GTEx whole blood and GTEx esophagus mucosa                (one correlation per statistic)
  Set B: genes common to whole blood, esophagus mucosa and ALL 17 OneK1K cell types (ranks the 19 contexts)
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import glob, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

T = Path(PROJECT_ROOT + "/TWAS"); H = Path(__file__).resolve().parent


def qc(d):
    for c in ["HSQ", "MODELCV.R2", "TWAS.Z", "TWAS.P", "CHR"]: d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[d["TWAS.P"].notna() & d["TWAS.Z"].notna() & (d.HSQ > 0) & (d["MODELCV.R2"] > 0)].drop_duplicates("ID").set_index("ID")
    return d.assign(chi2=d["TWAS.Z"] ** 2)


ctx = {"GTEx whole blood": qc(pd.read_csv(T / "TWAS_results/twas_whole_blood_all.dat", sep="\t")),
       "GTEx esophagus mucosa": qc(pd.read_csv(T / "TWAS_results/twas_esophagus_mucosa_all.dat", sep="\t"))}
ct = {}
for f in glob.glob(str(T / "TWAS_results_ct/TWAS_metaGWAS_*_chr*.dat")):
    c = re.sub(r"_chr\d+\.dat$", "", f.split("TWAS_metaGWAS_")[1]); ct.setdefault(c, []).append(pd.read_csv(f, sep="\t"))
for c in sorted(ct): ctx[f"OneK1K {c}"] = qc(pd.concat(ct[c]))
wb, em = ctx["GTEx whole blood"], ctx["GTEx esophagus mucosa"]

# ---- Set A
A = sorted(set(wb.index) & set(em.index)); A = [g for g in A if wb.CHR[g] == em.CHR[g]]
a, b = wb.loc[A], em.loc[A]
print(f"SET A — whole blood ∩ esophagus mucosa: {len(A)} genes")
for lab, col in [("cross-validated R2", "MODELCV.R2"), ("cis-heritability", "HSQ")]:
    w = stats.wilcoxon(a[col], b[col])
    print(f"  {lab}: Pearson r = {stats.pearsonr(a[col], b[col])[0]:.3f}, Spearman rho = {stats.spearmanr(a[col], b[col])[0]:.3f}; "
          f"median WB {a[col].median():.3f} vs EM {b[col].median():.3f}; mean WB {a[col].mean():.3f} vs EM {b[col].mean():.3f}; higher in EM for {100 * (b[col] > a[col]).mean():.1f}% of genes (Wilcoxon P = {w.pvalue:.2g})")
sig = (a["TWAS.P"] < 0.05) | (b["TWAS.P"] < 0.05); w = stats.wilcoxon(a.chi2, b.chi2)
print(f"  TWAS Z: Pearson r = {stats.pearsonr(a['TWAS.Z'], b['TWAS.Z'])[0]:.3f}, Spearman rho = {stats.spearmanr(a['TWAS.Z'], b['TWAS.Z'])[0]:.3f}; same sign {100 * (np.sign(a['TWAS.Z']) == np.sign(b['TWAS.Z'])).mean():.1f}% of all genes, "
      f"{100 * (np.sign(a['TWAS.Z'][sig]) == np.sign(b['TWAS.Z'][sig])).mean():.1f}% of the {int(sig.sum())} genes nominally significant in either")
print(f"  TWAS chi-square: mean WB {a.chi2.mean():.2f} vs EM {b.chi2.mean():.2f}; median {a.chi2.median():.2f} vs {b.chi2.median():.2f}; higher in EM for {100 * (b.chi2 > a.chi2).mean():.1f}% (Wilcoxon P = {w.pvalue:.2g}); "
      f"P<0.05: WB {int((a['TWAS.P'] < 0.05).sum())}, EM {int((b['TWAS.P'] < 0.05).sum())}, both {int(((a['TWAS.P'] < 0.05) & (b['TWAS.P'] < 0.05)).sum())}")
pd.DataFrame({"gene": A, "cvR2_WB": a["MODELCV.R2"].values, "cvR2_EM": b["MODELCV.R2"].values, "h2_WB": a.HSQ.values, "h2_EM": b.HSQ.values,
              "Z_WB": a["TWAS.Z"].values, "Z_EM": b["TWAS.Z"].values}).to_csv(H / "setA_wb_em_gene_table.csv", index=False)

# ---- Set B
B = set(A)
for k, d in ctx.items(): B &= set(d.index)
B = sorted(g for g in B if len({d.CHR[g] for d in ctx.values()}) == 1)
print(f"\nSET B — common to whole blood, esophagus mucosa and all 17 OneK1K cell types: {len(B)} genes: {', '.join(B)}")
R2 = pd.DataFrame({k: d.loc[B, "MODELCV.R2"] for k, d in ctx.items()}); Zm = pd.DataFrame({k: d.loc[B, "TWAS.Z"] for k, d in ctx.items()})
rank = pd.DataFrame({"mean_cvR2": R2.mean(), "median_cvR2": R2.median(), "n_genes_best_R2": R2.idxmax(axis=1).value_counts().reindex(R2.columns).fillna(0).astype(int),
                     "mean_TWAS_chi2": (Zm ** 2).mean(), "median_TWAS_chi2": (Zm ** 2).median(),
                     "n_genes_best_chi2": (Zm ** 2).idxmax(axis=1).value_counts().reindex(R2.columns).fillna(0).astype(int),
                     "n_P_lt_0.05": pd.Series({k: int((d.loc[B, "TWAS.P"] < 0.05).sum()) for k, d in ctx.items()})})
rank.to_csv(H / "setB_context_ranking.csv"); R2.to_csv(H / "setB_cvR2_by_gene.csv"); Zm.to_csv(H / "setB_twasZ_by_gene.csv")
with pd.option_context("display.width", 220, "display.float_format", "{:.3f}".format):
    print(rank.sort_values("mean_cvR2", ascending=False).to_string())
    cr = R2.corr(method="spearman"); cz = Zm.corr(method="spearman"); cts = [c for c in R2 if c.startswith("OneK1K")]
    iu = np.triu_indices(len(cts), 1)
    print(f"\n  Spearman of cvR2 across the {len(B)} genes: WB–EM {cr.loc['GTEx whole blood', 'GTEx esophagus mucosa']:.2f}; cell type–WB median {cr.loc[cts, 'GTEx whole blood'].median():.2f} "
          f"(range {cr.loc[cts, 'GTEx whole blood'].min():.2f} to {cr.loc[cts, 'GTEx whole blood'].max():.2f}); cell type–EM median {cr.loc[cts, 'GTEx esophagus mucosa'].median():.2f}; cell type–cell type median {np.median(cr.loc[cts, cts].values[iu]):.2f}")
    print(f"  Spearman of TWAS Z across the {len(B)} genes: WB–EM {cz.loc['GTEx whole blood', 'GTEx esophagus mucosa']:.2f}; cell type–WB median {cz.loc[cts, 'GTEx whole blood'].median():.2f} "
          f"(range {cz.loc[cts, 'GTEx whole blood'].min():.2f} to {cz.loc[cts, 'GTEx whole blood'].max():.2f}); cell type–EM median {cz.loc[cts, 'GTEx esophagus mucosa'].median():.2f}; cell type–cell type median {np.median(cz.loc[cts, cts].values[iu]):.2f}")
# how the common set shrinks with the number of cell types required
cnt = pd.Series({g: sum(g in ctx[k].index for k in ctx if k.startswith("OneK1K")) for g in A})
print("\n  genes in WB ∩ EM that also have a model in at least k cell types: " + ", ".join(f"k={k}: {int((cnt >= k).sum())}" for k in [1, 5, 10, 15, 17]))
