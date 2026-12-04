#!/usr/bin/env python3
"""R1.1 supporting figure — pairwise correlation across genes between the 17 OneK1K cell types and 2 GTEx tissues:
(A) cross-validated expression-prediction R2, (B) TWAS Z. Each cell uses the genes with a QC-passing expression model
(HSQ > 0, MODELCV.R2 > 0, non-missing TWAS Z) in BOTH contexts of that pair (pairwise-shared genes; n saved per pair),
because only 10 genes are shared by all 19 contexts. Pearson r (Spearman saved alongside)."""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import glob, re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

T = Path(PROJECT_ROOT + "/TWAS"); H = Path(__file__).resolve().parent


def qc(d):
    for c in ["HSQ", "MODELCV.R2", "TWAS.Z", "TWAS.P"]: d[c] = pd.to_numeric(d[c], errors="coerce")
    return d[d["TWAS.P"].notna() & d["TWAS.Z"].notna() & (d.HSQ > 0) & (d["MODELCV.R2"] > 0)].drop_duplicates("ID").set_index("ID")


ct = {}
for f in glob.glob(str(T / "TWAS_results_ct/TWAS_metaGWAS_*_chr*.dat")):
    c = re.sub(r"_chr\d+\.dat$", "", f.split("TWAS_metaGWAS_")[1]); ct.setdefault(c, []).append(pd.read_csv(f, sep="\t"))
NAMES = {"cd4_naive": "CD4 naive", "cd4_tcm": "CD4 TCM", "cd4_tem": "CD4 TEM", "cd4_ctl": "CD4 CTL", "treg": "Treg", "cd8_naive": "CD8 naive",
         "cd8_tcm": "CD8 TCM", "cd8_tem": "CD8 TEM", "mait": "MAIT", "gdt": "γδ T", "nk": "NK", "nk_cd56bright": "NK CD56bright",
         "b_naive": "B naive", "b_intermediate": "B intermediate", "b_memory": "B memory", "cd14_mono": "CD14 monocyte", "cd16_mono": "CD16 monocyte"}
ctx = {"GTEx whole blood": qc(pd.read_csv(T / "TWAS_results/twas_whole_blood_all.dat", sep="\t")),
       "GTEx esophagus mucosa": qc(pd.read_csv(T / "TWAS_results/twas_esophagus_mucosa_all.dat", sep="\t"))}
for k, lab in NAMES.items(): ctx[lab] = qc(pd.concat(ct[k]))
L = list(ctx); n = len(L)
out = {k: pd.DataFrame(np.nan, index=L, columns=L) for k in ["r_R2", "rho_R2", "r_Z", "rho_Z", "n_genes"]}
for i, a in enumerate(L):
    for j, b in enumerate(L):
        g = ctx[a].index.intersection(ctx[b].index); out["n_genes"].loc[a, b] = len(g)
        if i == j or len(g) < 10: continue
        x, y = ctx[a].loc[g], ctx[b].loc[g]
        out["r_R2"].loc[a, b] = np.corrcoef(x["MODELCV.R2"], y["MODELCV.R2"])[0, 1]; out["rho_R2"].loc[a, b] = x["MODELCV.R2"].corr(y["MODELCV.R2"], method="spearman")
        out["r_Z"].loc[a, b] = np.corrcoef(x["TWAS.Z"], y["TWAS.Z"])[0, 1]; out["rho_Z"].loc[a, b] = x["TWAS.Z"].corr(y["TWAS.Z"], method="spearman")
for k, d in out.items(): d.to_csv(H / f"pairwise_{k}.csv")

INK, SUB, SURF = "#0b0b0b", "#52514e", "#fcfcfb"
cmap = LinearSegmentedColormap.from_list("div", ["#d03b3b", "#f0efec", "#1c5cab"])   # red <-> neutral gray <-> blue
cmap.set_bad("#ffffff")
fig, axes = plt.subplots(1, 2, figsize=(15.5, 7.6), dpi=200); fig.patch.set_facecolor(SURF)
for ax, key, title in [(axes[0], "r_R2", "A  Expression-prediction accuracy (cross-validated R²)"), (axes[1], "r_Z", "B  Asthma TWAS z-scores")]:
    M = out[key].values.astype(float)
    im = ax.imshow(np.ma.masked_invalid(M), cmap=cmap, vmin=-1, vmax=1)
    for i in range(n):
        for j in range(n):
            if i == j: continue
            v = M[i, j]; ax.text(j, i, f"{v:.2f}".replace("0.", ".").replace("-.", "−."), ha="center", va="center", fontsize=6.2, color="#ffffff" if abs(v) > 0.62 else INK)
    ax.set_xticks(range(n)); ax.set_yticks(range(n)); ax.set_xticklabels(L, rotation=60, ha="right", fontsize=8, color=INK); ax.set_yticklabels(L, fontsize=8, color=INK)
    for k in [1.5]: ax.axhline(k, color=SURF, lw=3); ax.axvline(k, color=SURF, lw=3)       # separate the 2 bulk tissues from cell types
    ax.set_xticks(np.arange(-.5, n, 1), minor=True); ax.set_yticks(np.arange(-.5, n, 1), minor=True); ax.grid(which="minor", color=SURF, lw=1.2)
    ax.tick_params(which="both", length=0); [s.set_visible(False) for s in ax.spines.values()]
    ax.set_title(title, loc="left", fontsize=11, fontweight="bold", color=INK, pad=10)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02); cb.set_label("Pearson r across shared genes", fontsize=8.5, color=SUB); cb.ax.tick_params(labelsize=8, colors=SUB); cb.outline.set_visible(False)
ng = out["n_genes"].values; iu = np.triu_indices(n, 1)
fig.text(0.012, 0.012, f"Each cell: correlation across the genes with an expression model in both contexts (pairwise-shared genes; {int(ng[iu].min())}–{int(ng[iu].max())} genes per pair, "
         f"3,078 for whole blood–esophagus mucosa). Only 10 genes are shared by all 19 contexts.", fontsize=8.2, color=SUB)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(H / "FigS_pairwise_correlation_heatmaps.png", facecolor=SURF); fig.savefig(H / "FigS_pairwise_correlation_heatmaps.pdf", facecolor=SURF)

cts = L[2:]; iu2 = np.triu_indices(len(cts), 1)
for key, lab in [("r_R2", "R2"), ("r_Z", "TWAS Z")]:
    d = out[key]
    print(f"{lab}: WB–EM {d.loc[L[0], L[1]]:.2f} | cell type–WB median {d.loc[cts, L[0]].median():.2f} (range {d.loc[cts, L[0]].min():.2f} to {d.loc[cts, L[0]].max():.2f}) | "
          f"cell type–EM median {d.loc[cts, L[1]].median():.2f} (range {d.loc[cts, L[1]].min():.2f} to {d.loc[cts, L[1]].max():.2f}) | "
          f"cell type–cell type median {np.median(d.loc[cts, cts].values[iu2]):.2f} (range {d.loc[cts, cts].values[iu2].min():.2f} to {d.loc[cts, cts].values[iu2].max():.2f})")
print("genes per pair: cell type–WB", int(out['n_genes'].loc[cts, L[0]].min()), "-", int(out['n_genes'].loc[cts, L[0]].max()), "| cell type–EM", int(out['n_genes'].loc[cts, L[1]].min()), "-", int(out['n_genes'].loc[cts, L[1]].max()),
      "| cell type–cell type", int(out['n_genes'].loc[cts, cts].values[iu2].min()), "-", int(out['n_genes'].loc[cts, cts].values[iu2].max()))
