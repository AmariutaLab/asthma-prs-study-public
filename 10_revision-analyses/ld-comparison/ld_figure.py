#!/usr/bin/env python3
"""Supplementary Figure (R1.4): LD r² at PTRS gene loci in GACRS vs CAMP, against a within-GACRS sampling baseline.
Loci (pre-specified rule, not chosen by size of difference): BTN3A2 (shared by both primary cell-type features, MAIT and
CD4 CTL) and the Esophagus muscularis gene with the median GACRS–CAMP difference. Heatmaps use n = 661 per set and
SNPs with MAF >= 0.05 in both cohorts. Panel c: per-gene mean |Δr²| over SNP pairs with r² >= 0.2 in either set.

Column 2: |Δr²| between GACRS and CAMP (upper) and between two disjoint GACRS subsamples (lower; sampling noise).
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import sys
from pathlib import Path

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

H = Path(REVISION_ROOT + "/r14_ld")
sys.argv = ["x"]; exec(open(H / "ld_compare.py").read().split("rng = np.random")[0])
M = pd.read_csv(H / "ld_gene_metrics.csv"); K = pd.read_csv(H / "ld_vs_1kg_metrics.csv")
em = M[M.feature == "Esophagus_Muscularis"].sort_values("mean_abs_dr2_LDpairs_cross"); med = em.iloc[len(em) // 2]
loci = [("mait", "BTN3A2", "BTN3A2 (MAIT, CD4 CTL)"), ("Esophagus_Muscularis", med.gene, f"{med.gene.split('.')[0]} (Esophagus muscularis; median locus)")]
rng = np.random.default_rng(2026); p = rng.permutation(len(Xg)); A_, B_ = p[:661], p[661:1322]


def split(a, b):
    """upper triangle = a, lower triangle = b"""
    out = np.triu(a, 1) + np.tril(b, -1); np.fill_diagonal(out, np.nan); return out


LETTERS = []   # (axes, letter): bold panel letters placed after layout
fig = plt.figure(figsize=(11, 10.5)); gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.8], hspace=0.45, wspace=0.3)
for i, (feat, gene, lab) in enumerate(loci):
    g = S[(S.feature == feat) & (S.gene == gene)].drop_duplicates("snp").sort_values("pos")
    s = [x for x in g.snp if x in ok]
    MG, MC = Xg[s].values, Xc[s].values
    maf = lambda X: np.minimum(X.mean(0) / 2, 1 - X.mean(0) / 2)
    v = (maf(MG) >= 0.05) & (maf(MC) >= 0.05) & (MG[A_].std(0) > 0) & (MG[B_].std(0) > 0)
    rA, rB, rC = (np.corrcoef(X[:, v], rowvar=False) ** 2 for X in (MG[A_], MG[B_], MC))
    pos = g.set_index("snp").loc[s].pos.values[v] / 1e6
    iu = np.triu_indices_from(rA, 1); m = lambda a, b: np.maximum(a[iu], b[iu]) >= 0.2
    dc, db = np.abs(rA[iu] - rC[iu])[m(rA, rC)].mean(), np.abs(rA[iu] - rB[iu])[m(rA, rB)].mean()
    panels = [(split(rA, rC), "Reds", 1, "LD r²: GACRS (upper) vs CAMP (lower)"),
              (split(np.abs(rA - rC), np.abs(rA - rB)), "Purples", 0.25,
               f"|Δr²|: GACRS vs CAMP (upper; mean {dc:.3f})\nvs two GACRS subsamples (lower; mean {db:.3f})")]
    for j, (mat, cm, vmax, t) in enumerate(panels):
        ax = fig.add_subplot(gs[i, j]); im = ax.imshow(mat, cmap=cm, vmin=0, vmax=vmax, interpolation="nearest")
        ax.plot([0, len(rA) - 1], [0, len(rA) - 1], color="0.4", lw=0.6)
        ax.set_title(f"{lab}\n{t}", fontsize=8.5, loc="left"); LETTERS.append((ax, "abcd"[2 * i + j]))
        tk = np.linspace(0, len(pos) - 1, 4).astype(int); ax.set_xticks(tk); ax.set_xticklabels([f"{pos[k]:.2f}" for k in tk], fontsize=7)
        ax.set_yticks(tk); ax.set_yticklabels([f"{pos[k]:.2f}" for k in tk], fontsize=7); ax.set_xlabel(f"chr{int(g.chr.iloc[0])} position (Mb); {v.sum()} SNPs", fontsize=7.5)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.ax.tick_params(labelsize=7); cb.set_label("r²" if j == 0 else "|Δr²|", fontsize=7.5)
ax = fig.add_subplot(gs[2, :])
series = [("GACRS vs GACRS\n(sampling baseline, n=661)", M.mean_abs_dr2_LDpairs_base),
          ("CAMP EUR-majority vs\n1000G EUR (n=489)", K["CAMP EUR-major vs 1kG EUR"]),
          ("GACRS vs CAMP\n(n=661)", M.mean_abs_dr2_LDpairs_cross),
          ("GACRS (most-EUR) vs\n1000G EUR (n=489)", K["GACRS top-EUR vs 1kG EUR"])]
ax.boxplot([s.values for _, s in series], widths=0.5, showfliers=False, medianprops={"color": "#c0392b"})
for k, (_, s) in enumerate(series):
    ax.scatter(np.full(len(s), k + 1) + np.random.default_rng(k).uniform(-0.15, 0.15, len(s)), s, s=5, color="0.35", alpha=0.5, lw=0)
ax.set_xticks(range(1, 5)); ax.set_xticklabels([l for l, _ in series], fontsize=8)
ax.set_ylabel("Per-gene mean |Δr²|\n(SNP pairs with r² ≥ 0.2)", fontsize=8.5); ax.set_title(f"All {len(M)} PTRS genes of the primary-analysis features", fontsize=9, loc="left"); LETTERS.append((ax, "e"))
# centre panel e under panels a-d (span of the heatmaps incl. colour bars), at 80% of that width
fig.canvas.draw()
heat = [a for a in fig.axes if a is not ax]
x0 = min(a.get_position().x0 for a in heat); x1 = max(a.get_position().x1 for a in heat)
pe = ax.get_position(); w = 0.8 * (x1 - x0); ax.set_position([(x0 + x1) / 2 - w / 2, pe.y0, w, pe.height])
# bold panel letters, left of each title's first line
fig.canvas.draw(); inv = fig.transFigure.inverted()
for a, L in LETTERS:
    bb = inv.transform(a._left_title.get_window_extent())   # titles use loc="left"
    fig.text(bb[0, 0] - 0.008, bb[1, 1], L, fontsize=14, fontweight="bold", ha="right", va="top")
for f in ["png", "pdf"]: fig.savefig(H / f"FigS_LD_GACRS_vs_CAMP.{f}", dpi=300, bbox_inches="tight")
print("loci:", loci)
