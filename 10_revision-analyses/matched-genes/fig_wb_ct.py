#!/usr/bin/env python3
"""Revision round 2, comment 2: draft figures for the whole blood vs OneK1K cell-type matched-gene comparison.
  FigS_wb_ct_forest      paired ΔAUROC (cell type − whole blood) for all 17 pairs x 2 gene sets, GACRS-test | CAMP-Balanced
  FigS_wb_ct_highlight   AUROC of whole blood vs cell type for the cell types the paper highlights (mait, cd4_ctl: cell-type features of the final cross-modal models)
                         and the two nominally significant pairs (cd8_naive, treg)
Gene set colour: blue = all matched genes, orange = matched genes in either FOCUS credible set (validated palette)."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

H = Path(__file__).resolve().parent; OUT = H / "figures"; OUT.mkdir(exist_ok=True)
A = pd.read_csv(H / "wb_ct_ptrs_auc.csv"); P = pd.read_csv(H / "wb_ct_paired.csv"); C = pd.read_csv(H / "wb_ct_gene_counts.csv").set_index("cell_type")
GS = {"all QC-matched genes": ("All matched genes", "#2a78d6"), "matched genes in either FOCUS credible set": ("FOCUS credible-set genes", "#eb6834")}
WB = "#7a7974"; INK = "#0b0b0b"; INK2 = "#52514e"; GRID = "#e4e3df"
NAME = {"b_intermediate": "B intermediate", "b_memory": "B memory", "b_naive": "B naive", "cd14_mono": "CD14 monocyte",
        "cd16_mono": "CD16 monocyte", "cd4_ctl": "CD4 CTL", "cd4_naive": "CD4 naive", "cd4_tcm": "CD4 TCM", "cd4_tem": "CD4 TEM",
        "cd8_naive": "CD8 naive", "cd8_tcm": "CD8 TCM", "cd8_tem": "CD8 TEM", "gdt": "γδ T", "mait": "MAIT", "nk": "NK",
        "nk_cd56bright": "NK CD56bright", "treg": "Treg"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11.5, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300})
COH = [("GACRS-test", "dTEST_CT_minus_WB", "dTEST_lo", "dTEST_hi"), ("CAMP-Balanced", "dCAMP_BAL_CT_minus_WB", "dCAMP_BAL_lo", "dCAMP_BAL_hi")]


def save(fig, name):
    for ext in ("png", "pdf"): fig.savefig(OUT / f"{name}.{ext}", bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- forest
order = (P[P.gene_set == "all QC-matched genes"].set_index("cell_type")[["dTEST_CT_minus_WB", "dCAMP_BAL_CT_minus_WB"]].mean(axis=1).sort_values().index)
y = {ct: i for i, ct in enumerate(order)}
fig, axes = plt.subplots(1, 2, figsize=(8.6, 8.0), sharey=True, gridspec_kw={"wspace": 0.08})
for ax, (lab, d, lo, hi) in zip(axes, COH):
    ax.axvline(0, color=INK2, lw=1, ls=(0, (3, 2)), zorder=1)
    for k, (gs, (gl, col)) in enumerate(GS.items()):
        for p in P[P.gene_set == gs].itertuples(index=False):
            yy = y[p.cell_type] + (0.17 if k == 0 else -0.17); sig = getattr(p, lo) > 0 or getattr(p, hi) < 0
            ax.plot([getattr(p, lo), getattr(p, hi)], [yy, yy], color=col, lw=2, solid_capstyle="round", zorder=2)
            ax.plot(getattr(p, d), yy, "o", ms=7.5, color=col, mec="white", mew=1.2, zorder=3)
            if sig: ax.annotate("*", (getattr(p, hi), yy), xytext=(4, -5), textcoords="offset points", color=INK, fontsize=15, fontweight="bold")
    ax.set_title(lab, fontsize=13, color=INK, fontweight="bold", loc="left", pad=22)
    ax.set_xlim(-0.22, 0.22); ax.set_xticks([-0.2, -0.1, 0, 0.1, 0.2])
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True); ax.tick_params(axis="y", length=0)
    ax.set_xlabel("ΔAUROC, cell type − whole blood")
    ax.text(0.98, 1.005, "cell type better →", transform=ax.transAxes, ha="right", va="bottom", color=INK2, fontsize=10.5)
    ax.text(0.02, 1.005, "← whole blood better", transform=ax.transAxes, ha="left", va="bottom", color=INK2, fontsize=10.5)
axes[0].set_yticks(range(len(order))); axes[0].set_yticklabels([f"{NAME[c]}  ({C.n_matched[c]} | {C.n_focus_either[c]})" for c in order])
axes[0].set_ylim(-0.7, len(order) - 0.3)
handles = [Line2D([], [], color=col, marker="o", mec="white", lw=1.6, ms=6, label=gl) for gl, col in GS.values()]
fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.55, 0.035), ncol=2, frameon=False)
fig.text(0.55, -0.025, "Genes per pair in brackets (all matched | FOCUS). Whiskers: 95% intervals. * interval excludes 0 (unadjusted).",
         ha="center", va="top", color=INK2, fontsize=10)
save(fig, "FigS_wb_ct_forest")

# ---------------------------------------------------------------- highlight
SEL = ["mait", "cd4_ctl", "cd8_naive", "treg"]
rows = [(ct, gs) for ct in SEL for gs in GS]
fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.8), sharey=True, gridspec_kw={"wspace": 0.08})
for ax, (lab, col_auc) in zip(axes, [("GACRS-test", "TEST"), ("CAMP-Balanced", "CAMP_BAL")]):
    ax.axvline(0.5, color=INK2, lw=1, ls=(0, (3, 2)), zorder=1)
    for i, (ct, gs) in enumerate(rows):
        yy = len(rows) - 1 - i - (0.35 if gs != "all QC-matched genes" else 0) + (i // 2) * 0  # gene sets adjacent per cell type
        a = A[(A.cell_type == ct) & (A.gene_set == gs)]; w = a[a.context == "whole blood"].iloc[0]; c = a[a.context == ct].iloc[0]
        gcol = GS[gs][1]; yy = -(SEL.index(ct) * 2.6 + (0 if gs == "all QC-matched genes" else 1))
        ax.plot([w[col_auc], c[col_auc]], [yy, yy], color=GRID, lw=3, zorder=1, solid_capstyle="round")
        ax.plot(w[col_auc], yy, "s", ms=8.5, color=WB, mec="white", mew=1.2, zorder=3)
        ax.plot(c[col_auc], yy, "o", ms=9, color=gcol, mec="white", mew=1.2, zorder=3)
        p = P[(P.cell_type == ct) & (P.gene_set == gs)].iloc[0]
        dd, lo, hi = (p.dTEST_CT_minus_WB, p.dTEST_lo, p.dTEST_hi) if col_auc == "TEST" else (p.dCAMP_BAL_CT_minus_WB, p.dCAMP_BAL_lo, p.dCAMP_BAL_hi)
        sig = lo > 0 or hi < 0
        ax.text(0.678, yy, f"Δ {dd:+.3f}{' *' if sig else ''}".replace("-", "−"), va="center", ha="right", fontsize=10.5,
                color=INK, fontweight="bold" if sig else "normal")
    ax.set_title(lab, fontsize=13, color=INK, fontweight="bold", loc="left")
    ax.set_xlim(0.40, 0.68); ax.set_xticks([0.4, 0.45, 0.5, 0.55, 0.6])
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True); ax.tick_params(axis="y", length=0)
    ax.set_xlabel("AUROC (0.5 = chance)")
ticks = [-(SEL.index(ct) * 2.6 + (0 if gs == "all QC-matched genes" else 1)) for ct, gs in rows]
axes[0].set_yticks(ticks)
axes[0].set_yticklabels([f"{NAME[ct]}, {'all matched' if gs == 'all QC-matched genes' else 'FOCUS'} ({C.n_matched[ct] if gs == 'all QC-matched genes' else C.n_focus_either[ct]})" for ct, gs in rows])
handles = [Line2D([], [], color=WB, marker="s", ls="", ms=8.5, mec="white", label="Whole blood (same genes)")] + \
          [Line2D([], [], color=col, marker="o", ls="", ms=9, mec="white", label=f"Cell type, {gl.replace('All', 'all')}") for gl, col in GS.values()]
fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.55, -0.02), ncol=3, frameon=False, fontsize=10.5)
fig.text(0.55, -0.115, "MAIT, CD4 CTL: cell-type features of the final cross-modal models. CD8 naive, Treg: the two pairs with an interval excluding 0. * unadjusted.",
         ha="center", va="top", color=INK2, fontsize=10)
save(fig, "FigS_wb_ct_highlight")
print(sorted(p.name for p in OUT.iterdir()))
