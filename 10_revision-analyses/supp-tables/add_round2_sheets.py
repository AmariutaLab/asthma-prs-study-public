#!/usr/bin/env python3
"""Revision round 2 (comment 2): append the whole blood vs OneK1K cell-type matched-gene tables to a copy of
Supplementary_Tables_revised.xlsx (round-1 workbook left unchanged).

  S15  Gene counts, expression prediction, TWAS and FOCUS per pair   <- matched_genes/wb_ct_descriptive.csv
  S16  PTRS discrimination, whole blood vs cell type on identical genes and samples
       (Panel A all matched genes, Panel B matched genes in either FOCUS credible set) <- wb_ct_ptrs_auc.csv, wb_ct_paired.csv
Same house style as S1-S14 (write_workbook.py / add_revision_sheets.py).
Output: Supplementary_Tables_revised_round2.xlsx
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import math
from pathlib import Path

import openpyxl
import pandas as pd
from openpyxl.styles import Alignment, Font, PatternFill

H = Path(REVISION_ROOT + "/supp_tables_rev"); G = H.parent / "matched_genes"
wb = openpyxl.load_workbook(H / "Supplementary_Tables_revised.xlsx")
assert wb.sheetnames[-1] == "S14", wb.sheetnames
HDR_FILL = PatternFill("solid", fgColor="FFD9D9D9")
BOLD = Font(name="Calibri", bold=True); TITLE = Font(name="Calibri", bold=True, size=13); BASE = Font(name="Calibri")
WRAP = Alignment(wrap_text=True, vertical="top")
M = "−"
f3 = lambda x: f"{x + 0.0:.3f}".replace("-0.000", "0.000").replace("-", M)
iv = lambda a, lo, hi: f"{'+' if round(a, 3) >= 0 else M}{abs(a):.3f} ({f3(lo)}, {f3(hi)})"   # S9 style
ci = lambda a, lo, hi: f"{a:.3f} ({lo:.3f}, {hi:.3f})"
pm = lambda m, s: f"{m:.3f} ± {s:.3f}"
fp = lambda p: "<0.0001" if p < 1e-4 else float(f"{p:.2g}")


def sheet(name, title, legend, header, panels, notes, widths):
    ws = wb.create_sheet(name); n = len(header)
    ws.cell(1, 1, title).font = TITLE
    ws.cell(2, 1, legend).alignment = WRAP; ws.cell(2, 1).font = BASE
    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=n)
    ws.row_dimensions[2].height = max(60, 15 * math.ceil(len(legend) / (n * 13)))
    for j, h in enumerate(header, 1):
        x = ws.cell(3, j, h); x.font = BOLD; x.fill = HDR_FILL; x.alignment = Alignment(wrap_text=True, vertical="center")
    r = 4
    for pn, rows in panels:
        if pn: ws.cell(r, 1, pn).font = BOLD; r += 1
        for vals in rows:
            for j, v in enumerate(vals, 1):
                c = ws.cell(r, j, v); c.font = BASE
                if isinstance(v, float): c.number_format = "0.000"
            r += 1
    for t in notes:
        r += 1; ws.cell(r, 1, t).alignment = WRAP; ws.cell(r, 1).font = BASE
        ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=n); ws.row_dimensions[r].height = 15 * math.ceil(len(t) / (n * 13)) + 15
    for j, w in enumerate(widths, 1): ws.column_dimensions[openpyxl.utils.get_column_letter(j)].width = w
    ws.freeze_panes = "A4"


# ---------------------------------------------------------------- S15
D = pd.read_csv(G / "wb_ct_descriptive.csv")
rows = [[d.cell_type, int(d.n_matched), int(d.n_focus_WB), int(d.n_focus_CT), int(d.n_focus_either), int(d.n_focus_both),
         round(d.median_cvR2_WB, 3), round(d.median_cvR2_CT, 3), round(100 * d.frac_cvR2_higher_CT, 1), fp(d.wilcoxon_P_cvR2),
         round(d.rho_cvR2, 3), round(d.r_Z, 3), round(100 * d.sign_concordance_sig_either, 1),
         round(d.rho_PIP_both, 3) if not math.isnan(d.rho_PIP_both) else "NA"] for d in D.itertuples(index=False)]
sheet("S15", "Table S15. Matched-gene comparison of GTEx whole blood with each OneK1K cell type: expression prediction, TWAS and FOCUS",
      "For each of the 17 OneK1K cell types, genes with a QC-passing FUSION expression model (cis-heritability > 0, cross-validated R² > 0, "
      "non-missing TWAS z-score) in both GTEx whole blood and that cell type, matched by gene symbol on the same chromosome. Expression "
      "prediction, TWAS statistics and FOCUS posterior inclusion probabilities (PIPs) are compared on this identical gene set. FOCUS "
      "credible-set genes are counted within the matched genes.",
      ["Cell type", "Matched genes", "FOCUS credible-set genes: whole blood", "FOCUS credible-set genes: cell type",
       "FOCUS credible-set genes: either", "FOCUS credible-set genes: both", "Median cross-validated R²: whole blood",
       "Median cross-validated R²: cell type", "Genes with higher R² in cell type (%)", "Wilcoxon signed-rank P (R²)",
       "Spearman ρ, cross-validated R²", "Pearson r, TWAS z-score", "Sign concordance of TWAS z (%)", "Spearman ρ, FOCUS PIP (genes in both credible sets)"],
      [(None, rows)],
      ["Sign concordance is computed over genes with TWAS P < 0.05 in whole blood or the cell type. FOCUS PIP correlations are "
       "reported only where at least 5 matched genes are in both credible sets (NA otherwise); with 5–10 genes these correlations are imprecise."],
      [16, 10, 14, 14, 14, 14, 15, 15, 14, 13, 13, 13, 14, 18])

# ---------------------------------------------------------------- S16
A = pd.read_csv(G / "wb_ct_ptrs_auc.csv"); P = pd.read_csv(G / "wb_ct_paired.csv")
panels = []
for k, (gs, lab) in enumerate([("all QC-matched genes", "Panel A. All matched genes"),
                               ("matched genes in either FOCUS credible set", "Panel B. Matched genes in the FOCUS credible set of whole blood or the cell type")]):
    rows = []
    for p in P[P.gene_set == gs].itertuples(index=False):
        a = A[(A.cell_type == p.cell_type) & (A.gene_set == gs)]
        w, c = a[a.context == "whole blood"].iloc[0], a[a.context == p.cell_type].iloc[0]
        assert abs((c.TEST - w.TEST) - p.dTEST_CT_minus_WB) < 1e-12 and w.n_genes == c.n_genes == p.n_genes
        rows.append([p.cell_type, int(p.n_genes), ci(w.TEST, w.TEST_lo, w.TEST_hi), ci(c.TEST, c.TEST_lo, c.TEST_hi),
                     iv(p.dTEST_CT_minus_WB, p.dTEST_lo, p.dTEST_hi), pm(w.CAMP_BAL, w.CAMP_BAL_SD), pm(c.CAMP_BAL, c.CAMP_BAL_SD),
                     iv(p.dCAMP_BAL_CT_minus_WB, p.dCAMP_BAL_lo, p.dCAMP_BAL_hi)])
    panels.append((lab, rows))
sheet("S16", "Table S16. Matched-gene PTRS comparison of GTEx whole blood with each OneK1K cell type",
      "For each pair, whole-blood and cell-type PTRS were computed on the identical gene list (Table S15) and evaluated with the same fixed "
      "procedure on the same participants: logistic regression on the standardized PTRS, fitted in GACRS training data (n = 1,090) without "
      "feature or classifier selection, and evaluated in GACRS-test (n = 364) and CAMP-Balanced (all 64 controls with 64 cases sampled "
      "without replacement, 100 subsamples; CAMP-only n = 661). Δ = cell type − whole blood; positive values favour the cell type.",
      ["Cell type", "Genes", "GACRS-test AUROC: whole blood (95% CI)", "GACRS-test AUROC: cell type (95% CI)",
       "Δ GACRS-test, cell type − whole blood (95% CI)", "CAMP-Balanced AUROC: whole blood", "CAMP-Balanced AUROC: cell type",
       "Δ CAMP-Balanced, cell type − whole blood (95% interval)"],
      panels,
      ["GACRS-test AUROC confidence intervals are DeLong intervals; the GACRS-test Δ interval is from 2,000 paired bootstrap resamples. "
       "CAMP-Balanced AUROCs are mean ± SD across the 100 balanced subsamples, and the Δ interval is the 2.5th–97.5th percentile of the "
       "paired difference across the same subsamples. Intervals are not adjusted for the 34 comparisons per evaluation set.",
       "Not performed: PTRS restricted to genes in the FOCUS credible sets of both whole blood and the cell type, because only 1–10 such "
       "genes exist per pair (Table S15)."],
      [16, 8, 20, 20, 24, 18, 18, 24])

wb.save(H / "Supplementary_Tables_revised_round2.xlsx")
print(wb.sheetnames)
