#!/usr/bin/env python3
"""Append the revision tables to Supplementary_Tables_revised.xlsx (after write_workbook.py).

  S8        Selection comparison (R1.2 / R1.4)   <- Supplementary_Table_SX_Selection_Comparison (Re 1.2_1.4).xlsx
  S9        PTRS vs SNP-level P+T (R1.3)        <- Supplementary_Table_SX_PTRS_vs_SNP_Panels_A_B (Re 1.3).xlsx
  S10-S14   Ancestry analyses (R1.5)            <- SuppTable_R15_ancestry_formatted.xlsx (built as S10A-E, renumbered at the end)
Sheets are copied with their formatting; corrections applied (each verified against the source CSVs):
  S8  unified PTRS + PRS and cross-modal rows refreshed from Table S7 (selected PRS variant per procedure; primary
      cells asserted identical to the source); PRS rows from S7; AUROCs shown to 3 decimals; table number.
  S9  CAMP-Balanced AUROC as mean ± SD and difference intervals in one style for both panels (from
      r13_final/SuppTable_R13_PTRS_vs_SNP.csv); internal provenance note replaced; footnote on Esophagus mucosa.
  S10 table numbers; placeholder cross-reference replaced.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import copy
import math
import re
from pathlib import Path

import openpyxl
import pandas as pd

H = Path(REVISION_ROOT + "/supp_tables_rev")
wb = openpyxl.load_workbook(H / "Supplementary_Tables_revised.xlsx")
if "Sheet2" in wb.sheetnames and wb["Sheet2"].max_row == 1 and wb["Sheet2"]["A1"].value in (None, ""):
    del wb["Sheet2"]   # empty stray sheet in the prior workbook


def copy_sheet(src, name):
    ws = wb.create_sheet(name)
    for row in src.iter_rows():
        for c in row:
            n = ws.cell(c.row, c.column, c.value)
            if c.has_style:
                n.font, n.fill, n.border = copy.copy(c.font), copy.copy(c.fill), copy.copy(c.border)
                n.alignment, n.number_format, n.protection = copy.copy(c.alignment), c.number_format, copy.copy(c.protection)
    for m in src.merged_cells.ranges: ws.merge_cells(str(m))
    for k, d in src.column_dimensions.items(): ws.column_dimensions[k].width = d.width
    for k, d in src.row_dimensions.items(): ws.row_dimensions[k].height = d.height
    ws.freeze_panes = src.freeze_panes
    return ws


# ---------------------------------------------------------------- S8
src = openpyxl.load_workbook(H / "Supplementary_Table_SX_Selection_Comparison (Re 1.2_1.4).xlsx").active
ws = copy_sheet(src, "S8")
ws["A1"] = ws["A1"].value.replace("Supplementary Table SX.", "Table S8.")
for row in ws.iter_rows(min_row=4):
    for c in row[1:]:
        if isinstance(c.value, (int, float)): c.number_format = "0.000"
_S7 = pd.read_csv(H / "S7.csv")
# Unified PTRS + PRS and cross-modal rows from Table S7; the PRS variant shown is the one selected under each procedure
# (primary: higher CAMP-Balanced AUROC; GACRS-only: higher GACRS-validation AUROC). Primary cells must reproduce the source.
_grp = None
for row in ws.iter_rows(min_row=4):
    lab = row[0].value
    if isinstance(lab, str) and all(c.value in (None, "") for c in row[1:]): _grp = lab; continue
    if _grp is None or not (_grp.startswith("Unified PTRS + PRS") or _grp.startswith("Cross-modal")): continue
    if _grp.startswith("Unified"):
        gl = _grp.split(": ", 1)[1]; mod = {"Tissue-level": "tissue", "Cell-type-level": "cell type"}[lab]
        pre = f"Unified PTRS + PRS ({mod}), "
    else:
        gl, pre = lab, "Cross-modal PTRS + PRS, "
    for col, sel, key in ((1, "Primary", "CAMP_Balanced_AUROC"), (3, "GACRS-only", "GACRS_val_AUROC")):
        c = _S7[_S7.Selection.str.startswith(sel) & (_S7["Gene list"] == gl) & _S7.Category.str.startswith(pre)]
        assert len(c) == 2, (sel, gl, pre, len(c))
        b = c.loc[c[key].idxmax()]; tag = "CS" if b.Category.endswith("PRS-CS") else "CSx"
        new = (f"{b.GACRS_test_AUROC:.3f} [{tag}]", f"{b.CAMP_Balanced_AUROC:.3f} [{tag}]")
        if sel == "Primary": assert (row[col].value, row[col + 1].value) == new, (_grp, lab, row[col].value, row[col + 1].value, new)
        row[col].value, row[col + 1].value = new
# PRS baselines: with ancestry proportions (main text, Figure 4) and PRS score alone, values from Table S7
for m in list(ws.merged_cells.ranges): ws.unmerge_cells(str(m))   # house() rebuilds the sheet from values
_r = [c.row for c in ws["A"] if isinstance(c.value, str) and c.value.startswith(("PRS-CS (", "PRS-CSx ("))]
assert len(_r) == 2 and _r[1] == _r[0] + 1, _r
ws.insert_rows(_r[0], 2)
for k, (m, tag) in enumerate([("PRS-CS", "with ancestry proportions"), ("PRS-CS", "PRS only"), ("PRS-CSx", "with ancestry proportions"), ("PRS-CSx", "PRS only")]):
    r = _r[0] + k; ws.cell(r, 1).value = f"{m} ({tag})"
    for col, sel in ((2, "primary"), (4, "GACRS-only")):
        r7 = _S7[(_S7.Category == f"{m} (variant-level baseline, {tag})") & _S7.Selection.str.contains(sel, case=False)]
        assert len(r7) == 1, (m, tag, sel)
        ws.cell(r, col).value, ws.cell(r, col + 1).value = round(float(r7.GACRS_test_AUROC.iloc[0]), 3), round(float(r7.CAMP_Balanced_AUROC.iloc[0]), 3)
        ws.cell(r, col).number_format = ws.cell(r, col + 1).number_format = "0.000"
ws["A2"] = ws["A2"].value.replace("PRS-only models were evaluated without ancestry covariates.",
                                  "PRS-CS and PRS-CSx are shown with genetic ancestry proportions (logistic regression of the PRS and ADMIXTURE K = 5 ancestry proportions; "
                                  "the version reported in the main text and Figure 4) and as the PRS score alone without ancestry covariates.")
assert "ancestry proportions" in ws["A2"].value

# ---------------------------------------------------------------- S9
src = openpyxl.load_workbook(H / "Supplementary_Table_SX_PTRS_vs_SNP_Panels_A_B (Re 1.3).xlsx").active
ws = copy_sheet(src, "S9")
ws["A1"] = ws["A1"].value.replace("Table SX.", "Table S9.")
T = pd.read_csv(H.parent / "r13_final/SuppTable_R13_PTRS_vs_SNP.csv")
M = "−"


def iv(s):
    """'-0.028 (-0.117, +0.050)' -> '−0.028 (−0.117, 0.050)' (point estimate signed, bounds plain)."""
    if not isinstance(s, str): return None
    a, lo, hi = [float(x) for x in re.findall(r"[-+]?\d*\.\d+", s)]
    f = lambda x: f"{x:.3f}".replace("-", M)
    return f"{'+' if a >= 0 else M}{abs(a):.3f} ({f(lo)}, {f(hi)})"


data_rows = [r for r in range(1, ws.max_row + 1) if ws.cell(r, 2).value in
             ("PTRS", "Cis-window", "eQTL Bonferroni", "eQTL P<1e-3", "Genome-wide")]
assert len(data_rows) == len(T) == 40, (len(data_rows), len(T))
for r, t in zip(data_rows, T.itertuples(index=False)):
    t = dict(zip(T.columns, t))
    assert abs(float(ws.cell(r, 5).value) - float(t["GACRS test AUROC"])) < 1e-9, r
    ws.cell(r, 6).value = t["CAMP-Bal AUROC"]                                     # mean ± SD (both panels)
    ws.cell(r, 7).value = iv(t["ΔCAMP-Bal, SNP score − PTRS (95% interval)"])
    ws.cell(r, 8).value = iv(t["ΔCAMP-Bal from adding PTRS (95% interval)"])
    if t["Score"] == "PTRS":
        for j in (3, 4, 7, 8, 9, 10): ws.cell(r, j).value = None
for r in range(1, ws.max_row + 1):
    v = ws.cell(r, 1).value
    if isinstance(v, str) and v.startswith("Panel B reports the 20 GACRS-only"):
        ws.cell(r, 1).value = ("CAMP-Balanced AUROCs are mean ± SD across 100 balanced subsamples (all 64 controls, 64 cases sampled "
                               "without replacement). For Esophagus mucosa (Panel B), the logistic model fitted in GACRS training data "
                               "assigned a negative coefficient to the PTRS probability, so its PTRS AUROCs equal 1 − those of the "
                               "single-feature model in Tables S7 and S8 (0.519 and 0.506).")

# ---------------------------------------------------------------- S10A-E
src = openpyxl.load_workbook(H / "SuppTable_R15_ancestry_formatted.xlsx")
R15 = H.parent / "r15_final"
TA = pd.read_csv(R15 / "SuppTable_R15_stratified_auc.csv"); TQ = pd.read_csv(R15 / "SuppTable_R15_structure_r2.csv")
LBL = lambda m: re.sub(r"\[(focus|overlap)_v[12]\]", lambda x: "[FOCUS]" if x.group(1) == "focus" else "[FOCUS∩TWAS-P+T]", m)
ACOLS = ["GACRS test: all", "GACRS test: AMR T1 (lowest)", "GACRS test: AMR T2", "GACRS test: AMR T3 (highest)", "ΔGACRS T3 − T1", "ΔGACRS 95% CI",
         "CAMP: all", "CAMP: EUR-majority", "ΔCAMP EUR-maj − all", "ΔCAMP 95% CI", "ΔCAMP boot P"]


def fp(x):
    """P value for display: 2 significant digits; below 1e-4 as '<0.0001'."""
    return "<0.0001" if x < 1e-4 else float(f"{x:.2g}")


def rewrite(ws, rows):
    """Replace the data rows (from row 3) with `rows`, styled like the first existing data row."""
    style = [copy.copy(c._style) for c in ws[3]]; n0 = ws.max_row
    for i, vals in enumerate(rows):
        for j, v in enumerate(vals, 1):
            c = ws.cell(3 + i, j, v); c._style = copy.copy(style[j - 1])
    for r in range(3 + len(rows), n0 + 1):
        for j in range(1, ws.max_column + 1): ws.cell(r, j).value = None
    return len(rows)


for s, lab in [("A_baselines", "S10A"), ("B_primary", "S10B"), ("C_GACRSonly", "S10C"), ("D_counts", "S10D"), ("E_structure", "S10E")]:
    ws = copy_sheet(src[s], lab)
    v = ws["A1"].value.replace("Supplementary Table [R1.2]", "Table S8").replace("the CAMP_GTEX genotype set", "the GTEx-panel CAMP genotypes")
    ws["A1"] = f"Table {lab}. {v}"
    # B, C, E: all final models, including the unified PTRS models without PRS (absent from the formatted draft)
    if lab in ("S10B", "S10C"):
        t = TA[TA.version == ("primary (V1)" if lab == "S10B" else "GACRS-only (V2)")]
        rows = []
        for r in t.itertuples(index=False):
            r = dict(zip(t.columns, r))
            rows.append([LBL(r["model"])] + [round(r[c], 3) if c in ("ΔGACRS T3 − T1", "ΔCAMP EUR-maj − all") else
                                             (fp(r[c]) if c == "ΔCAMP boot P" else r[c]) for c in ACOLS])
        print(lab, "rows", rewrite(ws, rows))
    if lab == "S10E":
        rows = [[r.version, LBL(r.model), r.eval_set, r.n, round(r.R2, 4), round(10 / (r.n - 1), 3), fp(r._6),
                 round(r._7, 4), round(r._8, 4), fp(r._9)] for r in TQ.itertuples(index=False)]
        print(lab, "rows", rewrite(ws, rows))

# ---------------------------------------------------------------- house style (as S1-S7, write_workbook.py)
# row 1 title (Calibri 13 bold), row 2 legend merged + wrapped, row 3 header (bold, grey D9D9D9), Calibri 11 body
# without fills or colours, panel / group rows bold, notes merged below the table, panes frozen at A4.
from openpyxl.styles import Alignment, Font, PatternFill   # noqa: E402

HDR_FILL = PatternFill("solid", fgColor="FFD9D9D9"); WRAP = Alignment(wrap_text=True, vertical="top")
VAL_REN = {"baseline": "Variant-level baseline", "primary (V1)": "Primary (two-cohort selection)", "GACRS-only (V2)": "GACRS-only selection"}
GLN = lambda s: VAL_REN.get(s, re.sub(r"FOCUS ?∩ ?TWAS[- ]P\+T", "FOCUS ∩ TWAS P+T", s)) if isinstance(s, str) else s
S10_TITLES = {"S10A": "Variant-level baselines", "S10B": "Final models, primary two-cohort selection",
              "S10C": "Final models, GACRS-only selection", "S10D": "Participants per ancestry stratum (GACRS test, CAMP)",
              "S10E": "Residual population structure"}
HDR_REN = {"version": "Selection", "eval_set": "Evaluation set", "cohort": "Cohort", "stratum": "Stratum", "n": "n", "cases": "Cases",
           "controls": "Controls", "R2": "R²", "OR per SD unadj": "OR per SD, unadjusted", "OR per SD PC-adj": "OR per SD, PC-adjusted"}


def house(name, hdr_row, title, legend):
    src = wb[name]; n = src.max_column; idx = wb.sheetnames.index(name)
    widths = {k: d.width for k, d in src.column_dimensions.items()}
    vals = lambda r: [GLN(src.cell(r, c).value) for c in range(1, n + 1)]
    header = [HDR_REN.get(h, h) for h in vals(hdr_row)]
    body, notes = [], []
    for r in range(hdr_row + 1, src.max_row + 1):
        v = vals(r)
        if all(x in (None, "") for x in v) or v == vals(hdr_row): continue
        only1 = all(x in (None, "") for x in v[1:])
        if only1 and len(str(v[0])) > 80: notes.append(v[0]); continue
        body.append((v, only1 or bool(src.cell(r, 1).font.b), [src.cell(r, c).number_format for c in range(1, n + 1)]))
    for r in range(1, hdr_row):   # panel rows above the header (S9 Panel A)
        v = vals(r)
        if isinstance(v[0], str) and v[0].startswith("Panel"): body.insert(0, ([v[0]] + [None] * (n - 1), True, ["General"] * n))
    del wb[name]; ws = wb.create_sheet(name, idx)
    ws.cell(1, 1, title).font = Font(name="Calibri", bold=True, size=13)
    ws.cell(2, 1, legend).alignment = WRAP; ws.cell(2, 1).font = Font(name="Calibri")
    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=n)
    ws.row_dimensions[2].height = max(60, 15 * math.ceil(len(legend) / (n * 13)))
    for j, h in enumerate(header, 1):
        x = ws.cell(3, j, h); x.font = Font(name="Calibri", bold=True); x.fill = HDR_FILL; x.alignment = Alignment(wrap_text=True, vertical="center")
    r = 4
    for v, bold, nf in body:
        for j, x in enumerate(v, 1):
            c = ws.cell(r, j, x); c.font = Font(name="Calibri", bold=bold)
            if isinstance(x, (int, float)): c.number_format = nf[j - 1]
        r += 1
    for t in notes:
        r += 1; ws.cell(r, 1, t).alignment = WRAP; ws.cell(r, 1).font = Font(name="Calibri")
        ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=n); ws.row_dimensions[r].height = 15 * math.ceil(len(t) / (n * 13)) + 15
    for k, w in widths.items(): ws.column_dimensions[k].width = w
    ws.freeze_panes = "A4"


house("S8", 3, wb["S8"]["A1"].value, wb["S8"]["A2"].value)
house("S9", 5, wb["S9"]["A1"].value.rstrip("."), wb["S9"]["A2"].value)
for lab, t in S10_TITLES.items():
    full = wb[lab]["A1"].value; rest = full.split(f"Table {lab}. ", 1)[1]
    rest = rest[len(t):].lstrip(".: ") if rest.startswith(t) else rest
    if lab == "S10C": rest = "As Table S10B, for the final models under GACRS-only selection."
    house(lab, 2, f"Table {lab}. {t}", rest[0].upper() + rest[1:])
# Number the R1.5 tables as integers (S10A-E -> S10-S14): sheet names, titles and every cross-reference
RENUM = {"S10A": "S10", "S10B": "S11", "S10C": "S12", "S10D": "S13", "S10E": "S14"}
for ws in wb.worksheets:
    for row in ws.iter_rows():
        for c in row:
            if isinstance(c.value, str) and "S10" in c.value:
                c.value = re.sub(r"S10([A-E])\b", lambda m: RENUM["S10" + m.group(1)], c.value)
for old, new in RENUM.items(): wb[old].title = new
wb.save(H / "Supplementary_Tables_revised.xlsx")
print(wb.sheetnames)
