#!/usr/bin/env python3
"""Refresh the values of SuppTable_R15_ancestry_formatted.xlsx (sheets B_primary, C_GACRSonly, E_structure) from
r15_final/SuppTable_R15_{stratified_auc,structure_r2}.csv, keeping the formatting. Rows that did not change
(baselines, primary selection) are asserted to reproduce the existing cells exactly.  2026-10-19 (PRS defaults rerun)."""
import math
import sys
from pathlib import Path

import openpyxl
import pandas as pd

H = Path(__file__).resolve().parent; R15 = H.parent / "r15_final"
S = pd.read_csv(R15 / "SuppTable_R15_stratified_auc.csv").set_index("model")
E = pd.read_csv(R15 / "SuppTable_R15_structure_r2.csv")
GL = {"[FOCUS]": "focus", "[FOCUS∩TWAS-P+T]": "overlap"}
EXPECT = {"GACRS test": 0.028, "CAMP-only": 0.015}


def key(label, v):
    for t, g in GL.items():
        if label.endswith(t): return label[: -len(t)] + f"[{g}_v{v}]"
    return label


def r(x, n):
    return None if x is None or (isinstance(x, float) and math.isnan(x)) else round(float(x), n)


def strat_row(m):
    s = S.loc[m]
    return [s["GACRS test: all"], s["GACRS test: AMR T1 (lowest)"], s["GACRS test: AMR T2"], s["GACRS test: AMR T3 (highest)"],
            r(s["ΔGACRS T3 − T1"], 3), s["ΔGACRS 95% CI"], s["CAMP: all"], s["CAMP: EUR-majority"],
            r(s["ΔCAMP EUR-maj − all"], 3), s["ΔCAMP 95% CI"], r(s["ΔCAMP boot P"], 2)]


wb = openpyxl.load_workbook(H / "SuppTable_R15_ancestry_formatted.xlsx")
n_chk = n_set = 0
for sh, v, check in [("B_primary", 1, True), ("C_GACRSonly", 2, False)]:
    ws = wb[sh]
    for row in ws.iter_rows(min_row=3):
        if not row[0].value: continue
        new = strat_row(key(row[0].value, v))
        if check:
            old = [c.value for c in row[1:12]]
            assert old == new, (sh, row[0].value, old, new); n_chk += 1
        for c, x in zip(row[1:12], new): c.value = x
        n_set += 1
ws = wb["E_structure"]
EV = E.set_index(["version", "model", "eval_set"])
for row in ws.iter_rows(min_row=3):
    ver, lab, es = row[0].value, row[1].value, row[2].value
    if not ver: continue
    v = 1 if ver.startswith("primary") else 2
    e = EV.loc[(ver, key(lab, v), es)]
    new = [int(e["n"]), r(e["R2"], 4), EXPECT[es], r(e["F-test P"], 4), r(e["OR per SD unadj"], 4), r(e["OR per SD PC-adj"], 4),
           r(e["LRT P score | PCs"], 4)]
    if not ver.startswith("GACRS-only"):
        old = [c.value for c in row[3:10]]
        assert old == new, (ver, lab, es, old, new); n_chk += 1
    for c, x in zip(row[3:10], new): c.value = x
    n_set += 1
wb.save(H / "SuppTable_R15_ancestry_formatted.xlsx")
print(f"refreshed {n_set} rows; {n_chk} unchanged rows reproduced exactly")
