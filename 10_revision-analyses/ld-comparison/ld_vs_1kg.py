#!/usr/bin/env python3
"""R1.4 — technical vs ancestry check: LD of each cohort vs the 1000 Genomes EUR reference (n=489; FUSION/TWAS LD ref).
n = 489 per set. If CAMP EUR-majority (~92% EUR) matched 1000G EUR LD closely but GACRS did not, the GACRS–CAMP
difference is ancestry-driven; if both differ similarly from 1000G EUR, cohort-specific genotyping/imputation contributes.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import sys
from pathlib import Path

import numpy as np
import pandas as pd

H = Path(REVISION_ROOT + "/r14_ld")
src = open(H / "ld_compare.py").read().split("rng = np.random")[0]; sys.argv = ["x"]; exec(src)
Xe, Ae = load("eur1kg")
c2 = Xe.columns.intersection(Xg.columns); fl = [s for s in c2 if Ae[s] != Ag[s]]
Xe = Xe[c2].copy(); Xe.loc[:, fl] = 2 - Xe.loc[:, fl]; Xe = Xe.fillna(Xe.mean())
A = pd.read_csv(H.parent / "r15_ancestry/ancestry_covariates.csv").set_index("sample_id")
N = len(Xe); rng = np.random.default_rng(11); ga = A.loc[Xg.index]; ca = A.loc[Xc.index]
ce = np.flatnonzero((ca.stratum == "EUR-major").values)
p = rng.permutation(len(Xg))
sets = {"CAMP EUR-major vs 1kG EUR": (Xc, rng.choice(ce, N, replace=False)),
        "GACRS top-EUR vs 1kG EUR": (Xg, np.argsort(-ga.ADMIX_EUR.values)[:N]),
        "GACRS random vs 1kG EUR": (Xg, p[:N]),
        "CAMP random vs 1kG EUR": (Xc, rng.choice(len(Xc), N, replace=False))}
rows = []
for (key, gene), g in S.groupby(["key", "gene"], sort=False):
    s = [x for x in g[g.snp.isin(ok)].drop_duplicates("snp").sort_values("pos").snp if x in c2]
    if len(s) < 10: continue
    E = Xe[s].values; r = {"key": key, "gene": gene}
    for k, (X, idx) in list(sets.items()) + [("baseline GACRS vs GACRS", (Xg, p[N:2 * N]))]:
        Y = X[s].values[idx]; Z = E if not k.startswith("baseline") else Xg[s].values[p[:N]]
        v = (Y.std(0) > 0) & (Z.std(0) > 0); a, b = np.corrcoef(Y[:, v], rowvar=False) ** 2, np.corrcoef(Z[:, v], rowvar=False) ** 2
        iu = np.triu_indices_from(a, 1); x, y = a[iu], b[iu]; m = np.maximum(x, y) >= 0.2
        r[k] = np.abs(x - y)[m].mean(); r[k + " | dAF"] = np.abs(Y[:, v].mean(0) - Z[:, v].mean(0)).mean() / 2
    rows.append(r)
M = pd.DataFrame(rows); M.to_csv(H / "ld_vs_1kg_metrics.csv", index=False)
print(f"SNPs shared with 1000G EUR: {len(c2)} of {len(Xg.columns)}; genes {len(M)}")
print(M.drop(columns=["key", "gene"]).median().round(4).to_string())
