#!/usr/bin/env python3
"""R1.5 (experiment E) — harmonised summary statistics for the discovery-phenotype comparison.

Three discovery GWAS, same SNP set, Z-score weights:
  child  : Ferreira et al. 2019 childhood-onset asthma (UK Biobank)   PASS_ChildOnsetAsthma_Ferreira2019.sumstats
  adult  : Ferreira et al. 2019 adult-onset asthma (UK Biobank)       PASS_AdultOnsetAsthma_Ferreira2019.sumstats
  allage : this study's TAGC + GBMI European meta-analysis            Clumping/summstat_chr/Asthma.chr*.sumstats
SNPs kept: present (unique ID) in all three with the same allele pair. Z is expressed for the all-age A1 allele in
every file (child/adult Z flipped where their A1 is the other allele). Two-sided P from Z.
Writes sumstats/<gwas>_chr<N>.txt (SNP A1 Z P) and harmonisation_summary.txt.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm

B = Path(PROJECT_ROOT); S = Path(os.environ.get("SUMSTATS_DIR", os.path.join(PROJECT_ROOT, "sumstats")))
OUT = Path(__file__).resolve().parent
meta = []
for c in range(1, 23):
    d = pd.read_csv(B / f"Clumping/summstat_chr/Asthma.chr{c}.sumstats", sep="\t", usecols=["SNP", "Z", "A1", "A2"]); d["CHR"] = c; meta.append(d)
meta = pd.concat(meta); meta = meta[~meta.SNP.duplicated(keep=False)].set_index("SNP")
fer = {k: pd.read_csv(S / f"PASS_{n}OnsetAsthma_Ferreira2019.sumstats", sep="\t") for k, n in [("child", "Child"), ("adult", "Adult")]}
log = [f"all-age meta-analysis SNPs (unique): {len(meta)}"]
al = {}
for k, d in fer.items():
    d = d[~d.SNP.duplicated(keep=False)].dropna(subset=["Z"]).set_index("SNP"); log.append(f"{k}-onset SNPs: {len(d)}  median N {d.N.median():.0f}")
    j = meta.join(d[["A1", "A2", "Z"]], how="inner", rsuffix="_f")
    same = (j.A1 == j.A1_f) & (j.A2 == j.A2_f); flip = (j.A1 == j.A2_f) & (j.A2 == j.A1_f)
    j = j[same | flip].assign(Zf=lambda x: np.where((x.A1 == x.A1_f), x.Z_f, -x.Z_f))
    log.append(f"  shared with all-age {len(same)}; same alleles {int(same.sum())}, flipped {int(flip.sum())}, allele mismatch dropped {int((~(same | flip)).sum())}")
    al[k] = j.Zf
common = meta.index.intersection(al["child"].index).intersection(al["adult"].index)
Z = pd.DataFrame({"allage": meta.loc[common, "Z"], "child": al["child"].loc[common], "adult": al["adult"].loc[common]})
log.append(f"common SNP set (all three GWAS): {len(common)}")
log.append("Z-score correlation across all common SNPs:\n" + Z.corr().round(3).to_string())
sig = Z[(Z.abs() > 5.45).any(axis=1)]; log.append(f"Z-score correlation at SNPs genome-wide significant in any ({len(sig)}):\n" + sig.corr().round(3).to_string())
for g in Z:
    t = pd.DataFrame({"SNP": common, "A1": meta.loc[common, "A1"].values, "Z": Z[g].values, "P": 2 * norm.sf(np.abs(Z[g].values)), "CHR": meta.loc[common, "CHR"].values})
    for c, x in t.groupby("CHR"):
        x[["SNP", "A1", "Z", "P"]].to_csv(OUT / f"sumstats/{g}_chr{c}.txt", sep="\t", index=False, float_format="%.6g")
    log.append(f"{g}: genome-wide significant SNPs (P<5e-8) {int((t.P < 5e-8).sum())}; max |Z| {np.abs(t.Z).max():.1f}")
(OUT / "harmonisation_summary.txt").write_text("\n".join(log) + "\n"); print("\n".join(log))
