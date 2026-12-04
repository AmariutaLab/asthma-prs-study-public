#!/usr/bin/env python3
"""Reviewer 2 — DICE lung immune-cell eQTL support for our prioritized genes (no TWAS/FOCUS rerun).
DICE lung (lung.dice-database.org, GRCh38): significant cis-eQTL SNP-gene pairs (FDR < 0.05) for 27 lung immune cell types
(NK CD16+/CD16- files return 404 on the DICE server). eGene = gene with >= 1 FDR<0.05 cis-eQTL in that cell type.
1. eGene overlap: are genes prioritized by our pipeline (genes used in the FOCUS-gene PTRS, union over tissues + cell types)
   enriched for DICE lung eGenes, relative to all other genes with a QC-passing expression model in our TWAS (background)?
   Fisher's exact test; also per DICE cell type.
2. Targeted support: for named prioritized genes, the DICE lung cell types with a significant eQTL (best FDR) and the
   OneK1K cell types / GTEx tissues where the gene was prioritized.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import glob, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

H = Path(__file__).resolve().parent; B = Path(PROJECT_ROOT)
D = {}
for f in sorted(glob.glob(str(H / "filtered/*.tsv"))):
    d = pd.read_csv(f, sep="\t", usecols=["gene", "FDR", "rsnumber"]); d = d[d.FDR < 0.05]
    D[Path(f).stem] = d.groupby("gene").FDR.min()
allE = pd.concat(D.values()).groupby(level=0).min()
# symbol <-> ENSG map + background: genes with a QC-passing model in any GTEx tissue / OneK1K cell type
sym2ens, bg = {}, set()
for f in glob.glob(str(B / "TWAS/TWAS_results/twas_*_all.dat")):
    if f.endswith("hsq.dat"): continue
    t = pd.read_csv(f, sep="\t", usecols=["FILE", "ID", "HSQ", "MODELCV.R2", "TWAS.Z"])
    for c in ["HSQ", "MODELCV.R2", "TWAS.Z"]: t[c] = pd.to_numeric(t[c], errors="coerce")
    t["ensg"] = t.FILE.str.extract(r"\.(ENSG\d+)\.\d+\.wgt\.RDat$")[0]; t = t.dropna(subset=["ensg"])
    sym2ens.update(dict(zip(t.ID, t.ensg))); q = t[(t.HSQ > 0) & (t["MODELCV.R2"] > 0) & t["TWAS.Z"].notna()]; bg |= set(q.ensg)
for f in glob.glob(str(B / "TWAS/TWAS_results_ct/TWAS_metaGWAS_*_chr*.dat")):
    t = pd.read_csv(f, sep="\t", usecols=["ID", "HSQ", "MODELCV.R2", "TWAS.Z"])
    for c in ["HSQ", "MODELCV.R2", "TWAS.Z"]: t[c] = pd.to_numeric(t[c], errors="coerce")
    q = t[(t.HSQ > 0) & (t["MODELCV.R2"] > 0) & t["TWAS.Z"].notna()]; bg |= {sym2ens[s] for s in q.ID if s in sym2ens}
# prioritized genes = genes in the FOCUS gene lists used for PTRS
pri, where = set(), {}
for tag, kind in [("39", "GTEx"), ("17CT", "OneK1K")]:
    for f in glob.glob(str(B / f"gene_model/score_function/focus_geneList_{tag}/fdr_sig_genes_chr*_*.txt")):
        feat = re.search(r"chr\d+_(.+)\.txt$", f).group(1)
        for g in open(f).read().split():
            e = g.split(".")[0] if g.startswith("ENSG") else sym2ens.get(g)
            if e: pri.add(e); where.setdefault(e, set()).add(f"{kind}:{feat}")
pri &= bg; rest = bg - pri
def fisher(eg):
    a = len(pri & eg); b = len(pri) - a; c = len(rest & eg); d = len(rest) - c
    o, p = stats.fisher_exact([[a, b], [c, d]], alternative="greater"); return a, len(pri), 100 * a / len(pri), 100 * c / len(rest), o, p
rows = [("any of 27 DICE lung cell types", *fisher(set(allE.index)))] + [(k, *fisher(set(v.index))) for k, v in D.items()]
R = pd.DataFrame(rows, columns=["DICE cell type", "prioritized_eGenes", "n_prioritized", "pct_prioritized", "pct_background", "OR", "P_one_sided"])
R["FDR"] = stats.false_discovery_control(R.P_one_sided.values); R.to_csv(H / "dice_egene_enrichment.csv", index=False)
ens2sym = {v: k for k, v in sym2ens.items()}
T = []
for s in ["HINT1", "IL18R1", "IRF1", "TNFAIP3", "IL1RL1", "ORMDL3", "GSDMB", "TSLP", "IL33", "RAD50", "SMAD3", "CLEC16A"]:
    e = sym2ens.get(s); hits = {k: v[e] for k, v in D.items() if e in v.index}
    T.append({"gene": s, "ensg": e, "prioritized_in_our_pipeline": "; ".join(sorted(where.get(e, []))) or "-", "n_DICE_lung_celltypes_with_eQTL": len(hits),
              "DICE_lung_celltypes (best FDR)": "; ".join(f"{k} ({v:.1e})" for k, v in sorted(hits.items(), key=lambda kv: kv[1])[:8]) or "-"})
T = pd.DataFrame(T); T.to_csv(H / "dice_targeted_genes.csv", index=False)
with pd.option_context("display.width", 260, "display.max_colwidth", 120, "display.float_format", "{:.3g}".format):
    print(f"background genes (QC-passing model in any GTEx tissue / OneK1K cell type): {len(bg)}; prioritized (FOCUS PTRS genes): {len(pri)}; DICE lung eGenes (any): {len(allE)}, in background: {len(set(allE.index) & bg)}")
    print(R.sort_values("P_one_sided").to_string(index=False)); print(); print(T.to_string(index=False))
