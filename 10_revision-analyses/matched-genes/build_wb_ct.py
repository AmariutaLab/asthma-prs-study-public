#!/usr/bin/env python3
"""Revision round 2, comment 2: pairwise matched-gene comparison of GTEx whole blood vs EACH OneK1K cell type.
For every pair (Whole_Blood, <ct>) two gene lists, identical for both contexts:
  WBCT_<ct>   all genes with a QC-passing FUSION model (HSQ > 0, MODELCV.R2 > 0, non-missing TWAS Z) in both contexts
  WBCTF_<ct>  the WBCT_<ct> genes that are in the FOCUS credible set of whole blood OR of <ct>
Genes in BOTH credible sets are counted only (1-10 per pair, too few for a PTRS).
Whole-blood lists hold Ensembl IDs (v4 scorer), cell-type lists hold gene symbols (v5 scorer).
Writes genelists/{39,17CT}/<tag>/fdr_sig_genes_chr<N>_<context>.txt and wb_ct_gene_stats.csv."""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import glob, re
from pathlib import Path
import pandas as pd

T = Path(PROJECT_ROOT + "/TWAS"); Z = Path(PROJECT_ROOT + "/zenodo_upload")
OUT = Path(__file__).resolve().parent


def qc(d):
    for c in ["HSQ", "MODELCV.R2", "TWAS.Z", "TWAS.P", "CHR"]: d[c] = pd.to_numeric(d[c], errors="coerce")
    return d[d["TWAS.P"].notna() & d["TWAS.Z"].notna() & (d.HSQ > 0) & (d["MODELCV.R2"] > 0)].drop_duplicates("ID").set_index("ID")


def pips(f, ctx):
    d = pd.read_csv(Z / f, sep="\t"); d = d[d.tissues == ctx]
    return d.sort_values("pips_pop1").drop_duplicates("symbol", keep="last").set_index("symbol").pips_pop1   # symbol col = Ensembl ID


wb = qc(pd.read_csv(T / "TWAS_results/twas_whole_blood_all.dat", sep="\t"))
wb["ensg"] = wb.FILE.str.extract(r"\.(ENSG\d+)\.\d+\.wgt\.RDat$")[0]
ct = {}
for f in glob.glob(str(T / "TWAS_results_ct/TWAS_metaGWAS_*_chr*.dat")):
    c = re.sub(r"_chr\d+\.dat$", "", f.split("TWAS_metaGWAS_")[1]); ct.setdefault(c, []).append(pd.read_csv(f, sep="\t"))
ct = {c: qc(pd.concat(v)) for c, v in ct.items()}
wpip = pips("focus_credset_gene_tissue_gtex_39.tsv", "whole_blood")

rows, summ = [], []
for c in sorted(ct):
    d = ct[c]; G = sorted(g for g in set(wb.index) & set(d.index) if wb.CHR[g] == d.CHR[g])
    cpip = pips("focus_credset_gene_tissue_onek1k_17CT.tsv", c)
    s = pd.DataFrame({"gene": G, "ensg": wb.loc[G, "ensg"].values, "CHR": wb.loc[G, "CHR"].astype(int).values})
    s["pip_WB"] = s.ensg.map(wpip); s["pip_CT"] = s.ensg.map(cpip)
    for col, src in [("cvR2", "MODELCV.R2"), ("h2", "HSQ"), ("Z", "TWAS.Z"), ("P", "TWAS.P")]:
        s[f"{col}_WB"] = wb.loc[G, src].values; s[f"{col}_CT"] = d.loc[G, src].values
    s["focus_either"] = s.pip_WB.notna() | s.pip_CT.notna()
    for tag, sub in [(f"WBCT_{c}", s), (f"WBCTF_{c}", s[s.focus_either])]:
        for mod, ctx, col in [("39", "Whole_Blood", "ensg"), ("17CT", c, "gene")]:
            od = OUT / "genelists" / mod / tag; od.mkdir(parents=True, exist_ok=True)
            for chrom, g in sub.groupby("CHR"): (od / f"fdr_sig_genes_chr{chrom}_{ctx}.txt").write_text("\n".join(g[col]) + "\n")
    rows.append(s.assign(cell_type=c))
    summ.append({"cell_type": c, "n_matched": len(s), "n_focus_WB": int(s.pip_WB.notna().sum()), "n_focus_CT": int(s.pip_CT.notna().sum()),
                 "n_focus_either": int(s.focus_either.sum()), "n_focus_both": int((s.pip_WB.notna() & s.pip_CT.notna()).sum())})
pd.concat(rows).to_csv(OUT / "wb_ct_gene_stats.csv", index=False)
S = pd.DataFrame(summ); S.to_csv(OUT / "wb_ct_gene_counts.csv", index=False); print(S.to_string(index=False))
