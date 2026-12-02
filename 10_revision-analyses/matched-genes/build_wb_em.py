#!/usr/bin/env python3
"""R1.1 simpler matched-gene comparison: ONE gene list = genes with a QC-passing FUSION expression model (HSQ > 0,
MODELCV.R2 > 0, non-missing TWAS Z) in BOTH GTEx Whole_Blood and GTEx Esophagus_Mucosa, matched by gene symbol.
Writes genelists/39/WB_EM/fdr_sig_genes_chr<N>_{Whole_Blood,Esophagus_Mucosa}.txt and wb_em_gene_stats.csv."""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
from pathlib import Path
import pandas as pd

T = Path(PROJECT_ROOT + "/TWAS"); OUT = Path(__file__).resolve().parent


def tissue(name):
    d = pd.read_csv(T / f"TWAS_results/twas_{name}_all.dat", sep="\t")
    for c in ["HSQ", "MODELCV.R2", "MODELCV.PV", "TWAS.Z", "TWAS.P", "CHR"]: d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[d["TWAS.P"].notna() & d["TWAS.Z"].notna() & (d["HSQ"] > 0) & (d["MODELCV.R2"] > 0)].drop_duplicates("ID").set_index("ID")
    d["ensg"] = d.FILE.str.extract(r"\.(ENSG\d+)\.\d+\.wgt\.RDat$")[0]
    return d


wb, em = tissue("whole_blood"), tissue("esophagus_mucosa")
G = sorted(set(wb.index) & set(em.index)); G = [g for g in G if wb.CHR[g] == em.CHR[g]]
rows = []
for name, d in [("Whole_Blood", wb), ("Esophagus_Mucosa", em)]:
    s = d.loc[G]; od = OUT / "genelists/39/WB_EM"; od.mkdir(parents=True, exist_ok=True)
    for chrom, g in s.groupby("CHR"):
        (od / f"fdr_sig_genes_chr{int(chrom)}_{name}.txt").write_text("\n".join(g.ensg) + "\n")
    rows.append(s[["CHR", "ensg", "HSQ", "MODEL", "MODELCV.R2", "TWAS.Z", "TWAS.P"]].assign(gene=G, context=name))
pd.concat(rows).to_csv(OUT / "wb_em_gene_stats.csv", index=False)
print(f"whole blood QC genes {len(wb)} | esophagus mucosa QC genes {len(em)} | matched {len(G)}")
