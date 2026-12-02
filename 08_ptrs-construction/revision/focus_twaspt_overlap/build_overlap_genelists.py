#!/usr/bin/env python3
"""FOCUS ∩ TWAS-P+T gene lists, per (modality, threshold, feature, chromosome).

FOCUS   : gene_model/score_function/focus_geneList_{39,17CT}/fdr_sig_genes_chr<N>_<feature>.txt
TWAS P+T: TWAS/gene_pt_new/twas_gene_lists/chr<N>_<Feature>_gene_list_p<pval>.txt        (tissue)
          TWAS/gene_pt_ct_new/twas_gene_lists/chr<N>_<Feature>_gene_list_p<pval>.txt     (cell type; cased names)
IDs: tissue = unversioned Ensembl IDs, cell type = gene symbols (both sources); versions stripped before matching.
Feature names matched case-insensitively. Output uses the FOCUS naming so the FOCUS scoring drivers can read it:
  genelists/{39,17CT}/<pval>/fdr_sig_genes_chr<N>_<feature>.txt   (no file when the overlap is empty -> nothing to score)
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import os
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(PROJECT_ROOT)
OUT = Path(__file__).resolve().parent / "genelists"
SRC = {"39": (ROOT / "gene_model/score_function/focus_geneList_39", ROOT / "TWAS/gene_pt_new/twas_gene_lists"),
       "17CT": (ROOT / "gene_model/score_function/focus_geneList_17CT", ROOT / "TWAS/gene_pt_ct_new/twas_gene_lists")}
PVALS = ["5e-05", "5e-04", "0_005", "0_05"]


def genes(f):
    return {l.strip().split(".")[0] for l in open(f) if l.strip()} if f and os.path.exists(f) else set()


summary = []
for tag, (fdir, pdir) in SRC.items():
    feats = sorted({re.match(r"fdr_sig_genes_chr\d+_(.+)\.txt$", x).group(1) for x in os.listdir(fdir) if x.startswith("fdr_sig")})
    pt_index = defaultdict(dict)   # (chr, pval) -> {feature_lower: path}
    for x in os.listdir(pdir):
        m = re.match(r"chr(\d+)_(.+)_gene_list_p(.+)\.txt$", x)
        if m: pt_index[(m.group(1), m.group(3))][m.group(2).lower()] = pdir / x
    for pv in PVALS:
        od = OUT / tag / pv; od.mkdir(parents=True, exist_ok=True)
        for f in feats:
            nf = npt = nov = 0
            for c in range(1, 23):
                fs = genes(fdir / f"fdr_sig_genes_chr{c}_{f}.txt")
                ps = genes(pt_index[(str(c), pv)].get(f.lower()))
                ov = sorted(fs & ps); nf += len(fs); npt += len(ps); nov += len(ov)
                if ov: (od / f"fdr_sig_genes_chr{c}_{f}.txt").write_text("\n".join(ov) + "\n")
            summary.append((tag, pv, f, nf, npt, nov))
with open(OUT / "overlap_summary.tsv", "w") as fh:
    fh.write("modality\tpval\tfeature\tfocus_genes\tpt_genes\toverlap_genes\n")
    for r in summary: fh.write("\t".join(map(str, r)) + "\n")
import pandas as pd
s = pd.DataFrame(summary, columns=["mod", "pval", "feature", "focus", "pt", "overlap"])
print(s.groupby(["mod", "pval"])[["focus", "pt", "overlap"]].sum().assign(features_with_overlap=s.groupby(["mod", "pval"]).overlap.apply(lambda x: (x > 0).sum())).to_string())
