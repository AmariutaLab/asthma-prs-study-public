#!/usr/bin/env python3
"""Sum per-chromosome P+T profiles into one wide table per cohort (rows=IID, cols=thresholds)."""
import glob, os, sys, pandas as pd
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), sys.argv[1])
labels = [l.split()[0] for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ranges.txt"))]
for cohort in ["gacrs", "camp"]:
    out = None
    for lab in labels:
        files = sorted(glob.glob(f"{D}/scores/{cohort}/chr*.{lab}.profile"))
        chrs = {os.path.basename(f).split(".")[0] for f in files}
        missing = sorted({f"chr{i}" for i in range(1, 23)} - chrs)
        tot = None
        for f in files:
            p = pd.read_csv(f, sep=r"\s+")[["IID", "CNT", "SCORESUM"]].set_index("IID")
            tot = p if tot is None else tot.add(p, fill_value=0)
        col = tot.rename(columns={"SCORESUM": lab, "CNT": f"nallele_{lab}"})
        out = col if out is None else out.join(col, how="outer")
        print(f"{cohort} {lab}: {len(files)} chr files" + (f" (no SNPs passing on {missing})" if missing else ""))
    out.to_csv(f"{D}/pt_scores_{cohort}.tsv", sep="\t")
    print(f"-> pt_scores_{cohort}.tsv  n={len(out)}")
nsnp = pd.concat(pd.read_csv(f, sep="\t", header=None, names=["chr", "threshold", "n_snps"])
                 for f in glob.glob(f"{D}/scores/nsnp_chr*.tsv"))
nsnp.groupby("threshold", sort=False).n_snps.sum().reindex(labels).to_csv(f"{D}/pt_nsnp_by_threshold.tsv", sep="\t")
print(nsnp.groupby("threshold").n_snps.sum().reindex(labels).to_string())
