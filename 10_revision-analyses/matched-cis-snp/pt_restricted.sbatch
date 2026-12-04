#!/bin/bash
#SBATCH --job-name=r13f_pt
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=1-24
#SBATCH --output="logs/%x.%A_%a.out"
#SBATCH --export=ALL
#
# R1.3 — SNP-level P+T restricted to a feature's matched SNP set (cis-window or marginal-eQTL-significant).
# Identical to the R1.2 PTRS-panel P+T (prs_snp_pt_ptrspanel/pt_clump_score_ptrspanel.sbatch) except
# that the SNP universe is additionally intersected with the feature's SNP set:
#   GWAS base (two-sided P = 2*p_value), LD ref TWAS/LDREF/1000G.EUR, r2=0.1 / 250 kb, 10 thresholds,
#   genotypes = PTRS sets (tissue: GACRS_1kg + CAMP_onek1k; cell type: GACRS_1kg + CAMP_GTEX).
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
B=${PROJECT_ROOT}
H=${REVISION_ROOT}/r13_final
read -r FEAT MOD PANEL SET < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $H/combos.tsv)
PLINK=$B/plink
RESTRICT=$H/snp_sets/$FEAT/${SET}_snps.txt
OUT=$H/scores/${FEAT}__${SET}
mkdir -p $OUT/scores/gacrs $OUT/scores/camp
sort -u $RESTRICT > $OUT/restrict.sorted
echo "FEAT=$FEAT MOD=$MOD PANEL=$PANEL SET=$SET restrict=$(wc -l <$OUT/restrict.sorted)"
uniq_ids() { awk '{print $2}' "$1" | sort | uniq -u; }
for chr in $(seq 1 22); do
  SST=$B/Clumping/summstat_chr/Asthma.chr${chr}.sumstats
  EUR=$B/TWAS/LDREF/1000G.EUR.${chr}
  GACRS=$B/GACRS_1kg/GACRS_1kg_chr${chr}
  case "$PANEL" in onek1k) CAMP=$B/CAMP_onek1k/CAMP_onek1k_chr${chr} ;; gtex) CAMP=$B/CAMP_GTEX/CAMP_GTEX_chr${chr} ;; esac
  W=$OUT/work/chr${chr}; mkdir -p $W
  awk 'NR>1{print $1}' $SST | sort | uniq -u > $W/sst.ids
  uniq_ids $GACRS.bim > $W/gacrs.ids; uniq_ids $CAMP.bim > $W/camp.ids; uniq_ids $EUR.bim > $W/eur.ids
  comm -12 $W/sst.ids $W/gacrs.ids | comm -12 - $W/camp.ids | comm -12 - $W/eur.ids | comm -12 - $OUT/restrict.sorted > $W/snps.txt
  n=$(wc -l <$W/snps.txt)
  echo -e "${chr}\t${n}" >> $OUT/shared_snps_by_chr.tsv
  [[ $n -eq 0 ]] && continue
  # one-sided p_value in summstat_chr -> two-sided P = 2*p_value
  awk -v CONVFMT=%.10g -v OFMT=%.10g -v keep=$W/snps.txt 'BEGIN{OFS="\t"; while((getline s<keep)>0)k[s]=1} NR==1{$7="P2";print;next} ($1 in k){$7=2*$7;print}' $SST > $W/sst.shared.txt
  $PLINK --bfile $EUR --extract $W/snps.txt --clump $W/sst.shared.txt --clump-snp-field SNP --clump-field P2 \
    --clump-p1 1 --clump-p2 1 --clump-r2 0.1 --clump-kb 250 --out $W/clump --silent
  awk 'NR>1 && $3!=""{print $3}' $W/clump.clumped > $W/index.snps
  awk -v keep=$W/index.snps 'BEGIN{while((getline s<keep)>0)k[s]=1} NR>1&&($1 in k){print $1,$4,$5}' $SST > $W/score.txt
  awk -v OFMT=%.10g -v keep=$W/index.snps 'BEGIN{while((getline s<keep)>0)k[s]=1} NR>1&&($1 in k){print $1,2*$7}' $SST > $W/pvals.txt
  for lab in $(awk '{print $1}' $H/ranges.txt); do
    hi=$(awk -v l=$lab '$1==l{print $3}' $H/ranges.txt)
    echo -e "${chr}\t${lab}\t$(awk -v h=$hi '$2<=h' $W/pvals.txt | wc -l)"
  done >> $OUT/nsnp_by_chr_threshold.tsv
  $PLINK --bfile $GACRS --extract $W/index.snps --score $W/score.txt 1 2 3 sum \
    --q-score-range $H/ranges.txt $W/pvals.txt --out $OUT/scores/gacrs/chr${chr} --allow-no-sex --silent || true
  $PLINK --bfile $CAMP  --extract $W/index.snps --score $W/score.txt 1 2 3 sum \
    --q-score-range $H/ranges.txt $W/pvals.txt --out $OUT/scores/camp/chr${chr}  --allow-no-sex --silent || true
done
# sum chromosomes -> one table per cohort (thresholds with no SNP on a chromosome simply add nothing)
${PROJECT_ROOT}/miniconda3/bin/python3 - "$OUT" "$H/ranges.txt" <<'PY'
import glob, os, sys, pandas as pd
out, rng = sys.argv[1], sys.argv[2]
labels = [l.split()[0] for l in open(rng)]
for coh in ["gacrs", "camp"]:
    tab = None
    for lab in labels:
        tot = None
        for f in glob.glob(f"{out}/scores/{coh}/chr*.{lab}.profile"):
            p = pd.read_csv(f, sep=r"\s+").set_index("IID")["SCORESUM"]
            tot = p if tot is None else tot.add(p, fill_value=0)
        col = (tot if tot is not None else pd.Series(dtype=float)).rename(lab)
        tab = col.to_frame() if tab is None else tab.join(col, how="outer")
    tab.fillna(0).to_csv(f"{out}/scores_{coh}.tsv", sep="\t")
n = pd.read_csv(f"{out}/nsnp_by_chr_threshold.tsv", sep="\t", header=None, names=["chr", "thr", "n"])
n.groupby("thr").n.sum().reindex(labels).to_csv(f"{out}/nsnp_by_threshold.tsv", sep="\t")
print(n.groupby("thr").n.sum().reindex(labels).to_string())
PY
echo "shared SNPs total: $(awk '{s+=$2}END{print s}' $OUT/shared_snps_by_chr.tsv)"
