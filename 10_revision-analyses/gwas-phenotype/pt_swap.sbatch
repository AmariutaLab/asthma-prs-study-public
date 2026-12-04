#!/bin/bash
#SBATCH --job-name=gwas_pheno_pt
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=1-22
#SBATCH --output="logs/%x.%A_%a.out"
#SBATCH --export=ALL
# Experiment E: the R1.2 SNP P+T recipe (prs_snp_pt_ptrspanel/pt_clump_score_ptrspanel.sbatch) with ONLY the GWAS
# summary statistics swapped (child-onset / adult-onset / all-age), on one common SNP set with Z-score weights.
# r2 0.1 / 250 kb, LD ref TWAS/LDREF/1000G.EUR, 10 thresholds, plink --score sum, genotypes = the PTRS sets.
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
PANEL=${PANEL:?set PANEL=onek1k or gtex}
chr=${SLURM_ARRAY_TASK_ID}
B=${PROJECT_ROOT}; H=${REVISION_ROOT}/gwas_phenotype_pt; PLINK=$B/plink
EUR=$B/TWAS/LDREF/1000G.EUR.${chr}; GACRS=$B/GACRS_1kg/GACRS_1kg_chr${chr}
case "${PANEL}" in onek1k) CAMP=$B/CAMP_onek1k/CAMP_onek1k_chr${chr} ;; gtex) CAMP=$B/CAMP_GTEX/CAMP_GTEX_chr${chr} ;; *) exit 1 ;; esac
W=$H/$PANEL/work/chr${chr}; mkdir -p $W
uniq_ids() { awk '{print $2}' "$1" | sort | uniq -u; }
awk 'NR>1{print $1}' $H/sumstats/allage_chr${chr}.txt | sort -u > $W/sst.ids      # identical SNP list in the three GWAS files
uniq_ids $GACRS.bim > $W/gacrs.ids; uniq_ids $CAMP.bim > $W/camp.ids; uniq_ids $EUR.bim > $W/eur.ids
comm -12 $W/sst.ids $W/gacrs.ids | comm -12 - $W/camp.ids | comm -12 - $W/eur.ids > $W/snps.txt
echo "chr${chr}: sumstats=$(wc -l <$W/sst.ids) shared with genotypes+LDref=$(wc -l <$W/snps.txt)"
for G in child adult allage; do
  O=$H/$PANEL/$G; mkdir -p $O/scores/gacrs $O/scores/camp
  awk -v keep=$W/snps.txt 'BEGIN{OFS="\t"; while((getline s<keep)>0)k[s]=1} NR==1{print;next} ($1 in k){print}' $H/sumstats/${G}_chr${chr}.txt > $W/sst.$G.txt
  $PLINK --bfile $EUR --extract $W/snps.txt --clump $W/sst.$G.txt --clump-snp-field SNP --clump-field P \
    --clump-p1 1 --clump-p2 1 --clump-r2 0.1 --clump-kb 250 --out $W/clump.$G --silent
  awk 'NR>1 && $3!=""{print $3}' $W/clump.$G.clumped > $W/index.$G.snps
  awk -v keep=$W/index.$G.snps 'BEGIN{while((getline s<keep)>0)k[s]=1} NR>1&&($1 in k){print $1,$2,$3}' $W/sst.$G.txt > $W/score.$G.txt   # SNP A1 Z
  awk -v keep=$W/index.$G.snps 'BEGIN{while((getline s<keep)>0)k[s]=1} NR>1&&($1 in k){print $1,$4}'    $W/sst.$G.txt > $W/pvals.$G.txt
  for C in gacrs camp; do
    if [ $C = gacrs ]; then BF=$GACRS; else BF=$CAMP; fi
    $PLINK --bfile $BF --extract $W/index.$G.snps --score $W/score.$G.txt 1 2 3 sum \
      --q-score-range ${REVISION_ROOT}/prs_snp_pt_ptrspanel/ranges.txt $W/pvals.$G.txt --out $O/scores/$C/chr${chr} --allow-no-sex --silent
  done
  for lab in $(awk '{print $1}' ${REVISION_ROOT}/prs_snp_pt_ptrspanel/ranges.txt); do
    hi=$(awk -v l=$lab '$1==l{print $3}' ${REVISION_ROOT}/prs_snp_pt_ptrspanel/ranges.txt)
    echo -e "${chr}\t${lab}\t$(awk -v h=$hi '$2<=h' $W/pvals.$G.txt | wc -l)"
  done > $O/scores/nsnp_chr${chr}.tsv
  echo "chr${chr} $G: index SNPs=$(wc -l <$W/index.$G.snps)"
done
