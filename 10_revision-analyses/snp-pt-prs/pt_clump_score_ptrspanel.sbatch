#!/bin/bash
#SBATCH --job-name=pt_ptrspanel
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=1-22
#SBATCH --output="logs/%x.%A_%a.out"
#SBATCH --export=ALL
#
# R1.2 conventional SNP-level P+T benchmark — per-chromosome clump + score.
# PTRS-panel version: genotypes = the same restored GACRS_1kg / CAMP_* sets used for PTRS,
# so P+T is restricted to the SNPs those sets carry (eQTL-model panel), not genome-wide.
# Same flow as the 2024 Clumping/ grid (extract -> clump -> plink --score), but with the
# PTRS genotype sets and the TWAS/FOCUS LD reference, scored in BOTH cohorts:
#   base    : Clumping/summstat_chr/Asthma.chr*.sumstats  (== TWAS/formatted_meta_analysis.txt + BETA/SE/P;
#             its p_value is one-sided, so two-sided P = 2*p_value is used for clumping and thresholds)
#   LD ref  : TWAS/LDREF/1000G.EUR.<chr> (FUSION 1000G EUR; same reference as TWAS/FOCUS)
#   GACRS   : GACRS_1kg/GACRS_1kg_chr*  (PTRS genotype set; restored, verified .bim)
#   CAMP    : CAMP_onek1k (PANEL=onek1k) or CAMP_GTEX (PANEL=gtex) — PTRS genotype sets
# One prespecified clumping config (r2=0.1, 250 kb, index p1=p2=1); all p-thresholds are
# scored in one pass with --q-score-range. Threshold selection happens later, GACRS-val only.
set -euo pipefail
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
PANEL=${PANEL:?set PANEL=onek1k or gtex}
chr=${SLURM_ARRAY_TASK_ID}

B=${PROJECT_ROOT}
PLINK=$B/plink
OUT=${REVISION_ROOT}/prs_snp_pt_ptrspanel/${PANEL}
SST=$B/Clumping/summstat_chr/Asthma.chr${chr}.sumstats
EUR=$B/TWAS/LDREF/1000G.EUR.${chr}   # same LD reference as TWAS/FOCUS (FUSION 1000G EUR, HapMap3 SNPs)
GACRS=$B/GACRS_1kg/GACRS_1kg_chr${chr}
case "${PANEL}" in onek1k) CAMP=$B/CAMP_onek1k/CAMP_onek1k_chr${chr} ;; gtex) CAMP=$B/CAMP_GTEX/CAMP_GTEX_chr${chr} ;; *) echo "PANEL must be onek1k or gtex" >&2; exit 1 ;; esac
R2=0.1; KB=250

W=$OUT/work/chr${chr}; mkdir -p $W $OUT/scores/gacrs $OUT/scores/camp

# 1. analysis SNP set = sumstats ∩ GACRS ∩ CAMP ∩ 1KG-EUR, duplicate IDs dropped in every source
uniq_ids() { awk '{print $2}' "$1" | sort | uniq -u; }
awk 'NR>1{print $1}' $SST | sort | uniq -u > $W/sst.ids
uniq_ids $GACRS.bim > $W/gacrs.ids
uniq_ids $CAMP.bim  > $W/camp.ids
uniq_ids $EUR.bim   > $W/eur.ids
comm -12 $W/sst.ids $W/gacrs.ids | comm -12 - $W/camp.ids | comm -12 - $W/eur.ids > $W/snps.txt
echo "chr${chr}: sumstats=$(wc -l <$W/sst.ids) gacrs=$(wc -l <$W/gacrs.ids) camp=$(wc -l <$W/camp.ids) eur=$(wc -l <$W/eur.ids) shared=$(wc -l <$W/snps.txt)"

# 2. clump on 1KG-EUR (p1=p2=1 -> every SNP is assigned to an index SNP; thresholding comes after)
# p_value in summstat_chr is ONE-sided (== sf(|Z|), max 0.5); use the two-sided P = 2*p_value
awk -v CONVFMT=%.10g -v OFMT=%.10g -v keep=$W/snps.txt 'BEGIN{OFS="\t"; while((getline s<keep)>0)k[s]=1} NR==1{$7="P2";print;next} ($1 in k){$7=2*$7;print}' $SST > $W/sst.shared.txt
$PLINK --bfile $EUR --extract $W/snps.txt \
  --clump $W/sst.shared.txt --clump-snp-field SNP --clump-field P2 \
  --clump-p1 1 --clump-p2 1 --clump-r2 $R2 --clump-kb $KB \
  --out $W/clump --silent
awk 'NR>1 && $3!=""{print $3}' $W/clump.clumped > $W/index.snps

# 3. score files: SNP A1 BETA for index SNPs, and SNP P for range selection
awk -v keep=$W/index.snps 'BEGIN{while((getline s<keep)>0)k[s]=1} NR>1&&($1 in k){print $1,$4,$5}' $SST > $W/score.txt
awk -v OFMT=%.10g -v keep=$W/index.snps 'BEGIN{while((getline s<keep)>0)k[s]=1} NR>1&&($1 in k){print $1,2*$7}'  $SST > $W/pvals.txt   # two-sided P
cp ${REVISION_ROOT}/prs_snp_pt_ptrspanel/ranges.txt $W/ranges.txt
echo "chr${chr}: index SNPs=$(wc -l <$W/index.snps)"

# 4. score both cohorts at every threshold (plink sums dosage*BETA; mean-imputes missing)
$PLINK --bfile $GACRS --extract $W/index.snps --score $W/score.txt 1 2 3 sum \
  --q-score-range $W/ranges.txt $W/pvals.txt --out $OUT/scores/gacrs/chr${chr} --allow-no-sex --silent
$PLINK --bfile $CAMP  --extract $W/index.snps --score $W/score.txt 1 2 3 sum \
  --q-score-range $W/ranges.txt $W/pvals.txt --out $OUT/scores/camp/chr${chr}  --allow-no-sex --silent

# per-threshold SNP counts for the methods table
for lab in $(awk '{print $1}' $W/ranges.txt); do
  hi=$(awk -v l=$lab '$1==l{print $3}' $W/ranges.txt)
  echo -e "${chr}\t${lab}\t$(awk -v h=$hi '$2<=h' $W/pvals.txt | wc -l)"
done > $OUT/scores/nsnp_chr${chr}.tsv
echo "chr${chr}: done"
