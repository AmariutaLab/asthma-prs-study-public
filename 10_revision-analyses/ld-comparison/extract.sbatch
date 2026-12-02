#!/bin/bash
#SBATCH --job-name=r14_ld
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output="logs/%x.%j.out"
# Read-only genotype extraction (analysis samples x feature cis-window SNPs) -> additive dosages (.raw) per chr.
: "${PROJECT_ROOT:?set PROJECT_ROOT to the data and tool root}"
REVISION_ROOT="${REVISION_ROOT:-${PROJECT_ROOT}/revision}"
B=${PROJECT_ROOT}; H=${REVISION_ROOT}/r14_ld
for chr in $(seq 1 22); do
  $B/plink --bfile $B/GACRS_1kg/GACRS_1kg_chr${chr} --keep $H/keep_gacrs.txt --extract $H/snps.txt --recode A --out $H/geno/gacrs_chr${chr} >/dev/null 2>&1
  $B/plink --bfile $B/CAMP_GTEX/CAMP_GTEX_chr${chr} --keep $H/keep_camp.txt --extract $H/snps.txt --recode A --out $H/geno/camp_chr${chr} >/dev/null 2>&1
  echo "chr$chr gacrs=$(head -1 $H/geno/gacrs_chr${chr}.raw | wc -w) camp=$(head -1 $H/geno/camp_chr${chr}.raw | wc -w) n_g=$(wc -l < $H/geno/gacrs_chr${chr}.raw) n_c=$(wc -l < $H/geno/camp_chr${chr}.raw)"
done
echo DONE
