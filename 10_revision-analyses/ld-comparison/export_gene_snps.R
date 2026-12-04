#!/usr/bin/env Rscript
PROJECT_ROOT  <- Sys.getenv("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT <- Sys.getenv("REVISION_ROOT", file.path(PROJECT_ROOT, "revision"))   # revision outputs
# R1.4 LD comparison — export, for every gene of the 4 primary-selection (Version 1) features, the cis-window SNPs of its
# FUSION weight file (ID, position, alleles, marginal eQTL Z) and the PTRS scoring weights actually used (score file).
suppressPackageStartupMessages(library(data.table))
ROOT <- PROJECT_ROOT; H <- file.path(REVISION_ROOT, "r14_ld")
tissue_tbl <- fread(file.path(ROOT, "TWAS/rebuilt/twas_path_table_39_new.csv"))
ct_tbl     <- fread(file.path(ROOT, "TWAS/rebuilt_ct/twas_path_table_ct_new.csv"))
F <- fread(file.path(REVISION_ROOT, "r13_final/final_features.tsv"))[grepl("_v1$", run)]
out <- list()
for (i in seq_len(nrow(F))) {
  x <- F[i]; wb <- if (x$modality == "tissue") tissue_tbl[tissue == x$feature]$weights else ct_tbl[tissue == x$feature]$weights
  for (sf in list.files(file.path(REVISION_ROOT, x$score_dir), pattern = "^chr[0-9]+_Asthma_score_file_.*\\.txt$", full.names = TRUE)) {
    gene <- sub("^chr[0-9]+_Asthma_score_file_(.*)\\.txt$", "\\1", basename(sf))
    e <- new.env(); load(paste0(wb, gene, ".wgt.RDat"), envir = e)
    s <- data.table(snp = as.character(e$snps$V2), chr = as.integer(e$snps$V1), pos = as.integer(e$snps$V4),
                    a1 = as.character(e$snps$V5), a2 = as.character(e$snps$V6), eqtl_z = as.numeric(e$wgt.matrix[, "top1"]))
    w <- fread(sf, header = FALSE, col.names = c("snp", "w_allele", "weight"))
    s <- merge(s, w, by = "snp", all.x = TRUE)
    out[[length(out) + 1]] <- s[, `:=`(key = x$key, feature = x$feature, modality = x$modality, gene = gene)]
  }
}
D <- rbindlist(out); fwrite(D, file.path(H, "gene_snps.tsv.gz"), sep = "\t")
cat(sprintf("genes=%d  rows=%d  unique SNPs=%d  SNPs with PTRS weight=%d\n", uniqueN(D[, .(key, gene)]), nrow(D), uniqueN(D$snp), sum(!is.na(D$weight))))
