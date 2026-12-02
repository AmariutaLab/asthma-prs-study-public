#!/usr/bin/env Rscript
PROJECT_ROOT  <- Sys.getenv("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT <- Sys.getenv("REVISION_ROOT", file.path(PROJECT_ROOT, "revision"))   # revision outputs
################################################################################
# R1.3 (final features) — SNP sets matched to each final PTRS feature's gene set, as defined in Methods (matched-region SNP comparison).
# Gene set G_F = genes actually scored for feature F's PTRS (one chr<N>_Asthma_score_file_<gene>.txt per gene).
# For every gene in G_F (from its FUSION weight file):
#   window     = all SNPs in the 1-Mb cis-window around the gene (the SNPs stored in the weight file)
#   eqtl_bonf  = window SNPs with a significant MARGINAL eQTL association: two-sided P from the per-SNP marginal eQTL
#                Z-score (weight-file column "top1" = ordinary single-SNP eQTL statistics, not the prediction model),
#                P < 0.05 / (number of cis-SNPs of that gene)
#   eqtl_p1e3  = same, at marginal eQTL P < 1e-3 (sensitivity)
# Outputs per feature key: <set>_snps.txt (deduplicated across genes) and genes.tsv.
################################################################################
suppressPackageStartupMessages(library(data.table))
ROOT <- PROJECT_ROOT; H <- file.path(REVISION_ROOT, "r13_final")
tissue_tbl <- fread(file.path(ROOT, "TWAS/rebuilt/twas_path_table_39_new.csv"))
ct_tbl     <- fread(file.path(ROOT, "TWAS/rebuilt_ct/twas_path_table_ct_new.csv"))
F <- fread(file.path(H, "final_features.tsv"))
for (i in seq_len(nrow(F))) {
  x <- F[i]; wb <- if (x$modality == "tissue") tissue_tbl[tissue == x$feature]$weights else ct_tbl[tissue == x$feature]$weights
  stopifnot(length(wb) == 1)
  sfiles <- list.files(file.path(REVISION_ROOT, x$score_dir), pattern = "^chr[0-9]+_Asthma_score_file_.*\\.txt$", full.names = TRUE)
  rows <- list(); S <- list(window = character(), eqtl_bonf = character(), eqtl_p1e3 = character())
  for (sf in sfiles) {
    gene <- sub("^chr[0-9]+_Asthma_score_file_(.*)\\.txt$", "\\1", basename(sf)); chr <- sub("^chr([0-9]+)_.*", "\\1", basename(sf))
    wf <- paste0(wb, gene, ".wgt.RDat"); if (!file.exists(wf)) stop("weight file missing: ", wf)
    e <- new.env(); load(wf, envir = e)
    if (!("top1" %in% colnames(e$wgt.matrix))) stop("no marginal eQTL (top1) column in ", wf)
    snp <- as.character(e$snps$V2); z <- as.numeric(e$wgt.matrix[, "top1"]); stopifnot(length(z) == length(snp))
    p <- 2 * pnorm(-abs(z)); ok <- !is.na(p)
    b <- snp[ok & p < 0.05 / length(snp)]; q <- snp[ok & p < 1e-3]
    S$window <- c(S$window, snp); S$eqtl_bonf <- c(S$eqtl_bonf, b); S$eqtl_p1e3 <- c(S$eqtl_p1e3, q)
    rows[[length(rows) + 1]] <- data.table(gene = gene, chr = chr, n_window = length(snp), n_eqtl_bonf = length(b), n_eqtl_p1e3 = length(q),
                                           max_abs_eqtl_z = max(abs(z), na.rm = TRUE), N = if (!is.null(e$N.tot)) e$N.tot else NA)
  }
  od <- file.path(H, "snp_sets", x$key); dir.create(od, recursive = TRUE, showWarnings = FALSE)
  g <- rbindlist(rows); fwrite(g, file.path(od, "genes.tsv"), sep = "\t")
  for (s in names(S)) writeLines(sort(unique(S[[s]])), file.path(od, paste0(s, "_snps.txt")))
  cat(sprintf("%-38s genes=%3d | window SNPs=%6d | eQTL Bonferroni=%5d (genes with >=1: %3d) | eQTL P<1e-3=%5d (genes with >=1: %3d)\n", x$key, nrow(g),
              length(unique(S$window)), length(unique(S$eqtl_bonf)), sum(g$n_eqtl_bonf > 0), length(unique(S$eqtl_p1e3)), sum(g$n_eqtl_p1e3 > 0)))
}
