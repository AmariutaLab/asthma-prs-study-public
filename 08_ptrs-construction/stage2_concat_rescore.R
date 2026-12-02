#!/usr/bin/env Rscript
################################################################################
# Stage 2 (corrected rescore): per-chromosome RDS -> per-feature concat CSVs +
# GACRS validation-set selection lists, for every modality x cohort x p-value.
#
# Same computation as PTRS_allChr_score_{gacrs,camp}_unified.RMD
# (sum all_data{_keep,_sign,} SCORE over chr 1-22; merge with phenotype; Welch t-test of
# case vs control on the GACRS validation split; selected_* = Keep vector, case mean >
# control mean), with two deliberate differences:
#   * sample membership, GACRS val/train_test split and phenotype columns are taken from the
#     archived pre-fix concat tables, so the new tables differ ONLY in the PTRS columns
#     (the RMD re-derives the split from gacrs_cases.txt with set.seed(42));
#   * per-chromosome scores are summed by IID rather than by position.
#
# Usage: Rscript stage2_concat_rescore.R [pval ...]    (default: 1 5e-05 5e-04 0_005 0_05)
################################################################################
suppressPackageStartupMessages(library(data.table))

# Paths (environment variables):
#   STAGE1_DIR    stage-1 outputs (the outputs_* directories written by ptrs_score_*.sbatch)
#   TEMPLATE_DIR  the earlier concat tables, used only for sample membership, the GACRS
#                 val/train_test split and phenotype columns
#   OUT_DIR       where the corrected per-feature tables are written
STAGE1  <- Sys.getenv("STAGE1_DIR", "outputs")
OLD     <- Sys.getenv("TEMPLATE_DIR", "templates")
OUT     <- Sys.getenv("OUT_DIR", "results_concat")

args  <- commandArgs(trailingOnly = TRUE)
PVALS <- if (length(args)) args else c("1", "5e-05", "5e-04", "0_005", "0_05")

MODS <- list(
  tissue = list(tag = "39",   summary_dir = "results_concat_39_new",
                summary_prefix = "ptrs_results_summary_gacrs", selected_prefix = "selected_gacrs_val",
                selection_label = "tissue",
                gacrs = c(focus = "outputs_39_focus_gacrs_1kg_new", pt = "outputs_39_pt_gacrs_1kg_new"),
                camp  = c(focus = "outputs_39_focus_camp_1k1k",     pt = "outputs_39_pt_camp_1k1k_new"),
                camp_suffix = "camp_1k1k"),
  ct     = list(tag = "17CT", summary_dir = "results_concat_17CT",
                summary_prefix = "ptrs_results_summary_17CT_gacrs", selected_prefix = "selected_17CT_gacrs_val",
                selection_label = "celltype",
                gacrs = c(focus = "outputs_17CT_focus_gacrs_1kg", pt = "outputs_17CT_pt_gacrs_1kg_new"),
                camp  = c(focus = "outputs_17CT_focus_camp_gtex", pt = "outputs_17CT_pt_camp_gtex_new"),
                camp_suffix = "camp_gtex")
)

# phenotype/split template: every row of the archived table minus its 3 PTRS columns
template <- function(dir) {
  f <- list.files(file.path(OLD, dir), pattern = "_results\\.csv$", full.names = TRUE)
  stopifnot(length(f) > 0)
  t <- unique(rbindlist(lapply(f, function(x)
         fread(x)[, !c("Keep_Vector", "Sign_Vector", "Without_Vector")])), by = "Sample_ID")
  t
}

# sum the three accumulators over chr 1-22 for one feature directory, keyed by IID
concat_feature <- function(fdir, feat) {
  acc <- NULL
  for (chr in 1:22) {
    fn <- function(s) file.path(fdir, sprintf("chr%d_%s_all_data%s.rds", chr, feat, s))
    if (!all(file.exists(fn("_keep"), fn("_sign"), fn("")))) next
    k <- readRDS(fn("_keep")); s <- readRDS(fn("_sign")); w <- readRDS(fn(""))
    if (is.null(k) || is.null(s) || is.null(w)) next
    d <- data.table(Sample_ID = k$IID, Keep_Vector = k$SCORE)
    d[s, Sign_Vector := i.SCORE, on = .(Sample_ID = IID)]
    d[w, Without_Vector := i.SCORE, on = .(Sample_ID = IID)]
    acc <- if (is.null(acc)) d else
      acc[d, on = "Sample_ID", `:=`(Keep_Vector = Keep_Vector + i.Keep_Vector,
                                     Sign_Vector = Sign_Vector + i.Sign_Vector,
                                     Without_Vector = Without_Vector + i.Without_Vector)]
  }
  acc
}

welch <- function(d, vt) {
  x <- d[[paste0(vt, "_Vector")]]
  tt <- t.test(x[d$asthma == 1], x[d$asthma == 0])
  data.table(Vector_Type = vt, Version = "Original", P_Value = tt$p.value,
             Mean_X = mean(x[d$asthma == 1], na.rm = TRUE), Mean_Y = mean(x[d$asthma == 0], na.rm = TRUE))
}

log_rows <- list()
for (mv in names(MODS)) {
  m <- MODS[[mv]]
  tpl <- list(gacrs_val        = template(sprintf("ptrs_results-concat_%s_gacrs_val", m$tag)),
              gacrs_train_test = template(sprintf("ptrs_results-concat_%s_gacrs_train_test", m$tag)),
              camp             = template(sprintf("ptrs_results-concat_%s_%s", m$tag, m$camp_suffix)))
  for (pv in PVALS) {
    kind <- if (pv == "1") "focus" else "pt"
    for (cohort in c("gacrs", "camp")) {
      base <- file.path(STAGE1, m[[cohort]][[kind]], pv)
      if (!dir.exists(base)) { cat("MISSING stage-1 dir:", base, "\n"); next }
      feats <- sort(list.dirs(base, recursive = FALSE, full.names = FALSE))
      splits <- if (cohort == "gacrs") c("gacrs_val", "gacrs_train_test") else "camp"
      res <- setNames(vector("list", length(splits)), splits)
      for (feat in feats) {
        sc <- concat_feature(file.path(base, feat), feat)
        if (is.null(sc)) { cat(sprintf("[%s %s %s] %s: no chromosome data, skipped\n", mv, pv, cohort, feat)); next }
        for (sp in splits) {
          d <- merge(sc, tpl[[sp]], by = "Sample_ID", all = FALSE, sort = FALSE)
          d <- d[match(tpl[[sp]]$Sample_ID, d$Sample_ID)][!is.na(Sample_ID)]   # template row order
          if (nrow(d) == 0 || uniqueN(d$asthma) < 2) next
          suffix <- if (sp == "camp") m$camp_suffix else sp
          od <- file.path(OUT, "data", pv, sprintf("ptrs_results-concat_%s_%s", m$tag, suffix))
          dir.create(od, recursive = TRUE, showWarnings = FALSE)
          fwrite(d, file.path(od, paste0(feat, "_results.csv")))
          res[[sp]] <- rbind(res[[sp]], cbind(Tissue_Type = feat, rbindlist(lapply(c("Keep", "Sign", "Without"), welch, d = d))))
          log_rows[[length(log_rows) + 1]] <- data.table(model = mv, pval = pv, split = sp, feature = feat,
                                                         n = nrow(d), n_case = sum(d$asthma == 1))
        }
      }
      if (cohort == "gacrs") {
        sdir <- file.path(OUT, m$summary_dir, pv); dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
        for (sp in splits) if (!is.null(res[[sp]]))
          fwrite(res[[sp]][order(P_Value)], file.path(sdir, sprintf("%s_%s.csv", m$summary_prefix, sub("gacrs_", "", sp))))
        v <- res[["gacrs_val"]][order(P_Value)]
        if (!is.null(v)) {
          # P=1 lists live at the summary-dir root, P+T lists under <pval>/ (meta notebook focus_path rule)
          seldir <- if (pv == "1") file.path(OUT, m$summary_dir) else sdir
          cols <- c("Tissue_Type", "Vector_Type", "Version", "P_Value", "Mean_X", "Mean_Y")
          sel_all <- v[Vector_Type == "Keep" & Mean_X > Mean_Y, ..cols]
          sel_p   <- sel_all[P_Value < 0.5]
          fwrite(sel_all, file.path(seldir, paste0(m$selected_prefix, "_all_case_gt_ctrl_keep.csv")))
          fwrite(sel_p,   file.path(seldir, sprintf("%s_by_best_%s_keep.csv", m$selected_prefix, m$selection_label)))
          fwrite(head(sel_p[order(P_Value)], 10), file.path(seldir, paste0(m$selected_prefix, "_top10_keep.csv")))
          cat(sprintf("[%s P=%s] selected (case>ctrl, Keep): %d features\n", mv, pv, nrow(sel_all)))
        }
      }
    }
  }
}
log <- rbindlist(log_rows)
fwrite(log, file.path(OUT, "stage2_manifest.csv"))
print(log[, .(features = .N, n = paste(range(n), collapse = "-")), by = .(model, pval, split)])
