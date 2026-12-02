#!/usr/bin/env python3
"""Write the revised supplementary workbook.

Start: Supplementary_Tables_prior_rev.xlsx (original submission). S1-S2 are kept unchanged.
S3-S7 are rebuilt from S3.csv ... S7.csv (build_s3_s7_data.py) in the same layout as the prior workbook
(row 1 title, row 2 legend merged across the table, row 3 header; panels as bold separator rows; notes below).
Output: Supplementary_Tables_revised.xlsx
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import math
from pathlib import Path

import openpyxl
import pandas as pd
from openpyxl.styles import Alignment, Font, PatternFill

H = Path(REVISION_ROOT + "/supp_tables_rev")
wb = openpyxl.load_workbook(H / "Supplementary_Tables_prior_rev.xlsx")
HDR_FILL = PatternFill("solid", fgColor="FFD9D9D9")
BOLD = Font(name="Calibri", bold=True); TITLE = Font(name="Calibri", bold=True, size=13); BASE = Font(name="Calibri")
WRAP = Alignment(wrap_text=True, vertical="top")

TITLES = {
    "S3": "Table S3. Per-feature PTRS models retained by the feature-selection rule",
    "S4": "Table S4. Performance of tissue-level PTRS across gene lists, TWAS p-value thresholds and classifiers",
    "S5": "Table S5. Performance of cell-type-level PTRS across gene lists, TWAS p-value thresholds and classifiers",
    "S6": "Table S6. Third-feature ablation for the cross-modal PTRS + PRS models",
    "S7": "Table S7. Best-performing models across scoring categories",
}
COMMON = ("GACRS-validation and GACRS-test AUROCs were calculated in the GACRS validation set and the 20% held-out within-cohort "
          "test set (random_state = 0); models were trained on the GACRS training set. CAMP-Balanced AUROC is the mean (SD) across 100 "
          "iterations, each comprising 64 cases sampled without replacement and all 64 controls of CAMP-only (CAMP participants without "
          "reference samples). CAMP-Balanced OR is the mean across iterations with a finite OR. ORs compare the top with the bottom quartile of predicted risk. ")
ABBR = ("AUROC, area under the receiver operating characteristic curve; FOCUS, fine-mapping of causal gene sets; GTEx, Genotype-Tissue "
        "Expression; OR, odds ratio; P+T, pruning and thresholding; PRS, polygenic risk score; PTRS, polygenic transcriptomic risk score; "
        "SD, standard deviation; TWAS, transcriptome-wide association study.")
LEGENDS = {
    "S3": ("Per-feature PTRS settings retained for each gene list (FOCUS; FOCUS ∩ TWAS P+T; TWAS P+T) and candidate TWAS p-value "
           "threshold, after correction of the PTRS scoring. Candidate settings for each feature comprised the fixed classifier set (ridge "
           "logistic regression with C = 0.01, 0.1 or 1.0, LASSO, elastic net, gradient boosting and random forest with grid search; "
           "TWAS P+T restricted to the five linear classifiers) and, for FOCUS and FOCUS ∩ TWAS P+T, a hyperparameter scan of gradient "
           "boosting, histogram gradient boosting, random forest, spline logistic regression, RBF support vector machine and logistic "
           "regression, plus per-feature stacking (best setting per classifier in Tables S4 and S5). "
           "Panel A (primary two-cohort selection): settings were required to achieve AUROC > 0.53 in GACRS-test and CAMP-Balanced "
           "AUROC > 0.52; for each feature, the passing setting with the highest CAMP-Balanced AUROC is shown, and features are ranked by "
           "CAMP-Balanced AUROC. Panel B (GACRS-only selection): for each feature, the setting with the highest GACRS-validation AUROC; "
           "features with GACRS-validation AUROC > 0.5 were retained and ranked by GACRS-validation AUROC, and GACRS-test and CAMP were "
           "not used for selection. In_unified_shortlist indicates whether the feature entered the unified and cross-modal models; "
           "each FOCUS ∩ TWAS P+T feature entered once, at the threshold where it ranked highest, and TWAS P+T features served as the "
           "per-feature baseline only. ORs and P values are reported in Tables S4 and S5. Single-feature AUROCs can differ by up to 0.011 from Table S7, where the selected features were refit within "
           "the cross-modal pipeline. " + COMMON + ABBR),
    "S4": ("Performance of tissue-level PTRS for every gene list × tissue × TWAS p-value threshold × classifier, after correction of the "
           "PTRS scoring. TWAS P+T rows use the five linear classifiers of the fixed set (ridge logistic regression with C = 0.01, 0.1 or "
           "1.0, LASSO and elastic net). FOCUS ∩ TWAS P+T and FOCUS rows additionally include gradient boosting and random forest with grid "
           "search from the fixed set, and the classifiers of the hyperparameter scan (gradient boosting, histogram gradient boosting, "
           "random forest, spline logistic regression, RBF support vector machine, logistic regression and per-feature stacking); for each "
           "scan classifier, only the best setting is shown (Hyperparameters; Settings_tested gives the number of settings evaluated), "
           "chosen as the setting with the highest CAMP-Balanced AUROC among those passing the primary filter, or the highest "
           "CAMP-Balanced AUROC if none passed. FOCUS gene lists are not thresholded (P = 1). A tissue was evaluated at a threshold only if "
           "at least one gene–tissue pair passed the threshold and upstream heritability quality control. Passes_primary_filter marks "
           "settings with GACRS-test AUROC > 0.53 and CAMP-Balanced AUROC > 0.52. GACRS-test P values are two-sided Welch t-tests "
           "comparing predicted probabilities between cases and controls. For the scan classifiers, ORs and P values were obtained by "
           "refitting the best setting on the GACRS training set with the same inputs, splits and random seeds as the scan (the refit "
           "reproduced the scan AUROCs exactly). " + COMMON + ABBR),
    "S5": ("Performance of cell-type-level PTRS across the OneK1K peripheral blood mononuclear cell types for every gene list × cell type × "
           "TWAS p-value threshold × classifier, after correction of the PTRS scoring. Classifiers, best-setting choice for the "
           "hyperparameter scan, thresholds, filters, ORs and P values are as in Table S4. " + COMMON + ABBR),
    "S6": ("Feature-count ablation for the cross-modal PTRS + PRS models. Each baseline model comprises the selected tissue and cell-type "
           "PTRS pair integrated with PRS-CS or PRS-CSx using the selected integration model (Integration_model). Every other shortlisted "
           "feature of the same gene list was added individually as a third PTRS input (for FOCUS ∩ TWAS P+T at its selected threshold, "
           "with its selected per-feature classifier), and the model was refit with the same integration setting. PTRS inputs are out-of-fold "
           "predicted probabilities in GACRS training data; PRS inputs are z-standardized. Delta values are relative to the corresponding "
           "baseline pair; the 95% interval is the 2.5th–97.5th percentile of the paired difference across the same 100 balanced CAMP "
           "iterations, and Fraction_iterations_improved is the fraction of those iterations in which the third feature increased AUROC. "
           "Panel A, primary two-cohort selection; Panel B, GACRS-only selection. " + COMMON + ABBR),
    "S7": ("Best-performing model within each scoring category, recomputed from the frozen per-sample predictions of each model after "
           "correction of the PTRS scoring. Panel A, primary two-cohort selection (feature and model selection used GACRS-test and "
           "CAMP-Balanced AUROC); Panel B, GACRS-only selection (selection used GACRS-validation AUROC only). Variant-level baselines are "
           "PRS-CS and PRS-CSx, shown both with genetic ancestry proportions (logistic regression of the PRS and ADMIXTURE K = 5 ancestry proportions estimated against the 1000 Genomes reference; the version "
           "reported in the main text and Figure 4) and as the PRS score alone, and genome-wide SNP P+T scores at the threshold selected under "
           "each procedure. CAMP scores use the OneK1K-panel CAMP genotypes for PRS with ancestry proportions and the tissue SNP P+T score, and the "
           "GTEx-panel CAMP genotypes for the PRS score alone and the cell-type SNP P+T score. TWAS P+T single features are the best linear model across the four TWAS "
           "p-value thresholds. Unified models combine all shortlisted features of one modality; cross-modal models combine the top tissue "
           "and cell-type PTRS with PRS. CAMP-only full AUROC and P values use all 597 cases and 64 controls; P values are two-sided Welch "
           "t-test P values comparing predicted scores between cases and controls. Rank Addition models output rank sums rather than "
           "probabilities. Delta_CAMP_Balanced_vs_PRS_CSx is relative to the PRS-CSx baseline with ancestry proportions of the same panel. "
           "Because CAMP informed selection in Panel A, Panel A CAMP values reflect cross-cohort consistency rather than independent "
           "validation. " + COMMON + ABBR),
}
NOTES = {
    "S4": "Note. Rows with blank GACRS_test_P are degenerate fits (LASSO or elastic net with all coefficients shrunk to zero): predictions are constant, AUROC = 0.5 and OR = 1, and the Welch t-test P value is undefined.",
    "S5": "Note. Rows with blank GACRS_test_P are degenerate fits (LASSO or elastic net with all coefficients shrunk to zero): predictions are constant, AUROC = 0.5 and OR = 1, and the Welch t-test P value is undefined.",
    "S7": "Note. Values agree with the consolidated performance table (Selection comparison). For the three Rank Addition models, tied ranks change AUROCs by ≤ 0.0001 relative to the model-selection scan.",
}
P_COLS = {"GACRS_test_P", "CAMP_only_full_P"}
INT_COLS = set()


def fmt(c, v):
    if v is None or (isinstance(v, float) and math.isnan(v)): return None
    if c in P_COLS: return f"{v:.2e}"
    if isinstance(v, float):
        if math.isinf(v): return "Inf"
        return round(v, 4)
    return v


def write(name, df, panel_col=None, widths=None):
    idx = wb.sheetnames.index(name); del wb[name]; ws = wb.create_sheet(name, idx)
    cols = [c for c in df.columns if c != panel_col]; n = len(cols)
    ws.cell(1, 1, TITLES[name]).font = TITLE
    ws.cell(2, 1, LEGENDS[name]).alignment = WRAP; ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=n)
    ws.row_dimensions[2].height = max(60, 15 * math.ceil(len(LEGENDS[name]) / (n * 13)))
    for j, c in enumerate(cols, 1):
        x = ws.cell(3, j, c); x.font = BOLD; x.fill = HDR_FILL; x.alignment = Alignment(wrap_text=True, vertical="center")
    r = 4
    groups = [(None, df)] if panel_col is None else list(df.groupby(panel_col, sort=False))
    for k, (pn, g) in enumerate(groups):
        if pn is not None:
            ws.cell(r, 1, f"Panel {'AB'[k]}. {pn}").font = BOLD; r += 1
        for row in g[cols].itertuples(index=False):
            for j, (c, v) in enumerate(zip(cols, row), 1):
                ws.cell(r, j, fmt(c, v)).font = BASE
            r += 1
    if name in NOTES:
        r += 1; ws.cell(r, 1, NOTES[name]).alignment = WRAP; ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=n)
        ws.row_dimensions[r].height = 45
    for j, c in enumerate(cols, 1):
        w = (widths or {}).get(c, min(45, max(12, len(c) + 2)))
        ws.column_dimensions[openpyxl.utils.get_column_letter(j)].width = w
    ws.freeze_panes = "A4"
    return ws


rd = lambda f: pd.read_csv(H / f)
write("S3", rd("S3.csv"), "Selection", {"Feature": 30, "Hyperparameters": 60, "Selected_classifier": 26, "Modality": 18, "Gene list": 18})
write("S4", rd("S4.csv"), None, {"Feature": 38, "Gene list": 18, "Classifier": 26, "Hyperparameters": 60})
write("S5", rd("S5.csv"), None, {"Feature": 22, "Gene list": 18, "Classifier": 26, "Hyperparameters": 60})
write("S6", rd("S6.csv"), "Selection", {"Integration_model": 50, "Anchor_pair": 36, "Third_Feature": 34, "Experiment_Type": 34})
write("S7", rd("S7.csv"), "Selection", {"Category": 44, "Gene list": 24, "Features": 36, "Classifier": 60})
wb.save(H / "Supplementary_Tables_revised.xlsx")
print(wb.sheetnames)
