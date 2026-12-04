#!/usr/bin/env python3
"""Unified + cross-modal stage, built from the PUBLIC notebooks (asthma-prs-study-public 9bdab24), revision 2026-10.

Runs: {focus,overlap}_v{1,2}   (FOCUS / FOCUS∩TWAS-P+T gene lists x Version 1 paper rule / Version 2 GACRS-tuned)
Per run: meta_model_exploration_unified (tissue, ct) -> integrated_ptrs_prs_unified_unimodal (tissue, ct);
         integrated_ptrs_prs_unified (cross-modal).
Changes vs the public notebooks (beyond paths / run parameters):
  meta     item 1  shortlist + per-feature classifier from build_shortlists.py (version rule over the full candidate
                   pool incl. tuned settings and per-feature stacking [item 2]) instead of the min(test, CAMP-bal) rule
           V1/V2   unified classifiers also scored on GACRS val; top unified classifier = highest CAMP-only Bal (V1,
                   paper) or highest GACRS val (V2) -> unified_selected.json
  unimodal item 4  unified model = that selected unified classifier (public code hard-coded RF for both modalities)
           V2      every model also scored on GACRS val; selection on GACRS val.
           V1/V2   PRS-CS phi=auto (EUR LD) and PRS-CSx phi=auto/META = software defaults, no PRS tuning
                   (2026-10-18; V2 previously used GACRS-val winners, archived in archive_v2_tunedPRS_2026-10-18)
  cross    item 10 features = top-1 tissue + top-1 cell type of the shortlist (V1 by CAMP-bal, V2 by GACRS val),
                   not the hard-coded cd4_naive + Esophagus_Mucosa
           item 9  per-feature probability transform uses that feature's exact selected classifier + hyper-parameters
                   (public code used sklearn-default GB)
           V2      final model chosen on GACRS val
  all      final model = best integrated model by CAMP-only Bal (V1) / GACRS val (V2) -> selected_model.json
Items 3, 5, 6, 7, 8 are already fixed in the public code.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import json
import re
from pathlib import Path

H = Path(REVISION_ROOT + "/v1_paper_pipeline")
SRC = H / "public_src"


def rep(s, old, new, n=1):
    assert s.count(old) == n, f"anchor x{s.count(old)} (want {n}): {old[:80]!r}"
    return s.replace(old, new)


def load(name):
    nb = json.loads((SRC / name).read_text())
    return nb, nb["cells"]


def get(C, k): return "".join(C[k]["source"])
def put(C, k, s): C[k]["source"] = s.splitlines(keepends=True)


def save(nb, path):
    for c in nb["cells"]:
        if c["cell_type"] == "code": c["outputs"], c["execution_count"] = [], None
    path.write_text(json.dumps(nb, indent=1))


def set_paths(s, run, mv):
    s, n1 = re.subn(r"INPUT_ROOT(\s*)= Path\('[^']*'\)", lambda m: f"INPUT_ROOT{m.group(1)}= Path('{run}/inputs')", s)
    s, n2 = re.subn(r"OUTPUT_ROOT(\s*)= Path\('[^']*'\)", lambda m: f"OUTPUT_ROOT{m.group(1)}= Path('{run}/data/predictions')", s)
    s, n3 = re.subn(r"MODEL_VERSION = '\w+'", f"MODEL_VERSION = '{mv}'", s, count=1)
    assert (n1, n2, n3) == (1, 1, 1), (n1, n2, n3)
    return s


# 7 unified classifiers exactly as defined in the public meta notebook (cell 11)
UNIFIED_DEFS = '''skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
UNIFIED_MODELS = {
    'Ridge (C=0.01)': LogisticRegression(penalty='l2', C=0.01, solver='liblinear', max_iter=1000),
    'Ridge (C=0.1)':  LogisticRegression(penalty='l2', C=0.1,  solver='liblinear', max_iter=1000),
    'Ridge (C=1.0)':  LogisticRegression(penalty='l2', C=1.0,  solver='liblinear', max_iter=1000),
    'Lasso (C=0.1)':  LogisticRegression(penalty='l1', C=0.1,  solver='liblinear', max_iter=1000),
    'Elastic Net':    LogisticRegressionCV(
        penalty='elasticnet', solver='saga', l1_ratios=[0.1, 0.3, 0.5, 0.7, 0.9],
        Cs=[0.001, 0.01, 0.1, 1.0], cv=5, max_iter=2000, random_state=42,
    ),
    'Gradient Boosting': GradientBoostingClassifier(
        n_estimators=100, max_depth=2, learning_rate=0.05,
        min_samples_leaf=20, subsample=0.8, random_state=42,
    ),
    'RF (GridSearch)': GridSearchCV(
        RandomForestClassifier(random_state=42),
        param_grid={
            'n_estimators': [50, 100, 200],
            'max_depth': [2, 3, 5, None],
            'min_samples_leaf': [10, 20, 50],
            'max_features': [1, 'sqrt', 'log2'],
        },
        cv=skf, scoring='roc_auc', n_jobs=-1, refit=True,
    ),
}
'''

# Per-feature classifier builder (item 9): original 7 per-feature models + tuned-scan families + stacking, with the
# exact definitions used when the per-feature results were produced (meta cell 11; focus_tuning/tune_focus_perfeature.py;
# v1_paper_pipeline/stacking_perfeature/stack_perfeature.py).
PF_BUILDER = '''import ast, re
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import SplineTransformer
from sklearn.svm import SVC

def make_per_feature_estimator(model_name, params=''):
    """REVISION (item 9): the feature's exact selected per-feature classifier and hyper-parameters."""
    p = ast.literal_eval(params) if isinstance(params, str) and params.strip().startswith('{') else {}
    if model_name == 'RF (GridSearch)':
        return GridSearchCV(RandomForestClassifier(random_state=SEED),
                            param_grid={'n_estimators': [50, 100, 200], 'max_depth': [2, 3, 5, None],
                                        'min_samples_leaf': [10, 20, 50], 'max_features': [1, 'sqrt', 'log2']},
                            cv=StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED),
                            scoring='roc_auc', n_jobs=-1, refit=True)
    if model_name == 'Gradient Boosting':   # per-feature configuration (not sklearn defaults)
        return GradientBoostingClassifier(n_estimators=100, max_depth=2, learning_rate=0.05,
                                          min_samples_leaf=20, subsample=0.8, random_state=SEED)
    if model_name.startswith('Ridge') or model_name.startswith('Lasso'):
        C = float(re.search(r'C=([0-9.]+)', model_name).group(1))
        return LogisticRegression(penalty='l1' if model_name.startswith('Lasso') else 'l2', C=C,
                                  solver='liblinear', max_iter=1000)
    if model_name == 'Elastic Net':
        return LogisticRegressionCV(penalty='elasticnet', solver='saga', l1_ratios=[0.1, 0.3, 0.5, 0.7, 0.9],
                                    Cs=[0.001, 0.01, 0.1, 1.0], cv=5, max_iter=2000, random_state=42)
    if model_name == 'Logistic regression':
        return LogisticRegression(solver='liblinear', max_iter=1000).set_params(**p)
    if model_name == 'Spline logistic':
        return make_pipeline(SplineTransformer(degree=3), LogisticRegression(solver='liblinear', max_iter=2000)).set_params(**p)
    if model_name == 'Random forest (wide)':
        return RandomForestClassifier(random_state=42, n_jobs=1).set_params(**p)
    if model_name == 'Gradient boosting (wide)':
        return GradientBoostingClassifier(random_state=42).set_params(**p)
    if model_name == 'HistGradientBoosting':
        return HistGradientBoostingClassifier(random_state=42).set_params(**p)
    if model_name == 'SVM (RBF)':
        return SVC(kernel='rbf', probability=True, random_state=42).set_params(**p)
    if model_name == 'Stacking (LR+RF+GB)':
        return StackingClassifier(
            estimators=[('lr', LogisticRegression(C=0.1, solver='liblinear', max_iter=1000)),
                        ('rf', RandomForestClassifier(n_estimators=100, max_depth=3, min_samples_leaf=20, random_state=42)),
                        ('gb', GradientBoostingClassifier(n_estimators=50, max_depth=2, learning_rate=0.05, random_state=42))],
            final_estimator=LogisticRegression(solver='liblinear', max_iter=1000), cv=5)
    raise ValueError(f"unsupported per-feature model: {model_name}")

'''

PRS_VAL_WINNER = '''# --- Version 2 (GACRS-tuned): PRS-CS phi and PRS-CSx phi/LDREF = GACRS-val winners by raw-PRS AUC ---
def _val_winner(csv, by_ldref, val_ids):
    d = pd.read_csv(csv); phi = [c for c in d.columns if 'ϕ' in c][0]
    d = d[d['IID'].isin(val_ids)]
    keys = [phi] + (['LDREF'] if by_ldref else [])
    aucs = {k: roc_auc_score(g['PHENO'], g['PRS']) for k, g in d.groupby(keys)}
    best = max(aucs, key=aucs.get)
    print("  val AUCs: " + ", ".join(f"{k}={v:.4f}" for k, v in sorted(aucs.items(), key=lambda kv: -kv[1])[:4]))
    return best[0] if isinstance(best, tuple) and not by_ldref else best
'''


def make_meta(run, mv, v):
    nb, C = load("meta_model_exploration_unified.ipynb")
    s = set_paths(get(C, 2), run, mv)
    s += f'''
# === REVISION 2026-10 run parameters ===
DESIGN_VERSION = {v}   # 1 = paper rule (CAMP-only Bal), 2 = GACRS-tuned (GACRS val only)
SHORTLIST_CSV  = ARTIFACT_ROOT / 'shortlist.csv'   # written by build_shortlists.py
cfg['focus_val_base'] = str(PTRS_ROOT / 'data' / '1' / ('ptrs_results-concat_39_gacrs_val' if MODEL_VERSION == 'tissue'
                                                       else 'ptrs_results-concat_17CT_gacrs_val'))
print(f"DESIGN_VERSION = {{DESIGN_VERSION}}; shortlist <- {{SHORTLIST_CSV}}")
'''
    put(C, 2, s)
    s = get(C, 6)
    s = rep(s, "focus_summary = pd.read_csv(cfg['focus_path'])\ncol_name = 'Tissue_Type' if 'Tissue_Type' in focus_summary.columns else 'Tissue'\naudit_features = sorted(focus_summary[col_name].dropna().unique())\n",
            "# REVISION: features = the version-rule shortlist (build_shortlists.py); the GACRS-val case>control\n"
            "# direction filter (Stage 1) was already applied upstream to every candidate feature.\n"
            "audit_features = sorted(pd.read_csv(SHORTLIST_CSV)['Feature'])\n")
    s = rep(s, 'print(f"Validation-set audit ({cfg[\'focus_path\']}): {len(focus_tissues)} {cfg[\'feature_label_plural\']}")',
            'print(f"Version-{DESIGN_VERSION} shortlist: {len(focus_tissues)} {cfg[\'feature_label_plural\']}")')
    put(C, 6, s)
    put(C, 21, '''# === REVISION 2026-10 (code fix, item 1): per-feature selection per the paper ===
# Shortlist and each feature's classifier come from build_shortlists.py over the full per-feature candidate pool
# (7 models above + tuned scan [kNN excluded] + per-feature stacking):
#   Version 1: (feature, classifier) passing GACRS test AUC > 0.53 AND CAMP-only Bal AUC > 0.52; per feature the
#              passing classifier with the highest CAMP-only Bal AUC; ranked by CAMP-only Bal AUC.
#   Version 2: per feature the classifier with the highest GACRS-val AUC; keep VAL_AUC > 0.5; ranked by VAL_AUC.
# (Replaces the public code's min(GACRS test, CAMP-bal) rule, which the paper does not describe.)
best_valid_per_feature = pd.read_csv(SHORTLIST_CSV)
consistent_features = best_valid_per_feature.copy()
best_valid_per_feature.to_csv(ARTIFACT_ROOT / 'best_valid_per_feature.csv', index=False)
consistent_features.to_csv(ARTIFACT_ROOT / 'consistent_features.csv', index=False)
print(f"=== Version-{DESIGN_VERSION} shortlist: {len(consistent_features)} {cfg['feature_label_plural']} ===")
print(consistent_features.to_string(index=False))
''')
    s = get(C, 27)
    s = '''# --- REVISION: GACRS validation split, z-scored with GACRS-train statistics (selection set for Version 2) ---
_vl = []
for feat in combined_tissues:
    _d = pd.read_csv(Path(cfg['focus_val_base']) / f'{feat}_results.csv', index_col=0)
    _d['Tissue'] = feat
    _vl.append(_d[['Tissue', 'Keep_Vector', 'asthma']])
_vl = pd.concat(_vl).reset_index()
val_wide = _vl.pivot_table(index='Sample_ID', columns='Tissue', values='Keep_Vector')
val_wide['asthma'] = _vl.drop_duplicates('Sample_ID').set_index('Sample_ID')['asthma']
for col in combined_tissues:
    val_wide[col] = (val_wide[col] - norm_stats[col]['mean']) / norm_stats[col]['std']
X_val, y_val = val_wide[combined_tissues], val_wide['asthma']
print(f"GACRS val: {len(y_val)} samples ({int(y_val.sum())} cases)")

''' + s
    s = rep(s, "    tm.fit(X_train, y_train)\n", "    tm.fit(X_train, y_train)\n    v_auc = roc_auc_score(y_val, tm.predict_proba(X_val)[:, 1])\n")
    s = rep(s, "        'CAMP_ONLY_FULL_P': co_p,\n", "        'CAMP_ONLY_FULL_P': co_p,\n        'VAL_AUC': v_auc,\n")
    s += '''
# === REVISION: top unified classifier — Version 1: highest CAMP-only Bal AUC (paper); Version 2: highest GACRS val ===
import json
_key = 'AUC' if DESIGN_VERSION == 1 else 'VAL_AUC'
_sel = balanced_df.sort_values(_key, ascending=False).iloc[0]
json.dump({'method': _sel['Method'], 'selected_by': 'CAMP-only Bal AUC' if DESIGN_VERSION == 1 else 'GACRS val AUC',
           'VAL_AUC': float(_sel['VAL_AUC']), 'GACRS_AUC': float(_sel['GACRS_AUC']),
           'CAMP_ONLY_BAL_AUC': float(_sel['AUC']), 'CAMP_ONLY_BAL_AUC_std': float(_sel['AUC_std']),
           'features': combined_tissues}, open(ARTIFACT_ROOT / 'unified_selected.json', 'w'), indent=1)
print(f"\\nSELECTED unified classifier ({'CAMP-bal' if DESIGN_VERSION == 1 else 'GACRS val'}): {_sel['Method']} | "
      f"val {_sel['VAL_AUC']:.4f} test {_sel['GACRS_AUC']:.4f} CAMP-bal {_sel['AUC']:.4f} ± {_sel['AUC_std']:.4f}")
print(balanced_df[['Method', 'VAL_AUC', 'GACRS_AUC', 'AUC', 'AUC_std']].to_string(index=False))
'''
    put(C, 27, s)
    return nb


def make_unimodal(run, mv, v):
    nb, C = load("integrated_ptrs_prs_unified_unimodal.ipynb")
    s = set_paths(get(C, 2), run, mv)
    s = rep(s, "cfg = CONFIG[MODEL_VERSION]\n", "cfg = dict(CONFIG[MODEL_VERSION])\n")
    s += f'''
# === REVISION 2026-10 run parameters ===
DESIGN_VERSION = {v}   # 1 = paper rule (CAMP-only Bal), 2 = GACRS-tuned (GACRS val only)
cfg['val_ptrs_base'] = str(INPUT_ROOT / 'combine' / 'data' / '1' / ('ptrs_results-concat_39_gacrs_val' if MODEL_VERSION == 'tissue'
                                                                   else 'ptrs_results-concat_17CT_gacrs_val'))
'''
    put(C, 2, s)
    s = get(C, 9) + '''
# --- REVISION: GACRS validation split, z-scored with GACRS-train statistics ---
_vl = []
for feat in combined_tissues:
    _d = pd.read_csv(Path(cfg['val_ptrs_base']) / f'{feat}_results.csv', index_col=0)
    _d['Tissue'] = feat
    _vl.append(_d[['Tissue', 'Keep_Vector', 'asthma']])
_vl = pd.concat(_vl).reset_index()
val_wide = _vl.pivot_table(index='Sample_ID', columns='Tissue', values='Keep_Vector')
val_wide['asthma'] = _vl.drop_duplicates('Sample_ID').set_index('Sample_ID')['asthma']
for col in combined_tissues:
    val_wide[col] = (val_wide[col] - norm_stats[col]['mean']) / norm_stats[col]['std']
X_val, y_val = val_wide[combined_tissues], val_wide['asthma']
print(f"GACRS val: {len(y_val)} ({int(y_val.sum())} cases)")
'''
    put(C, 9, s)
    s = get(C, 11)
    if False:   # 2026-10-18: PRS-CS/PRS-CSx fixed at software defaults in both versions (no PRS tuning)
        s = rep(s, "phi_col_cs  = 'PRS-CS(ϕ)'\n", "phi_col_cs  = 'PRS-CS(ϕ)'\n" + PRS_VAL_WINNER + '''PRSCS_PHI = _val_winner(f"{files_dir}/{import_prefix}_prscs-gacrs-only-data-melt-admixture.csv", False, set(X_val.index))
PRSCSX_PHI, PRSCSX_LDREF = _val_winner(f"{files_dir}/{import_prefix}_prscsx_gacrs-only-data-melt-admixture.csv", True, set(X_val.index))
print(f"GACRS-val winners -> PRS-CS {PRSCS_PHI}; PRS-CSx {PRSCSX_PHI}/{PRSCSX_LDREF}")
''')
    put(C, 11, s)
    put(C, 13, UNIFIED_DEFS + '''
# === REVISION 2026-10 (code fix, item 4): unified PTRS model = the unified classifier selected in
#     meta_model_exploration_unified (Version 1: highest CAMP-only Bal [paper: RF tissue, GB cell type];
#     Version 2: highest GACRS val). The public code hard-coded RF GridSearch for both modalities. ===
import json
SEL_UNIFIED = json.load(open(OUTPUT_ROOT / cfg['meta_model_dir'] / 'unified_selected.json'))
print(f"Unified model: {SEL_UNIFIED['method']} (selected by {SEL_UNIFIED['selected_by']})")
_est = clone(UNIFIED_MODELS[SEL_UNIFIED['method']])
if isinstance(_est, GridSearchCV):
    _est.fit(X_train, y_train)
    unified_model = _est.best_estimator_
    print(f"Best params: {_est.best_params_}")
else:
    unified_model = _est

unified_train_oof = cross_val_predict(unified_model, X_train, y_train, cv=skf, method='predict_proba')[:, 1]
unified_model.fit(X_train, y_train)
unified_test      = unified_model.predict_proba(X_test)[:, 1]
unified_camp_only = unified_model.predict_proba(X_camp_only)[:, 1]
unified_val       = unified_model.predict_proba(X_val)[:, 1]

print(f"Unified PTRS only — GACRS val AUC:  {roc_auc_score(y_val, unified_val):.4f}")
print(f"Unified PTRS only — GACRS test AUC: {roc_auc_score(y_test, unified_test):.4f}")
print(f"Unified PTRS only — CAMP-only AUC:  {roc_auc_score(y_camp_only, unified_camp_only):.4f}")

unified_rows = []
append_predictions(unified_rows, X_train.index.tolist(),     unified_train_oof, y_train.values,
                   cohort='GACRS_train_OOF', model_version=MODEL_VERSION)
append_predictions(unified_rows, X_val.index.tolist(),       unified_val,       y_val.values,
                   cohort='GACRS_val',       model_version=MODEL_VERSION)
append_predictions(unified_rows, X_test.index.tolist(),      unified_test,      y_test.values,
                   cohort='GACRS_test',      model_version=MODEL_VERSION)
append_predictions(unified_rows, X_camp_only.index.tolist(), unified_camp_only, y_camp_only.values,
                   cohort='CAMP_only',       model_version=MODEL_VERSION)
unified_predictions_df = pd.DataFrame(unified_rows).rename(columns={'score': 'unified_PTRS'})
unified_predictions_df.to_csv(ARTIFACT_DIR / 'unified_ptrs.csv', index=False)
print(f"Saved -> {ARTIFACT_DIR / 'unified_ptrs.csv'}  ({len(unified_predictions_df)} rows)")
''')
    s = get(C, 15) + '''
# REVISION: integrated GACRS-val matrix
val_wide['unified_PTRS'] = unified_val
df_integrated_val = val_wide[['unified_PTRS', 'asthma'] + combined_tissues].merge(
    prs_gacrs[['PRS_CS_z', 'PRS_CSx_z']], left_index=True, right_index=True, how='inner')
print(f"Integrated GACRS val:   {len(df_integrated_val)}")
'''
    put(C, 15, s)
    s = rep(get(C, 19), "EVAL_SETS = ['GACRS Test', 'CAMP-only Full', 'CAMP-only Balanced']",
            "EVAL_SETS = ['GACRS Val', 'GACRS Test', 'CAMP-only Full', 'CAMP-only Balanced']")
    put(C, 19, s)
    s = get(C, 21)
    s = rep(s, "        df_integrated_camp_only[['unified_PTRS', prs_col]],\n    )\n",
            "        df_integrated_camp_only[['unified_PTRS', prs_col]],\n        df_integrated_val[['unified_PTRS', prs_col]],\n    )\n")
    s = rep(s, "y_int_camp_only = df_integrated_camp_only['asthma']\n", "y_int_camp_only = df_integrated_camp_only['asthma']\ny_int_val       = df_integrated_val['asthma']\n")
    s = rep(s, "    Xtr, Xte, Xco = make_2feature(prs_col)\n", "    Xtr, Xte, Xco, Xva = make_2feature(prs_col)\n")
    s = rep(s, "        co_preds   = model.predict_proba(Xco)[:, 1]\n",
            "        co_preds   = model.predict_proba(Xco)[:, 1]\n"
            "        evaluate_predictions(method_name, 'GACRS Val', y_int_val.values, model.predict_proba(Xva)[:, 1], results_target)\n")
    s = rep(s, "    rank_co   = rank_norm(Xco['unified_PTRS']) + rank_norm(Xco[prs_col])\n",
            "    rank_co   = rank_norm(Xco['unified_PTRS']) + rank_norm(Xco[prs_col])\n"
            "    evaluate_predictions('Rank Addition', 'GACRS Val', y_int_val.values,\n"
            "                         rank_norm(Xva['unified_PTRS']) + rank_norm(Xva[prs_col]), results_target)\n")
    put(C, 21, s)
    s = get(C, 23)
    s = rep(s, "    Xco = df_integrated_camp_only[features]\n", "    Xco = df_integrated_camp_only[features]\n    Xva = df_integrated_val[features]\n")
    s = rep(s, "        full_name  = f\"Direct ({prs_label}) + {method_name}\"\n",
            "        full_name  = f\"Direct ({prs_label}) + {method_name}\"\n"
            "        evaluate_predictions(full_name, 'GACRS Val', y_int_val.values, model.predict_proba(Xva)[:, 1], results_direct)\n")
    put(C, 23, s)
    s = get(C, 25) + '''

# === REVISION: final unified + PRS model — Version 1: highest CAMP-only Bal (paper); Version 2: highest GACRS val ===
import json
_es = 'CAMP-only Balanced' if DESIGN_VERSION == 1 else 'GACRS Val'
_pool = all_results[all_results['Approach'].str.startswith('Unified PTRS')]
_sel = _pool[_pool['Eval_Set'] == _es].sort_values('AUC', ascending=False).iloc[0]
_rows = all_results[(all_results['Approach'] == _sel['Approach']) & (all_results['Method'] == _sel['Method'])]
print(f"\\n=== SELECTED ({_es}): {_sel['Approach']} | {_sel['Method']} ===")
print(_rows[['Eval_Set', 'AUC', 'AUC_std', 'OR', 'P_Value']].to_string(index=False))
json.dump({'approach': _sel['Approach'], 'method': _sel['Method'], 'selected_on': _es,
           'unified_model': SEL_UNIFIED['method'], 'features': combined_tissues,
           'prscs_phi': PRSCS_PHI, 'prscsx_phi': PRSCSX_PHI, 'prscsx_ldref': PRSCSX_LDREF,
           'metrics': {r['Eval_Set']: {'AUC': float(r['AUC']), 'AUC_std': None if pd.isna(r['AUC_std']) else float(r['AUC_std']),
                                       'OR': float(r['OR'])} for _, r in _rows.iterrows()}},
          open(ARTIFACT_DIR / 'selected_model.json', 'w'), indent=1)
'''
    put(C, 25, s)
    return nb


def make_crossmodal(run, v):
    nb, C = load("integrated_ptrs_prs_unified.ipynb")
    s = get(C, 2)
    s = rep(s, "ROOT = Path.cwd()\n", f"ROOT = Path('{run}')   # REVISION: run directory\nDESIGN_VERSION = {v}\n")
    put(C, 2, s)
    s = get(C, 4)
    s = rep(s, "    candidates = [\n        ROOT / 'data' / name,           # clean repo: 09/data/<name>/\n",
            "    candidates = [\n        ROOT / 'inputs' / 'combine' / 'data' / '1' / name,   # REVISION: run input tree\n        ROOT / 'data' / name,           # clean repo: 09/data/<name>/\n")
    a = s.index("PTRS_FEATURES = ["); b = s.index("for f in PTRS_FEATURES:", a)
    s = s[:a] + '''# === REVISION 2026-10 (code fix, item 10): top-1 tissue + top-1 cell type of the version-rule shortlist
#     (Version 1: highest CAMP-only Bal AUC, paper; Version 2: highest GACRS-val AUC), with the feature's exact
#     selected per-feature classifier — instead of the hard-coded cd4_naive + Esophagus_Mucosa ===
def _top1(mv):
    cf = pd.read_csv(ROOT / 'data' / 'predictions' / f'meta_model_{mv}' / 'shortlist.csv')
    r = cf.sort_values('CAMP_ONLY_BAL_AUC' if DESIGN_VERSION == 1 else 'VAL_AUC', ascending=False).iloc[0]
    print(f"  top-1 {mv}: {r['Feature']} [P<{r['Threshold']}] {r['Model']} {r['Params'] if isinstance(r['Params'], str) else ''} | "
          f"val {r['VAL_AUC']:.4f} test {r['GACRS_AUC']:.4f} CAMP-bal {r['CAMP_ONLY_BAL_AUC']:.4f}")
    return r
_ct, _ti = _top1('ct'), _top1('tissue')
def _p(r): return r['Params'] if isinstance(r['Params'], str) else ''
PTRS_FEATURES = [
    {'name': _ct['Feature'], 'modality': 'ct', 'best_per_feature_model': _ct['Model'], 'params': _p(_ct),
     'gacrs_path': _resolve_ptrs_base('ptrs_results-concat_17CT_gacrs_train_test') / f"{_ct['Feature']}_results.csv",
     'camp_path':  _resolve_ptrs_base('ptrs_results-concat_17CT_camp_gtex')        / f"{_ct['Feature']}_results.csv",
     'val_path':   _resolve_ptrs_base('ptrs_results-concat_17CT_gacrs_val')        / f"{_ct['Feature']}_results.csv"},
    {'name': _ti['Feature'], 'modality': 'tissue', 'best_per_feature_model': _ti['Model'], 'params': _p(_ti),
     'gacrs_path': _resolve_ptrs_base('ptrs_results-concat_39_gacrs_train_test') / f"{_ti['Feature']}_results.csv",
     'camp_path':  _resolve_ptrs_base('ptrs_results-concat_39_camp_1k1k')        / f"{_ti['Feature']}_results.csv",
     'val_path':   _resolve_ptrs_base('ptrs_results-concat_39_gacrs_val')        / f"{_ti['Feature']}_results.csv"},
]
''' + s[b:]
    s = rep(s, "FILES_DIR = _resolve_files_dir()\n", "FILES_DIR = ROOT / 'inputs' / 'files'   # REVISION: run input tree\n")
    if False:   # 2026-10-18: PRS-CS/PRS-CSx fixed at software defaults in both versions (no PRS tuning)
        s = rep(s, "PRSCS_PHI    = 'ϕ=auto'\nPRSCSX_PHI   = 'ϕ=auto'\nPRSCSX_LDREF = 'META'\n", PRS_VAL_WINNER + '''_val_ids = set(pd.read_csv(PTRS_FEATURES[0]['val_path'])['Sample_ID'])
PRSCS_PHI = _val_winner(PRSCS_GACRS_CSV, False, _val_ids)
PRSCSX_PHI, PRSCSX_LDREF = _val_winner(PRSCSX_GACRS_CSV, True, _val_ids)
print(f"GACRS-val winners -> PRS-CS {PRSCS_PHI}; PRS-CSx {PRSCSX_PHI}/{PRSCSX_LDREF}")
''')
    put(C, 4, s)
    s = get(C, 8)
    s = rep(s, "combined_features = sorted(feat_names)\n", '''# REVISION: GACRS validation split
val_long = []
for f in PTRS_FEATURES:
    d = pd.read_csv(f['val_path'], index_col=0)
    d['Tissue'] = f['name']
    val_long.append(d[['Tissue', 'Keep_Vector', 'asthma']])
val_long = pd.concat(val_long).reset_index()
val_wide = val_long.pivot_table(index='Sample_ID', columns='Tissue', values='Keep_Vector')
val_wide['asthma'] = val_long.drop_duplicates('Sample_ID').set_index('Sample_ID')['asthma']
val_wide = val_wide.dropna(subset=feat_names)
print(f"\\nGACRS val samples with both features: {len(val_wide)}  (cases {int(val_wide['asthma'].sum())})")

combined_features = sorted(feat_names)
''')
    put(C, 8, s)
    s = get(C, 10)
    s = rep(s, "    camp_wide[col]  = (camp_wide[col]  - m) / s\n", "    camp_wide[col]  = (camp_wide[col]  - m) / s\n    val_wide[col]   = (val_wide[col]   - m) / s\n")
    s = rep(s, "y_camp      = camp_wide['asthma']\n", "y_camp      = camp_wide['asthma']\nX_val       = val_wide[combined_features]\ny_val       = val_wide['asthma']\n")
    put(C, 10, s)
    s = get(C, 12)
    a = s.index("def make_per_feature_estimator(model_name):"); b = s.index("feat_to_model = {", a)
    s = s[:a] + PF_BUILDER + s[b:]
    s = rep(s, "feat_to_model = {f['name']: f['best_per_feature_model'] for f in PTRS_FEATURES}\n",
            "feat_to_model = {f['name']: f['best_per_feature_model'] for f in PTRS_FEATURES}\nfeat_to_params = {f['name']: f['params'] for f in PTRS_FEATURES}\n")
    s = rep(s, "    est = make_per_feature_estimator(feat_to_model[feat])\n", "    est = make_per_feature_estimator(feat_to_model[feat], feat_to_params[feat])\n")
    s = rep(s, "        print(f\"\\n  [{feat}] best RF params: {est.best_params_}\")\n", "        print(f\"\\n  [{feat}] best grid params: {est.best_params_}\")\n")
    s = rep(s, "    pred_cm = best.predict_proba(Xcm1d)[:, 1]\n", "    pred_cm = best.predict_proba(Xcm1d)[:, 1]\n    pred_va = best.predict_proba(X_val[[feat]].values)[:, 1]\n")
    s = rep(s, "    camp_wide[feat]                = pred_cm\n", "    camp_wide[feat]                = pred_cm\n    val_wide[feat]                 = pred_va\n")
    s = rep(s, "    for sid, p, y in zip(camp_wide.index, pred_cm, y_camp.values):\n",
            "    for sid, p, y in zip(val_wide.index, pred_va, y_val.values):\n"
            "        oof_rows.append({'sample_id': sid, 'feature': feat, 'cohort': 'GACRS_val',\n"
            "                         'score': p, 'y_true': int(y)})\n"
            "    for sid, p, y in zip(camp_wide.index, pred_cm, y_camp.values):\n")
    s = rep(s, "X_camp  = camp_wide[combined_features]\n", "X_camp  = camp_wide[combined_features]\nX_val   = val_wide[combined_features]\n")
    put(C, 12, s)
    s = get(C, 16)
    s = rep(s, "y_int_camp  = df_int_camp['asthma']\n", '''y_int_camp  = df_int_camp['asthma']
df_int_val  = val_wide[['asthma'] + combined_features].merge(
    prs_df[['PRS_CS_z', 'PRS_CSx_z']], left_index=True, right_index=True, how='inner')
y_int_val   = df_int_val['asthma']
print(f"Integrated GACRS val:   {len(df_int_val)}")
''')
    put(C, 16, s)
    s = get(C, 20)
    s = rep(s, "        camp_p = model.predict_proba(Xcamp)[:, 1]\n", "        camp_p = model.predict_proba(Xcamp)[:, 1]\n        val_p  = model.predict_proba(df_int_val[features])[:, 1]\n")
    s = rep(s, "        evaluate(full_name, 'GACRS Test',         y_int_test.values, test_p, results_direct)\n",
            "        evaluate(full_name, 'GACRS Val',          y_int_val.values,  val_p,  results_direct)\n"
            "        evaluate(full_name, 'GACRS Test',         y_int_test.values, test_p, results_direct)\n")
    s = rep(s, "    test_rs = rank_sum(Xte); camp_rs = rank_sum(Xcamp)\n", "    test_rs = rank_sum(Xte); camp_rs = rank_sum(Xcamp); val_rs = rank_sum(df_int_val[features])\n")
    s = rep(s, "    evaluate(name_ra, 'GACRS Test',         y_int_test.values, test_rs, results_direct)\n",
            "    evaluate(name_ra, 'GACRS Val',          y_int_val.values,  val_rs,  results_direct)\n"
            "    evaluate(name_ra, 'GACRS Test',         y_int_test.values, test_rs, results_direct)\n")
    put(C, 20, s)
    s = get(C, 22)
    s = rep(s, "    camp_p = model.predict_proba(Xcamp)[:, 1]\n", "    camp_p = model.predict_proba(Xcamp)[:, 1]\n    val_p  = model.predict_proba(df_int_val[cols])[:, 1]\n")
    s = rep(s, "    evaluate(name, 'GACRS Test',         y_int_test.values, test_p, results_prs_only)\n",
            "    evaluate(name, 'GACRS Val',          y_int_val.values,  val_p,  results_prs_only)\n"
            "    evaluate(name, 'GACRS Test',         y_int_test.values, test_p, results_prs_only)\n")
    put(C, 22, s)
    s = get(C, 24)
    s = rep(s, "    camp_p = camp_wide[feat].values\n", "    camp_p = camp_wide[feat].values\n    val_p  = val_wide[feat].values\n")
    s = rep(s, "    evaluate(name, 'GACRS Test',         y_test.values, test_p, results_feat_only)\n",
            "    evaluate(name, 'GACRS Val',          y_val.values,  val_p,  results_feat_only)\n"
            "    evaluate(name, 'GACRS Test',         y_test.values, test_p, results_feat_only)\n")
    put(C, 24, s)
    s = get(C, 26)
    s = rep(s, "# Per-eval-set ranking\n", '''# === REVISION: final cross-modal model (Direct integrations) — Version 1: highest CAMP-only Bal (paper);
#     Version 2: highest GACRS val ===
import json
_es = 'CAMP-only Balanced' if DESIGN_VERSION == 1 else 'GACRS Val'
_pool = all_results[(all_results['Approach'] == 'Direct') & (all_results['Eval_Set'] == _es)]
SELECTED = _pool.loc[_pool['AUC'].idxmax()]
_sel_rows = all_results[(all_results['Approach'] == SELECTED['Approach']) & (all_results['Method'] == SELECTED['Method'])]
print(f"=== SELECTED ({_es}): {SELECTED['Method']} ===")
print(_sel_rows[['Eval_Set', 'AUC', 'AUC_std', 'OR', 'P_Value']].to_string(index=False))
json.dump({'approach': SELECTED['Approach'], 'method': SELECTED['Method'], 'selected_on': _es,
           'features': combined_features, 'per_feature_models': feat_to_model, 'per_feature_params': feat_to_params,
           'prscs_phi': PRSCS_PHI, 'prscsx_phi': PRSCSX_PHI, 'prscsx_ldref': PRSCSX_LDREF,
           'metrics': {r['Eval_Set']: {'AUC': float(r['AUC']), 'AUC_std': None if pd.isna(r['AUC_std']) else float(r['AUC_std']),
                                       'OR': float(r['OR'])} for _, r in _sel_rows.iterrows()}},
          open(OUT_DIR / 'selected_model.json', 'w'), indent=1)

# Per-eval-set ranking
''')
    put(C, 26, s)
    s = get(C, 28)
    s = rep(s, "rank1 = all_results[all_results['Eval_Set']=='CAMP-only Balanced'].sort_values('AUC', ascending=False).iloc[0]\n",
            "# REVISION: rank-1 = the SELECTED cross-modal model (cell above), reported on CAMP-only Balanced\n"
            "rank1 = all_results[(all_results['Eval_Set']=='CAMP-only Balanced') & (all_results['Approach']==SELECTED['Approach']) & (all_results['Method']==SELECTED['Method'])].iloc[0]\n")
    put(C, 28, s)
    return nb


if __name__ == "__main__":
    for tag in ["focus", "overlap"]:
        for v in [1, 2]:
            run = H / "runs" / f"{tag}_v{v}"; run.mkdir(parents=True, exist_ok=True)
            stage1, stage2 = [], []
            for mv in ["tissue", "ct"]:
                save(make_meta(run, mv, v), run / f"meta_{mv}.ipynb"); stage1.append(f"meta_{mv}.ipynb")
                save(make_unimodal(run, mv, v), run / f"unimodal_{mv}.ipynb"); stage2.append(f"unimodal_{mv}.ipynb")
            save(make_crossmodal(run, v), run / "crossmodal.ipynb"); stage1.append("crossmodal.ipynb")
            (run / "stage1.txt").write_text("\n".join(stage1) + "\n"); (run / "stage2.txt").write_text("\n".join(stage2) + "\n")
            print(run.name, stage1, stage2)
