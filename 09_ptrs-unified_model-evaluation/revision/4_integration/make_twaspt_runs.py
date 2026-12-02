#!/usr/bin/env python3
"""Run copies of the PUBLIC meta_model_exploration_TWAS_PT.ipynb (asthma-prs-study-public 9bdab24) on the
bim-corrected PTRS. Changes vs the public notebook (all in code cells, printed into each run):
  1. paths/run parameters (INPUT_ROOT, OUTPUT_ROOT, MODEL_VERSION, P_VAL)
  2. CODE FIX: TWAS P+T per-feature models restricted to the 5 penalized linear models stated in the paper
     (STAR Methods: ridge C in {0.01, 0.1, 1.0}, LASSO C=0.1, CV elastic net) — the public code also fit GB and RF.
"""
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")   # data and tool root
REVISION_ROOT = os.environ.get("REVISION_ROOT", os.path.join(PROJECT_ROOT, "revision"))   # revision outputs
import json
import re
from pathlib import Path

H = Path(REVISION_ROOT + "/v1_paper_pipeline")
SRC = H / "public_src/meta_model_exploration_TWAS_PT.ipynb"
RUNS = H / "twas_pt/runs"; RUNS.mkdir(parents=True, exist_ok=True)
LINEAR_FIX = """
# === CODE FIX (revision 2026-10): TWAS P+T per-feature models = penalized linear only, as stated in the paper ===
LINEAR_MODELS = ['Ridge (C=0.01)', 'Ridge (C=0.1)', 'Ridge (C=1.0)', 'Lasso (C=0.1)', 'Elastic Net']
tissue_models = {k: v for k, v in tissue_models.items() if k in LINEAR_MODELS}
assert list(tissue_models) == LINEAR_MODELS, list(tissue_models)
print(f"TWAS P+T linear-only fix: {list(tissue_models)}")
"""
names = []
for mv in ["tissue", "ct"]:
    for pv in ["5e-05", "5e-04", "0_005", "0_05"]:
        nb = json.loads(SRC.read_text()); hit = {"cfg": 0, "models": 0}
        for c in nb["cells"]:
            if c["cell_type"] != "code": continue
            s = "".join(c["source"])
            if "INPUT_ROOT         = Path(" in s:
                s = re.sub(r"INPUT_ROOT\s*= Path\('[^']*'\)", f"INPUT_ROOT         = Path('{H}/inputs_fixed')", s)
                s = re.sub(r"OUTPUT_ROOT\s*= Path\('[^']*'\)", f"OUTPUT_ROOT        = Path('{H}/twas_pt/data/predictions')", s)
                s = re.sub(r"MODEL_VERSION = '\w+'", f"MODEL_VERSION = '{mv}'", s, count=1)
                s = re.sub(r"P_VAL         = '[\w-]+'", f"P_VAL         = '{pv}'", s, count=1)
                hit["cfg"] += 1
            if re.search(r"^tissue_models = \{", s, re.M):
                s = s.rstrip() + "\n" + LINEAR_FIX; hit["models"] += 1
            c["source"] = s.splitlines(keepends=True); c["outputs"] = []; c["execution_count"] = None
        assert hit == {"cfg": 1, "models": 1}, hit
        n = f"twas_pt_{mv}__P{pv}.ipynb"; (RUNS / n).write_text(json.dumps(nb, indent=1)); names.append(n)
(RUNS / "runs.txt").write_text("\n".join(names) + "\n")
print("\n".join(names))
