"""
Compare two SHAP fold-stability computation methods:
  - Method A (current code): SHAP on training partition within each fold
  - Method B (manuscript-stated): SHAP on validation partition within each fold

Outputs a CSV and prints a summary table showing, per protein per cancer:
  - stability_train  (Method A)
  - stability_val    (Method B)
  - delta            (B - A)
  - in_final_train   (stability_train >= 0.6)
  - in_final_val     (stability_val   >= 0.6)
  - decision_changes (protein would be included/excluded differently)

Run from project root:
    python notebooks/compare_shap_fold_methods.py
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd
import lightgbm as lgb
import shap
from sklearn.model_selection import StratifiedKFold

from src.config import (
    DATA_FILE, CV_FOLDS, RANDOM_STATE, TOP_N_PROTEINS, RESULTS_DIR, CANCER_LABELS
)
from src.data_loader import load_raw
from src.qc import run_qc, build_case_control

STABILITY_THRESHOLD = 0.6
# Which cancers to run. Set to CANCER_LABELS to run all; subset for speed.
CANCERS_TO_RUN = ["Prostate_Cancer", "Breast_Cancer",
                  "Colorectal_Cancer", "Endometrial_Cancer", "Melanoma"]

LGBM_PARAMS = dict(
    n_estimators=150,
    verbose=-1,
    random_state=RANDOM_STATE,
    n_jobs=-1,
)


def fold_stability_train(X_train, y_train, protein_cols, top_n=TOP_N_PROTEINS):
    """Current code: SHAP computed on the TRAINING partition within each fold."""
    skf = StratifiedKFold(n_splits=CV_FOLDS, shuffle=True, random_state=RANDOM_STATE)
    appearances = {p: 0 for p in protein_cols}

    for fold, (tr_idx, _) in enumerate(skf.split(X_train, y_train), 1):
        m = lgb.LGBMClassifier(**LGBM_PARAMS)
        m.fit(X_train[tr_idx], y_train[tr_idx])
        exp = shap.TreeExplainer(m)
        sv = exp.shap_values(X_train[tr_idx])          # training partition
        sv = sv[1] if isinstance(sv, list) else sv
        top = set(np.argsort(np.abs(sv).mean(axis=0))[-top_n:])
        for i in top:
            appearances[protein_cols[i]] += 1
        print(f"  [train] fold {fold}: {len(tr_idx)} train, top-{top_n} SHAP computed on train partition")

    return pd.DataFrame([
        {"protein": p, "stability_train": appearances[p] / CV_FOLDS}
        for p in protein_cols
    ])


def fold_stability_val(X_train, y_train, protein_cols, top_n=TOP_N_PROTEINS):
    """Manuscript-stated method: SHAP computed on the VALIDATION partition within each fold."""
    skf = StratifiedKFold(n_splits=CV_FOLDS, shuffle=True, random_state=RANDOM_STATE)
    appearances = {p: 0 for p in protein_cols}

    for fold, (tr_idx, val_idx) in enumerate(skf.split(X_train, y_train), 1):
        m = lgb.LGBMClassifier(**LGBM_PARAMS)
        m.fit(X_train[tr_idx], y_train[tr_idx])
        exp = shap.TreeExplainer(m)
        sv = exp.shap_values(X_train[val_idx])          # validation partition
        sv = sv[1] if isinstance(sv, list) else sv
        top = set(np.argsort(np.abs(sv).mean(axis=0))[-top_n:])
        for i in top:
            appearances[protein_cols[i]] += 1
        print(f"  [val]   fold {fold}: {len(val_idx)} val samples, top-{top_n} SHAP computed on val partition")

    return pd.DataFrame([
        {"protein": p, "stability_val": appearances[p] / CV_FOLDS}
        for p in protein_cols
    ])


def run_comparison_for_cancer(df, protein_cols, cancer):
    print(f"\n{'='*70}")
    print(f"Cancer: {cancer}")
    print(f"{'='*70}")

    combined, X, y = build_case_control(df, protein_cols, cancer)
    n_cases = int(y.sum())
    n_ctrl  = int((y == 0).sum())
    print(f"  Cases={n_cases:,}  Controls={n_ctrl:,}  Total={len(y):,}")

    # Use 80% as "training set" (same as main pipeline)
    from sklearn.model_selection import train_test_split
    X_train, _, y_train, _ = train_test_split(
        X, y, test_size=0.20, stratify=y, random_state=RANDOM_STATE
    )
    print(f"  Training split: {len(y_train):,} samples\n")

    print("Running Method A (training partition SHAP)...")
    df_train = fold_stability_train(X_train, y_train, protein_cols)

    print("\nRunning Method B (validation partition SHAP)...")
    df_val = fold_stability_val(X_train, y_train, protein_cols)

    merged = df_train.merge(df_val, on="protein")
    merged["delta"] = merged["stability_val"] - merged["stability_train"]
    merged["in_final_train"] = merged["stability_train"] >= STABILITY_THRESHOLD
    merged["in_final_val"]   = merged["stability_val"]   >= STABILITY_THRESHOLD
    merged["decision_change"] = merged["in_final_train"] != merged["in_final_val"]
    merged["cancer"] = cancer

    return merged


def summarise(merged_all):
    """Print a human-readable comparison summary."""
    print("\n" + "="*70)
    print("SUMMARY: Proteins whose TIER ASSIGNMENT WOULD CHANGE")
    print("(stability ≥ 0.6 in one method but not the other)")
    print("="*70)

    changed = merged_all[merged_all["decision_change"]].copy()
    if changed.empty:
        print("\nNo proteins change their selected/excluded status across any cancer. ✓")
    else:
        for _, row in changed.iterrows():
            direction = "ADDED by val method" if row["in_final_val"] else "REMOVED by val method"
            print(f"  {row['cancer']:25s}  {row['protein']:20s}  "
                  f"train={row['stability_train']:.2f}  val={row['stability_val']:.2f}  "
                  f"delta={row['delta']:+.2f}  → {direction}")

    print("\n" + "="*70)
    print("STABILITY DELTA DISTRIBUTION (Method B − Method A)")
    print("="*70)
    for cancer in CANCERS_TO_RUN:
        sub = merged_all[merged_all["cancer"] == cancer]["delta"]
        if sub.empty:
            continue
        print(f"  {cancer:30s}  mean={sub.mean():+.4f}  "
              f"std={sub.std():.4f}  max={sub.max():+.4f}  min={sub.min():+.4f}")

    print("\n" + "="*70)
    print("KEY PROTEINS: stability scores side by side")
    print("="*70)
    key_proteins = ["KLK3", "AGER", "WFDC2", "CEACAM5", "CGA", "MSMB"]
    kp = merged_all[merged_all["protein"].isin(key_proteins)].sort_values(
        ["protein", "cancer"]
    )[["cancer", "protein", "stability_train", "stability_val", "delta",
       "in_final_train", "in_final_val", "decision_change"]]
    print(kp.to_string(index=False))


def main():
    print("Loading and QC-ing data...")
    df_raw, protein_cols_raw = load_raw()
    df, protein_cols, qc_report = run_qc(df_raw, protein_cols_raw)
    print(f"QC done. Proteins: {len(protein_cols)}  Participants: {len(df):,}")
    del df_raw

    all_results = []
    for cancer in CANCERS_TO_RUN:
        result = run_comparison_for_cancer(df, protein_cols, cancer)
        all_results.append(result)

    merged_all = pd.concat(all_results, ignore_index=True)

    out_path = RESULTS_DIR / "shap_method_comparison.csv"
    merged_all.to_csv(out_path, index=False)
    print(f"\nFull results saved to: {out_path}")

    summarise(merged_all)


if __name__ == "__main__":
    main()
