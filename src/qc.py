import gc
import pandas as pd
import numpy as np
from src.config import MISSING_THRESH, ID_COL, CANCER_LABELS, SEX_COL


def run_qc(df: pd.DataFrame, protein_cols: list[str]) -> tuple[pd.DataFrame, list[str], dict]:
    """Run all QC checks on the raw dataset.

    Steps:
        1. Remove duplicate participant IDs (keep first).
        2. Drop proteins missing in more than MISSING_THRESH fraction of samples.
        3. Impute remaining missing values with per-protein median.
        4. Remove extreme outlier samples (sample mean NPX > 5 IQR from median).

    Args:
        df: Raw DataFrame from load_raw().
        protein_cols: List of protein column names.

    Returns:
        clean_df: QC-passed DataFrame.
        clean_protein_cols: Protein columns after dropping high-missingness ones.
        qc_report: Dict summarising what was removed/changed.
    """
    report = {}

    n_before = len(df)
    df = df.drop_duplicates(subset=ID_COL).reset_index(drop=True)
    report["duplicates_removed"] = n_before - len(df)

    missing_frac = df[protein_cols].isnull().mean()
    keep_proteins = missing_frac[missing_frac <= MISSING_THRESH].index.tolist()
    report["proteins_dropped_missing"] = len(protein_cols) - len(keep_proteins)
    report["proteins_kept"] = len(keep_proteins)

    # Drop high-missingness columns in-place to free memory before imputation
    drop_cols = [c for c in protein_cols if c not in keep_proteins]
    df.drop(columns=drop_cols, inplace=True)
    del missing_frac, drop_cols
    gc.collect()
    protein_cols = keep_proteins

    # Impute column-by-column to avoid building a full duplicate matrix
    medians = df[protein_cols].median()
    for col in protein_cols:
        if df[col].isnull().any():
            df[col] = df[col].fillna(medians[col])
    del medians
    gc.collect()

    sample_means = df[protein_cols].mean(axis=1)
    q1, q3 = sample_means.quantile([0.25, 0.75])
    iqr = q3 - q1
    outlier_mask = (sample_means < q1 - 5 * iqr) | (sample_means > q3 + 5 * iqr)
    report["outlier_samples_removed"] = int(outlier_mask.sum())
    df = df[~outlier_mask].reset_index(drop=True)

    print(f"QC complete: {report}")
    return df, protein_cols, report


def build_case_control(
    df: pd.DataFrame, protein_cols: list[str], cancer: str
) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Build a sex-stratified binary case-control dataset for one cancer type.

    Cases = participants with cancer label == 1.
    Controls = participants with ALL six cancer labels == 0 (pure controls),
    further restricted by biological sex for sex-specific cancers:
      - Prostate_Cancer: male controls only
      - Breast_Cancer, Endometrial_Cancer: female controls only
      - All others (Lung, Colorectal, Melanoma): both sexes

    Sex is sourced from Sex_for_stratification (UKB field p31), fully populated.

    Args:
        df: QC-passed DataFrame (must contain SEX_COL).
        protein_cols: List of protein column names.
        cancer: One of CANCER_LABELS.

    Returns:
        combined: DataFrame of cases + controls (sorted by eid for chronological split).
        X: Protein feature matrix as numpy array.
        y: Binary label array.
    """
    SEX_FILTER = {
        "Prostate_Cancer":    "Male",
        "Breast_Cancer":      "Female",
        "Endometrial_Cancer": "Female",
    }

    other_cancers = [c for c in CANCER_LABELS if c != cancer]
    cases    = df[df[cancer] == 1]
    pure_ctrl = df[(df[cancer] == 0) & (df[other_cancers].sum(axis=1) == 0)]

    if cancer in SEX_FILTER and SEX_COL in df.columns:
        sex = SEX_FILTER[cancer]
        controls = pure_ctrl[pure_ctrl[SEX_COL] == sex]
        print(f"{cancer}: {len(cases):,} cases, {len(controls):,} {sex.lower()} controls "
              f"(from {len(pure_ctrl):,} pure controls)")
    else:
        controls = pure_ctrl
        print(f"{cancer}: {len(cases):,} cases, {len(controls):,} controls")

    combined = pd.concat([cases, controls], ignore_index=True)
    combined = combined.sort_values(ID_COL).reset_index(drop=True)

    X = combined[protein_cols].values
    y = combined[cancer].values

    return combined, X, y
