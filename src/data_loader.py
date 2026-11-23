import polars as pl
import pandas as pd
from src.config import DATA_FILE, CANCER_LABELS, ID_COL, SEX_COL


def load_raw() -> tuple[pd.DataFrame, list[str]]:
    """Load pan_cancer_olink.csv and return (df, protein_cols).

    Uses polars for fast loading, then converts to pandas.
    Missing values encoded as empty string, "NA", or "NaN" are treated as NaN.

    Returns:
        df: Full DataFrame with eid, cancer labels, and protein columns.
        protein_cols: List of protein column names (lowercase gene symbols).
    """
    # Cast protein columns to Float32 in polars before converting to pandas —
    # halves peak RAM (~1.2 GB → ~0.6 GB for the protein matrix).
    df_pl = pl.read_csv(DATA_FILE, null_values=["", "NA", "NaN"])

    # Columns that must not be cast to Float32 (non-protein metadata)
    non_protein_set = {ID_COL, SEX_COL} | set(CANCER_LABELS)
    # Clinical metadata columns (strings/dates) — keep as-is
    clinical_prefixes = ("Age_", "Clinical_", "Smoking_", "Alcohol_", "Blood_", "Deceased_",
                         "Death_", "Primary_", "Overall_", "Sex_", "Genetic_Sex",
                         "_Diagnosis_", "_Lead_Time_", "_Temporal_")
    non_protein_set |= {c for c in df_pl.columns
                        if any(c.startswith(p) or p in c for p in clinical_prefixes)}
    protein_cast = {
        col: pl.Float32
        for col in df_pl.columns
        if col not in non_protein_set
    }
    df_pl = df_pl.with_columns([
        pl.col(c).cast(pl.Float32) for c in protein_cast
    ])

    df = df_pl.to_pandas()

    non_protein = {ID_COL, SEX_COL} | set(CANCER_LABELS) | (non_protein_set - {ID_COL, SEX_COL} - set(CANCER_LABELS))
    protein_cols = [c for c in df.columns if c not in non_protein and c[0].islower()]

    for col in CANCER_LABELS:
        if col in df.columns:
            df[col] = df[col].fillna(0).astype("int8")

    print(f"Loaded: {df.shape[0]:,} rows x {df.shape[1]:,} columns")
    print(f"Protein features: {len(protein_cols):,}")
    for label in CANCER_LABELS:
        n = df[label].sum()
        print(f"  {label}: {n:,} cases ({n/len(df)*100:.1f}%)")

    return df, protein_cols
