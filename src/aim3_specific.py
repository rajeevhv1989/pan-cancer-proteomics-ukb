import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use("Agg")
import seaborn as sns
from src.config import CANCER_LABELS, RESULTS_DIR, FIGURES_DIR


def specificity_score(cooccurrence_df: pd.DataFrame) -> pd.DataFrame:
    """Add specificity metrics to the co-occurrence matrix.

    Adds:
        best_cancer: Cancer where the protein ranks highest (lowest rank number).
        best_rank: Rank number in the best cancer (lower = more important).
        other_mean_rank: Mean rank in all other cancers where it appears.
        specificity_ratio: other_mean_rank / best_rank (higher = more specific).

    Args:
        cooccurrence_df: Output of aim2_shared.co_occurrence_matrix().

    Returns:
        DataFrame sorted by n_cancers asc, specificity_ratio desc.
    """
    df = cooccurrence_df.copy()
    rank_cols = [c for c in CANCER_LABELS if c in df.columns]

    df["best_cancer"] = df[rank_cols].idxmin(axis=1)
    df["best_rank"]   = df[rank_cols].min(axis=1)

    def other_mean(row):
        other = [c for c in rank_cols if c != row["best_cancer"]]
        vals  = row[other].dropna()
        return float(vals.mean()) if len(vals) > 0 else np.nan

    df["other_mean_rank"]   = df.apply(other_mean, axis=1)
    df["specificity_ratio"] = df["other_mean_rank"] / df["best_rank"]

    df = df.sort_values(
        ["n_cancers", "specificity_ratio", "protein"],
        ascending=[True, False, True],
        na_position="last",
    ).reset_index(drop=True)

    df.to_csv(RESULTS_DIR / "aim3_specificity_scores.csv", index=False)
    return df


def cross_cancer_boxplot(df_full: pd.DataFrame, protein: str, save_path) -> None:
    """Boxplot of protein NPX across all six cancer case groups and pure controls.

    Args:
        df_full: Full QC-passed DataFrame.
        protein: Protein column name to plot.
        save_path: Path to save the figure.
    """
    groups = {
        "Controls": df_full[df_full[CANCER_LABELS].sum(axis=1) == 0][protein]
    }
    for c in CANCER_LABELS:
        label = c.replace("_Cancer", "").replace("_", " ")
        groups[label] = df_full[df_full[c] == 1][protein]

    plot_data = []
    for grp, vals in groups.items():
        for v in vals.dropna():
            plot_data.append({"Group": grp, "NPX": v})

    pdata = pd.DataFrame(plot_data)
    palette = ["#888"] + ["#5b8dee", "#e05050", "#2dba8c", "#f0a030", "#9d7aff", "#e06090"]

    fig, ax = plt.subplots(figsize=(11, 4))
    sns.boxplot(data=pdata, x="Group", y="NPX", ax=ax,
                palette=palette[:len(groups)],
                flierprops=dict(marker="o", ms=2, alpha=0.3))
    ax.set_title(f"{protein.upper()} NPX across cancer groups")
    ax.set_ylabel("NPX (log2)")
    plt.xticks(rotation=20, ha="right")
    plt.tight_layout()
    plt.savefig(save_path, dpi=150)
    plt.close()


def top_specific_proteins(specificity_df: pd.DataFrame, cancer: str, top_n: int = 5) -> list[str]:
    """Get the top_n most specific proteins for a given cancer.

    Filters to proteins where best_cancer == cancer and n_cancers == 1,
    then falls back to n_cancers <= 2 if needed.

    Args:
        specificity_df: Output of specificity_score().
        cancer: Target cancer label.
        top_n: How many proteins to return.

    Returns:
        List of protein names.
    """
    subset = specificity_df[specificity_df["best_cancer"] == cancer]
    strict = subset[subset["n_cancers"] == 1]
    if len(strict) >= top_n:
        return strict["protein"].head(top_n).tolist()
    return subset.sort_values("specificity_ratio", ascending=False)["protein"].head(top_n).tolist()
