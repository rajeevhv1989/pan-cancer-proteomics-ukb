import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use("Agg")
import seaborn as sns
from src.config import CANCER_LABELS, RESULTS_DIR, FIGURES_DIR


def load_aim1_results(stability_thresh: float = 0.6, top_n: int = 50) -> dict[str, pd.DataFrame]:
    """Load Aim 1 protein results for all cancers, filtered by stability.

    Args:
        stability_thresh: Minimum stability score to include a protein.
        top_n: Maximum proteins to keep per cancer after filtering.

    Returns:
        Dict mapping cancer name -> filtered protein DataFrame.
    """
    results = {}
    for cancer in CANCER_LABELS:
        path = RESULTS_DIR / f"aim1_{cancer}_proteins.csv"
        if not path.exists():
            print(f"Warning: {path} not found, skipping.")
            continue
        df = pd.read_csv(path)
        if "stability" in df.columns:
            df = df[df["stability"] >= stability_thresh]
        results[cancer] = df.head(top_n).reset_index(drop=True)
    return results


def co_occurrence_matrix(aim1_results: dict) -> pd.DataFrame:
    """Build protein x cancer co-occurrence DataFrame.

    Values are SHAP rank (1 = most important) in each cancer, NaN if not in that cancer's list.
    Adds n_cancers column = number of cancers the protein appears in.

    Args:
        aim1_results: Output of load_aim1_results().

    Returns:
        DataFrame sorted by n_cancers descending.
    """
    all_proteins: set[str] = set()
    for df in aim1_results.values():
        all_proteins.update(df["protein"].tolist())

    rows = []
    for protein in sorted(all_proteins):
        row: dict = {"protein": protein}
        for cancer, df in aim1_results.items():
            match = df[df["protein"] == protein]
            row[cancer] = float(match.index[0] + 1) if not match.empty else np.nan
        row["n_cancers"] = sum(1 for c in aim1_results if not np.isnan(row.get(c, np.nan)))
        rows.append(row)

    mat = pd.DataFrame(rows).sort_values(["n_cancers", "protein"], ascending=[False, True]).reset_index(drop=True)
    mat.to_csv(RESULTS_DIR / "aim2_cooccurrence_matrix.csv", index=False)
    return mat


def differential_expression(
    df_cases: pd.DataFrame, df_controls: pd.DataFrame, proteins: list[str]
) -> pd.DataFrame:
    """Mann-Whitney U test + BH FDR for each protein, cases vs controls.

    Args:
        df_cases: DataFrame of case samples.
        df_controls: DataFrame of control samples.
        proteins: List of protein column names to test.

    Returns:
        DataFrame with columns [protein, log2fc, pval, fdr, neg_log_fdr, sig].
    """
    results = []
    for p in proteins:
        a = df_cases[p].dropna()
        b = df_controls[p].dropna()
        if len(a) < 5 or len(b) < 5:
            continue
        _, pval = mannwhitneyu(a, b, alternative="two-sided")
        log2fc = float(a.mean() - b.mean())  # NPX is already log2
        results.append({"protein": p, "log2fc": log2fc, "pval": pval})

    res_df = pd.DataFrame(results)
    _, fdr, _, _ = multipletests(res_df["pval"], method="fdr_bh")
    res_df["fdr"]        = fdr
    res_df["neg_log_fdr"] = -np.log10(fdr.clip(1e-300))
    res_df["sig"]        = (fdr < 0.05) & (res_df["log2fc"].abs() > 0.5)
    return res_df.sort_values("fdr").reset_index(drop=True)


def volcano_plot(res_df: pd.DataFrame, title: str, save_path) -> None:
    """Volcano plot: log2FC vs -log10(FDR).

    Args:
        res_df: Output of differential_expression().
        title: Plot title.
        save_path: Path to save the figure.
    """
    from src.plots import volcano_plot_fn
    res_df = res_df.copy()
    volcano_plot_fn(res_df, title, save_path)


def run_enrichment(protein_list: list[str], save_path) -> pd.DataFrame:
    """Run Enrichr pathway enrichment on a list of protein gene symbols.

    Queries Reactome_2022 and KEGG_2021_Human. Requires internet access.

    Args:
        protein_list: List of gene symbol strings (uppercase recommended for Enrichr).
        save_path: Path to save the enrichment results CSV.

    Returns:
        Combined enrichment results DataFrame filtered to Adjusted P-value < 0.05.
    """
    import gseapy

    gene_sets = ["Reactome_2022", "KEGG_2021_Human"]
    all_results = []

    for gs in gene_sets:
        try:
            enr = gseapy.enrichr(
                gene_list=[p.upper() for p in protein_list],
                gene_sets=gs,
                outdir=None,
                no_plot=True,
            )
            df = enr.results.copy()
            df["gene_set_library"] = gs
            all_results.append(df)
        except Exception as e:
            print(f"Enrichr {gs} failed: {e}")

    if not all_results:
        return pd.DataFrame()

    combined = pd.concat(all_results, ignore_index=True)
    combined = combined[combined["Adjusted P-value"] < 0.05]
    combined = combined.sort_values("Adjusted P-value")
    combined.to_csv(save_path, index=False)
    return combined


def shared_protein_heatmap(df_full: pd.DataFrame, shared_proteins: list[str], save_path) -> None:
    """Heatmap: shared proteins x cancer types, values = z-scored mean NPX (cases vs controls).

    Args:
        df_full: Full QC-passed DataFrame with cancer label columns.
        shared_proteins: Proteins to show as rows.
        save_path: Path to save the figure.
    """
    control_mask = df_full[CANCER_LABELS].sum(axis=1) == 0
    controls_df  = df_full[control_mask]

    matrix = {}
    for cancer in CANCER_LABELS:
        cases_df = df_full[df_full[cancer] == 1]
        col_data = []
        for p in shared_proteins:
            mean_case    = cases_df[p].mean()
            mean_control = controls_df[p].mean()
            col_data.append(mean_case - mean_control)
        matrix[cancer.replace("_Cancer", "").replace("_", " ")] = col_data

    hm_df = pd.DataFrame(matrix, index=shared_proteins)
    # Z-score across cancers per protein
    hm_z = hm_df.apply(lambda r: (r - r.mean()) / (r.std() + 1e-9), axis=1)

    fig, ax = plt.subplots(figsize=(10, max(6, len(shared_proteins) * 0.35 + 2)))
    sns.heatmap(hm_z, cmap="RdBu_r", center=0, ax=ax,
                linewidths=0.3, linecolor="#ccc",
                cbar_kws={"label": "z-scored mean NPX (cases vs controls)"})
    ax.set_title("Shared pan-cancer proteins — z-scored expression")
    plt.tight_layout()
    plt.savefig(save_path, dpi=150, bbox_inches="tight")
    plt.close()
