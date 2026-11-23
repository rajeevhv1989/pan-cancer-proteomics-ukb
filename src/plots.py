import numpy as np
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use("Agg")
from sklearn.metrics import roc_curve
from sklearn.calibration import calibration_curve


def roc_curve_plot(y_true: np.ndarray, y_prob: np.ndarray, auroc: float, ci: tuple,
                   cancer: str, save_path) -> None:
    """Plot ROC curve with AUROC and 95% CI annotation.

    Args:
        y_true: True binary labels.
        y_prob: Predicted probabilities.
        auroc: AUROC point estimate.
        ci: (ci_lower, ci_upper) tuple.
        cancer: Cancer name for plot title.
        save_path: Path to save the figure.
    """
    fpr, tpr, _ = roc_curve(y_true, y_prob)
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.plot(fpr, tpr, lw=2, color="#5b8dee",
            label=f"AUROC = {auroc:.3f} (95% CI {ci[0]:.3f}–{ci[1]:.3f})")
    ax.plot([0, 1], [0, 1], ls="--", color="#888", lw=1)
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.set_title(f"{cancer.replace('_', ' ')} — ROC Curve")
    ax.legend(loc="lower right", fontsize=9)
    plt.tight_layout()
    plt.savefig(save_path, dpi=150)
    plt.close()


def calibration_plot(y_true: np.ndarray, y_prob: np.ndarray, cancer: str, save_path) -> None:
    """Reliability diagram (calibration plot).

    Args:
        y_true: True binary labels.
        y_prob: Predicted probabilities.
        cancer: Cancer name for plot title.
        save_path: Path to save the figure.
    """
    fraction_pos, mean_pred = calibration_curve(y_true, y_prob, n_bins=10, strategy="uniform")
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot(mean_pred, fraction_pos, "o-", color="#5b8dee", label="Model")
    ax.plot([0, 1], [0, 1], ls="--", color="#888", lw=1, label="Perfect calibration")
    ax.set_xlabel("Mean predicted probability")
    ax.set_ylabel("Fraction of positives")
    ax.set_title(f"{cancer.replace('_', ' ')} — Calibration")
    ax.legend(fontsize=9)
    plt.tight_layout()
    plt.savefig(save_path, dpi=150)
    plt.close()


def shap_beeswarm(shap_values: np.ndarray, X_df, protein_cols: list[str],
                  cancer: str, save_path, top_n: int = 20) -> None:
    """SHAP beeswarm plot for top_n proteins.

    Args:
        shap_values: Array of SHAP values (n_samples x n_proteins).
        X_df: DataFrame of feature values aligned with shap_values columns.
        protein_cols: Protein column names.
        cancer: Cancer name for plot title.
        save_path: Path to save the figure.
        top_n: Number of top proteins to show.
    """
    import shap
    import pandas as pd

    mean_abs = np.abs(shap_values).mean(axis=0)
    top_idx = np.argsort(mean_abs)[-top_n:][::-1]
    top_proteins = [protein_cols[i] for i in top_idx]

    explanation = shap.Explanation(
        values=shap_values[:, top_idx],
        data=X_df[:, top_idx] if isinstance(X_df, np.ndarray) else X_df[top_proteins].values,
        feature_names=top_proteins,
    )
    # beeswarm doesn't accept ax + plot_size together; let it create its own figure
    shap.plots.beeswarm(explanation, max_display=top_n, show=False,
                        plot_size=(8, 0.4 * top_n + 2))
    plt.title(f"{cancer.replace('_', ' ')} — SHAP Beeswarm (top {top_n})")
    plt.tight_layout()
    plt.savefig(save_path, dpi=150, bbox_inches="tight")
    plt.close()


def volcano_plot_fn(res_df, cancer: str, save_path) -> None:
    """Volcano plot: log2FC vs -log10(FDR).

    Args:
        res_df: DataFrame with columns protein, log2fc, fdr, neg_log_fdr, sig.
        cancer: Cancer or context label for title.
        save_path: Path to save the figure.
    """
    fig, ax = plt.subplots(figsize=(8, 6))
    ns = res_df[~res_df["sig"]]
    sig = res_df[res_df["sig"]]
    ax.scatter(ns["log2fc"],  ns["neg_log_fdr"],  c="#888", alpha=0.4, s=12, label="NS")
    ax.scatter(sig["log2fc"], sig["neg_log_fdr"], c="#e05050", alpha=0.8, s=18, label="FDR<0.05 & |FC|>0.5")
    ax.axhline(-np.log10(0.05), ls="--", c="#aaa", lw=0.8)
    ax.set_xlabel("log2 fold change (cases vs controls)")
    ax.set_ylabel("-log10(FDR)")
    ax.set_title(f"{cancer} — Volcano plot")
    ax.legend(fontsize=9)
    plt.tight_layout()
    plt.savefig(save_path, dpi=150)
    plt.close()


def umap_scatter(Z2d: np.ndarray, labels: dict, title: str, save_path) -> None:
    """2D UMAP scatter plot coloured by cancer label groups.

    Args:
        Z2d: (n_samples, 2) array of UMAP coordinates.
        labels: Dict mapping group name -> boolean mask array.
        title: Plot title.
        save_path: Path to save the figure.
    """
    palette = ["#888888", "#e05050", "#5b8dee", "#2dba8c", "#f0a030", "#9d7aff", "#e06090"]
    fig, ax = plt.subplots(figsize=(10, 8))
    for i, (name, mask) in enumerate(labels.items()):
        ax.scatter(Z2d[mask, 0], Z2d[mask, 1], s=4, alpha=0.4,
                   c=palette[i % len(palette)], label=name, rasterized=True)
    ax.legend(markerscale=3, fontsize=9)
    ax.set_title(title)
    ax.set_xlabel("UMAP-1")
    ax.set_ylabel("UMAP-2")
    plt.tight_layout()
    plt.savefig(save_path, dpi=150)
    plt.close()
