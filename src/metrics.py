import numpy as np
from sklearn.metrics import (
    roc_auc_score, average_precision_score, brier_score_loss,
    f1_score, fbeta_score, confusion_matrix,
)
from sklearn.utils import resample


def auroc_with_ci(y_true: np.ndarray, y_prob: np.ndarray, n_boot: int = 1000, seed: int = 42) -> tuple[float, float, float]:
    """Compute AUROC with 95% bootstrap confidence interval.

    Args:
        y_true: True binary labels.
        y_prob: Predicted probabilities for the positive class.
        n_boot: Number of bootstrap samples.
        seed: Random seed.

    Returns:
        (auroc, ci_lower, ci_upper)
    """
    rng = np.random.default_rng(seed)
    base = roc_auc_score(y_true, y_prob)
    boot_scores = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(y_true), size=len(y_true))
        if len(np.unique(y_true[idx])) < 2:
            continue
        boot_scores.append(roc_auc_score(y_true[idx], y_prob[idx]))
    ci_lo = float(np.percentile(boot_scores, 2.5))
    ci_hi = float(np.percentile(boot_scores, 97.5))
    return float(base), ci_lo, ci_hi


def pr_auc(y_true: np.ndarray, y_prob: np.ndarray) -> float:
    """Compute Precision-Recall AUC (average precision).

    Args:
        y_true: True binary labels.
        y_prob: Predicted probabilities for the positive class.

    Returns:
        PR-AUC score.
    """
    return float(average_precision_score(y_true, y_prob))


def brier_score(y_true: np.ndarray, y_prob: np.ndarray) -> float:
    """Compute Brier score (lower is better, 0 = perfect).

    Args:
        y_true: True binary labels.
        y_prob: Predicted probabilities for the positive class.

    Returns:
        Brier score.
    """
    return float(brier_score_loss(y_true, y_prob))


def classification_metrics_at_threshold(
    y_true: np.ndarray, y_prob: np.ndarray, threshold: float
) -> dict:
    """Compute full classification metrics at a given probability threshold.

    Args:
        y_true: True binary labels.
        y_prob: Predicted probabilities for the positive class.
        threshold: Decision threshold.

    Returns:
        Dict with sensitivity, specificity, ppv, npv, f1, f2, confusion matrix components.
    """
    preds = (y_prob >= threshold).astype(int)
    tn, fp, fn, tp = confusion_matrix(y_true, preds, labels=[0, 1]).ravel()
    sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    specificity = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    ppv = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    npv = tn / (tn + fn) if (tn + fn) > 0 else 0.0
    f1 = f1_score(y_true, preds, zero_division=0)
    f2 = fbeta_score(y_true, preds, beta=2, zero_division=0)
    return {
        "threshold": float(threshold),
        "sensitivity": float(sensitivity),
        "specificity": float(specificity),
        "ppv": float(ppv),
        "npv": float(npv),
        "f1": float(f1),
        "f2": float(f2),
        "tp": int(tp), "fp": int(fp), "tn": int(tn), "fn": int(fn),
    }


def f1_at_best_threshold(y_true: np.ndarray, y_prob: np.ndarray) -> tuple[float, float]:
    """Find the probability threshold that maximises F1, then return F1 and that threshold.

    Sweeps thresholds 0.05–0.95 in steps of 0.01. Threshold is determined on the
    provided set (call with training predictions, not test predictions, to avoid
    tuning on the test set).

    Args:
        y_true: True binary labels.
        y_prob: Predicted probabilities for the positive class.

    Returns:
        (best_f1, best_threshold)
    """
    thresholds = np.arange(0.05, 0.96, 0.01)
    best_f1, best_thresh = 0.0, 0.5
    for t in thresholds:
        preds = (y_prob >= t).astype(int)
        score = f1_score(y_true, preds, zero_division=0)
        if score > best_f1:
            best_f1, best_thresh = score, float(t)
    return float(best_f1), best_thresh
