import numpy as np
import pandas as pd
import lightgbm as lgb
import shap
from sklearn.linear_model import SGDClassifier
from sklearn.model_selection import StratifiedKFold, train_test_split
from sklearn.metrics import roc_auc_score, f1_score
from sklearn.preprocessing import StandardScaler
from src.config import CV_FOLDS, RANDOM_STATE, TOP_N_PROTEINS, RESULTS_DIR, FIGURES_DIR, ENDOMETRIAL_SENSITIVITY_RATIO
from src.qc import build_case_control
from src.metrics import auroc_with_ci, pr_auc, brier_score, f1_at_best_threshold, classification_metrics_at_threshold
from src.plots import roc_curve_plot, calibration_plot


def stratified_split(
    X: np.ndarray, y: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Stratified random 80/20 train-test split, preserving class proportions.

    Used because no date/recruitment column is available in the current CSV extract
    for a true chronological split. Limitation: temporal leakage cannot be ruled out.
    If a date column becomes available from UKBB linkage, switch to chronological_split().

    Args:
        X: Feature matrix.
        y: Label array.

    Returns:
        X_train, X_test, y_train, y_test
    """
    return train_test_split(X, y, test_size=0.20, stratify=y, random_state=RANDOM_STATE)


# ---------------------------------------------------------------------------
# Chronological split — kept as a fallback for when a date column is available
# ---------------------------------------------------------------------------
# def chronological_split(combined_df, X, y):
#     """Split by enrollment/sampling date (sort df by date column first).
#     Requires a date column not present in the current dataset extract.
#     """
#     n = len(combined_df)
#     split_idx = int(n * 0.80)
#     return X[:split_idx], X[split_idx:], y[:split_idx], y[split_idx:]


def matched_undersample(
    X_train: np.ndarray, y_train: np.ndarray, ratio: int = ENDOMETRIAL_SENSITIVITY_RATIO
) -> tuple[np.ndarray, np.ndarray]:
    """Randomly undersample controls to achieve case:control = 1:ratio.

    Used only as a sensitivity analysis for severely imbalanced cancers (Endometrial).
    The primary model always uses the full control pool with scale_pos_weight.

    Args:
        X_train: Training feature matrix.
        y_train: Training labels.
        ratio: Number of controls per case (default: ENDOMETRIAL_SENSITIVITY_RATIO = 10).

    Returns:
        X_under, y_under: Undersampled feature matrix and labels.
    """
    rng = np.random.default_rng(RANDOM_STATE)
    case_idx    = np.where(y_train == 1)[0]
    control_idx = np.where(y_train == 0)[0]
    n_keep = min(len(case_idx) * ratio, len(control_idx))
    chosen_controls = rng.choice(control_idx, size=n_keep, replace=False)
    keep = np.concatenate([case_idx, chosen_controls])
    rng.shuffle(keep)
    print(f"Matched undersample: {len(case_idx)} cases, {n_keep} controls (1:{ratio})")
    return X_train[keep], y_train[keep]


def train_elastic_net(X_train: np.ndarray, y_train: np.ndarray, protein_cols: list[str]) -> pd.DataFrame:
    """Fit elastic net (LogisticRegressionCV) on training data.

    Args:
        X_train: Training feature matrix.
        y_train: Training labels.
        protein_cols: Feature names.

    Returns:
        DataFrame with columns [protein, coef] for non-zero coefficient proteins.
    """
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X_train)

    # SGDClassifier with elasticnet is designed for large datasets (stochastic updates).
    # LogisticRegressionCV+saga was too slow (2h+ on 50k×2900). This runs in ~1 min.
    # It is a baseline screen only — LightGBM + SHAP are the primary model.
    n_pos = int(y_train.sum())
    n_neg = len(y_train) - n_pos
    clf = SGDClassifier(
        loss="log_loss",
        penalty="elasticnet",
        l1_ratio=0.5,
        class_weight={0: 1.0, 1: n_neg / n_pos},
        max_iter=200,
        tol=1e-3,
        random_state=RANDOM_STATE,
        n_jobs=-1,
    )
    clf.fit(X_scaled, y_train)

    coefs = clf.coef_[0]
    enet_df = pd.DataFrame({"protein": protein_cols, "coef": coefs})
    enet_df = enet_df[enet_df["coef"].abs() > 0].sort_values("coef", key=abs, ascending=False)
    print(f"Elastic net: {len(enet_df)} non-zero proteins")
    return enet_df


def train_lightgbm(X_train: np.ndarray, y_train: np.ndarray, protein_cols: list[str]) -> lgb.LGBMClassifier:
    """Train LightGBM with class weighting on full feature set.

    Args:
        X_train: Training feature matrix.
        y_train: Training labels.
        protein_cols: Feature names.

    Returns:
        Fitted LGBMClassifier.
    """
    n_pos = int(y_train.sum())
    n_neg = len(y_train) - n_pos
    spw = n_neg / n_pos

    params = {
        "objective":        "binary",
        "metric":           "auc",
        "scale_pos_weight": spw,
        "learning_rate":    0.05,
        "num_leaves":       31,
        "n_estimators":     200,
        "subsample":        0.8,
        "colsample_bytree": 0.8,
        "random_state":     RANDOM_STATE,
        "verbose":          -1,
        "n_jobs":           -1,
    }
    model = lgb.LGBMClassifier(**params)
    model.fit(X_train, y_train, feature_name=protein_cols)
    return model


def forward_selection(
    X_train: np.ndarray, y_train: np.ndarray, protein_cols: list[str],
    initial_ranking: list[str], patience: int = 3
) -> list[str]:
    """Forward feature selection: add proteins one by one until AUC plateaus.

    Runs entirely within cross-validation on the training set — the held-out test
    set is never touched here. Stopping criterion: <0.002 AUROC gain over
    `patience` consecutive additions.

    Args:
        X_train: Training feature matrix.
        y_train: Training labels.
        protein_cols: All protein column names.
        initial_ranking: Proteins sorted by initial importance (descending).
        patience: Consecutive non-improving steps before stopping.

    Returns:
        List of selected protein names in selection order.
    """
    skf = StratifiedKFold(n_splits=CV_FOLDS, shuffle=True, random_state=RANDOM_STATE)
    col_to_idx = {p: i for i, p in enumerate(protein_cols)}
    selected: list[str] = []
    best_auc = 0.0
    no_improve = 0

    for protein in initial_ranking:
        candidate = selected + [protein]
        idx = [col_to_idx[p] for p in candidate]
        X_sub = X_train[:, idx]

        aucs = []
        for tr_idx, val_idx in skf.split(X_sub, y_train):
            m = lgb.LGBMClassifier(n_estimators=100, verbose=-1, random_state=RANDOM_STATE, n_jobs=-1)
            m.fit(X_sub[tr_idx], y_train[tr_idx])
            prob = m.predict_proba(X_sub[val_idx])[:, 1]
            aucs.append(roc_auc_score(y_train[val_idx], prob))

        mean_auc = float(np.mean(aucs))
        if mean_auc - best_auc > 0.002:
            best_auc = mean_auc
            selected = candidate
            no_improve = 0
        else:
            no_improve += 1
            if no_improve >= patience:
                break

    print(f"Forward selection: {len(selected)} proteins, CV AUC={best_auc:.4f}")
    return selected


def compute_shap(
    model: lgb.LGBMClassifier, X: np.ndarray, protein_cols: list[str]
) -> tuple[pd.DataFrame, np.ndarray]:
    """Compute SHAP values using TreeExplainer.

    Args:
        model: Fitted LGBMClassifier.
        X: Feature matrix to explain (typically training set).
        protein_cols: Feature names aligned with X columns.

    Returns:
        shap_df: DataFrame with [protein, mean_abs_shap] sorted descending.
        sv: Raw SHAP values array (n_samples x n_proteins).
    """
    explainer = shap.TreeExplainer(model)
    shap_values = explainer.shap_values(X)
    sv = shap_values[1] if isinstance(shap_values, list) else shap_values
    mean_abs = np.abs(sv).mean(axis=0)
    shap_df = pd.DataFrame({
        "protein":      protein_cols,
        "mean_abs_shap": mean_abs,
    }).sort_values("mean_abs_shap", ascending=False).reset_index(drop=True)
    return shap_df, sv


def fold_stability(
    X_train: np.ndarray, y_train: np.ndarray, protein_cols: list[str],
    top_n: int = TOP_N_PROTEINS
) -> pd.DataFrame:
    """Run 5-fold CV and track which proteins appear in top_n by SHAP per fold.

    Args:
        X_train: Training feature matrix.
        y_train: Training labels.
        protein_cols: Feature names.
        top_n: How many top proteins to track per fold.

    Returns:
        DataFrame with [protein, stability] where stability = fraction of folds in top_n.
    """
    skf = StratifiedKFold(n_splits=CV_FOLDS, shuffle=True, random_state=RANDOM_STATE)
    appearances = {p: 0 for p in protein_cols}

    for tr_idx, _ in skf.split(X_train, y_train):
        m = lgb.LGBMClassifier(n_estimators=150, verbose=-1, random_state=RANDOM_STATE, n_jobs=-1)
        m.fit(X_train[tr_idx], y_train[tr_idx])
        exp = shap.TreeExplainer(m)
        sv  = exp.shap_values(X_train[tr_idx])
        sv  = sv[1] if isinstance(sv, list) else sv
        top = np.argsort(np.abs(sv).mean(axis=0))[-top_n:]
        for i in top:
            appearances[protein_cols[i]] += 1

    stability_df = pd.DataFrame([
        {"protein": p, "stability": appearances[p] / CV_FOLDS}
        for p in protein_cols
    ]).sort_values("stability", ascending=False).reset_index(drop=True)

    return stability_df


def run_aim1_for_cancer(
    df: pd.DataFrame, protein_cols: list[str], cancer: str,
    use_matched_undersample: bool = False
) -> dict:
    """Run the full Aim 1 pipeline for one cancer type.

    Steps: case-control build -> stratified 80/20 split -> (optional undersample) ->
    elastic net baseline -> LightGBM full-feature ranking -> forward selection ->
    SHAP (training set) -> fold stability -> test set evaluation (touched once).

    F1 threshold is found on training set predictions and applied to test set.
    The test set is never used for any tuning or selection decision.

    Args:
        df: QC-passed DataFrame.
        protein_cols: Protein column names.
        cancer: One of CANCER_LABELS.
        use_matched_undersample: If True, undersample controls to 1:ENDOMETRIAL_SENSITIVITY_RATIO
            before training. Use only for Endometrial sensitivity analysis.

    Returns:
        Dict with keys: cancer, auroc, ci_lo, ci_hi, pr_auc, f1, f1_threshold,
        brier, n_cases, n_controls, top_proteins.
    """
    label = f"{cancer}{'_sensitivity' if use_matched_undersample else ''}"
    print(f"\n{'='*60}\nAim 1: {label}\n{'='*60}")

    combined, X, y = build_case_control(df, protein_cols, cancer)
    X_train, X_test, y_train, y_test = stratified_split(X, y)

    if use_matched_undersample:
        X_train, y_train = matched_undersample(X_train, y_train)

    enet_df = train_elastic_net(X_train, y_train, protein_cols)

    model_full = train_lightgbm(X_train, y_train, protein_cols)
    importance = model_full.feature_importances_
    initial_ranking = [protein_cols[i] for i in np.argsort(importance)[::-1]]

    selected_proteins = forward_selection(X_train, y_train, protein_cols, initial_ranking)

    if selected_proteins:
        sel_idx = [protein_cols.index(p) for p in selected_proteins]
        sel_cols = selected_proteins
        model_final = train_lightgbm(X_train[:, sel_idx], y_train, sel_cols)
        shap_df, sv = compute_shap(model_final, X_train[:, sel_idx], sel_cols)
        stability_df = fold_stability(X_train[:, sel_idx], y_train, sel_cols)
        X_train_sel, X_test_sel = X_train[:, sel_idx], X_test[:, sel_idx]
    else:
        sel_idx = list(range(len(protein_cols)))
        sel_cols = protein_cols
        model_final = model_full
        shap_df, sv = compute_shap(model_full, X_train, sel_cols)
        stability_df = fold_stability(X_train, y_train, sel_cols)
        X_train_sel, X_test_sel = X_train, X_test

    merged = shap_df.merge(stability_df, on="protein", how="left")
    merged = merged.merge(enet_df[["protein", "coef"]], on="protein", how="left")
    # Direction from elastic net coefficient sign: positive coef = higher protein → higher cancer risk.
    # Mean SHAP is unreliable for direction in imbalanced datasets (dominated by controls).
    merged["direction"] = merged["coef"].apply(lambda c: "up" if c > 0 else "down")
    merged.to_csv(RESULTS_DIR / f"aim1_{label}_proteins.csv", index=False)

    # F1 threshold found on training predictions — never on test set
    y_prob_train = model_final.predict_proba(X_train_sel)[:, 1]
    _, f1_thresh = f1_at_best_threshold(y_train, y_prob_train)

    # Test set evaluation — touched exactly once
    y_prob = model_final.predict_proba(X_test_sel)[:, 1]
    auc, ci_lo, ci_hi = auroc_with_ci(y_test, y_prob)
    pr  = pr_auc(y_test, y_prob)
    bs  = brier_score(y_test, y_prob)
    cm  = classification_metrics_at_threshold(y_test, y_prob, f1_thresh)

    print(f"Test AUROC={auc:.4f} ({ci_lo:.4f}-{ci_hi:.4f}), PR-AUC={pr:.4f}, "
          f"F1={cm['f1']:.4f}, F2={cm['f2']:.4f}, "
          f"Sens={cm['sensitivity']:.4f}, Spec={cm['specificity']:.4f}, "
          f"PPV={cm['ppv']:.4f}, NPV={cm['npv']:.4f}, Brier={bs:.4f}")

    roc_curve_plot(y_test, y_prob, auc, (ci_lo, ci_hi), cancer,
                   FIGURES_DIR / f"aim1_{label}_roc.png")
    calibration_plot(y_test, y_prob, cancer,
                     FIGURES_DIR / f"aim1_{label}_calibration.png")

    try:
        from src.plots import shap_beeswarm
        shap_beeswarm(sv, X_train_sel, sel_cols, cancer,
                      FIGURES_DIR / f"aim1_{label}_shap_beeswarm.png")
    except Exception as e:
        print(f"SHAP beeswarm skipped: {e}")

    return {
        "cancer":        label,
        "n_cases":       int(y.sum()),
        "n_controls":    int((y == 0).sum()),
        "auroc":         auc,
        "ci_lo":         ci_lo,
        "ci_hi":         ci_hi,
        "pr_auc":        pr,
        "f1":            cm["f1"],
        "f2":            cm["f2"],
        "f1_threshold":  f1_thresh,
        "sensitivity":   cm["sensitivity"],
        "specificity":   cm["specificity"],
        "ppv":           cm["ppv"],
        "npv":           cm["npv"],
        "tp":            cm["tp"],
        "fp":            cm["fp"],
        "tn":            cm["tn"],
        "fn":            cm["fn"],
        "brier":         bs,
        "n_proteins":    len(sel_cols),
        "top_proteins":  ",".join(shap_df["protein"].head(10).tolist()),
    }
