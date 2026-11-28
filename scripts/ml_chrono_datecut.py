"""DATE-BASED chronological split (2026-11-27 audit): all participants sampled on the cutoff date go to the test set,
so the split no longer depends on row order. Missing values are imputed with training-set (pre-cutoff) medians only.
Also quantifies median-imputation leakage of the full-data imputation used elsewhere.

Original docstring: Rerun of the incident-only (notebook 20) and chronological-split (notebook 21) ML models with
sex-specific controls for prostate (men), breast and endometrial cancer (women).

Notebooks 20 and 21 selected controls as everyone free of all six cancers, without the sex filter that
the base model (src/qc.py build_case_control) applies. This script copies their model logic exactly
(Rajeev's src functions: elastic net, LightGBM, forward selection, SHAP, metrics) and changes only the
control definition to match build_case_control. Lung cancer is rerun unchanged as a reproduction check.

Usage: python -I ml_sexspecific_rerun.py <rajeev_src_parent_dir> <olink_qc2909_csv> <clinical_csv> <out_dir> [cancer ...]
"""
import os
import sys
import time

src_parent, olink_csv, clin_csv, out_dir = sys.argv[1:5]
only = sys.argv[5:]
sys.path.insert(0, src_parent)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.model_selection import train_test_split  # noqa: E402
from src.config import CANCER_LABELS, RANDOM_STATE  # noqa: E402
from src.aim1_classify import train_elastic_net, train_lightgbm, forward_selection, compute_shap  # noqa: E402
from src.metrics import auroc_with_ci, pr_auc, brier_score, f1_at_best_threshold, \
    classification_metrics_at_threshold  # noqa: E402

SEX_FILTER = {"Prostate_Cancer": "Male", "Breast_Cancer": "Female", "Endometrial_Cancer": "Female"}
PREV = "Prevalent / Baseline (<0 yrs)"
LONG = ">3 Years (Long Horizon)"
os.makedirs(out_dir, exist_ok=True)

t0 = time.time()
prot = pd.read_csv(olink_csv, engine="c")
protein_cols = [c for c in prot.columns if c != "eid"]
prot[protein_cols] = prot[protein_cols].astype(np.float32)
_full_med = prot[protein_cols].median()
_sd = prot[protein_cols].std()
_miss = prot[protein_cols].isna().mean()
_clin_d = pd.read_csv(clin_csv, usecols=["eid", "Blood_Draw_Date"])
_clin_d["Blood_Draw_Date"] = pd.to_datetime(_clin_d["Blood_Draw_Date"])
_cd = _clin_d.sort_values("Blood_Draw_Date", kind="mergesort").iloc[int(len(_clin_d) * 0.8)]["Blood_Draw_Date"]
_tr = prot["eid"].isin(_clin_d.loc[_clin_d["Blood_Draw_Date"] < _cd, "eid"])
_rnd = prot.sample(frac=0.8, random_state=42).index
for _nm, _m in [("chronological-train", prot.loc[_tr, protein_cols].median()), ("random-80pct", prot.loc[_rnd, protein_cols].median())]:
    _d = ((_m - _full_med).abs() / _sd)
    print(f"imputation leakage check ({_nm}): max |median diff| = {_d.max():.4f} SD; 99th pct = {_d.quantile(0.99):.4f} SD; "
          f"proteins with any missing = {(_miss > 0).sum()}, max missing = {_miss.max():.3f}", flush=True)
prot[protein_cols] = prot[protein_cols].fillna(prot.loc[_tr, protein_cols].median())  # training-set (pre-cutoff) medians only: no test-set information
keep = ["eid", "Sex_for_stratification", "Blood_Draw_Date"] + CANCER_LABELS + [f"{c}_Temporal_Horizon" for c in CANCER_LABELS]
clin = pd.read_csv(clin_csv, usecols=keep)
for c in CANCER_LABELS:
    clin[c] = clin[c].fillna(0).astype("int8")  # as src/data_loader.py
clin["Blood_Draw_Date"] = pd.to_datetime(clin["Blood_Draw_Date"])
df = clin.merge(prot, on="eid", how="inner")
del prot
print(f"loaded {df.shape} in {time.time()-t0:.0f}s", flush=True)

cut_date = df.sort_values("Blood_Draw_Date", kind="mergesort").iloc[int(len(df) * 0.80)]["Blood_Draw_Date"]
train_eids = set(df.loc[df["Blood_Draw_Date"] < cut_date, "eid"])
test_eids = set(df.loc[df["Blood_Draw_Date"] >= cut_date, "eid"])
print("date-based cutoff", cut_date.date(), "train", len(train_eids), "test", len(test_eids),
      "on cutoff date", int((df["Blood_Draw_Date"] == cut_date).sum()), flush=True)


def controls_for(cancer):
    ctrl = df[df[CANCER_LABELS].sum(axis=1) == 0]
    if cancer in SEX_FILTER:
        ctrl = ctrl[ctrl["Sex_for_stratification"] == SEX_FILTER[cancer]]
    return ctrl


def fit_eval(cancer, model_name, X_train, y_train, X_test, y_test, n_controls):
    enet_df = train_elastic_net(X_train, y_train, protein_cols)
    model_full = train_lightgbm(X_train, y_train, protein_cols)
    rank = [protein_cols[i] for i in np.argsort(model_full.feature_importances_)[::-1]]
    selected = forward_selection(X_train, y_train, protein_cols, rank)
    if selected:
        idx = [protein_cols.index(p) for p in selected]
        model_final = train_lightgbm(X_train[:, idx], y_train, selected)
        shap_df, _ = compute_shap(model_final, X_train[:, idx], selected)
        Xtr, Xte = X_train[:, idx], X_test[:, idx]
    else:
        selected, model_final = protein_cols, model_full
        shap_df, _ = compute_shap(model_full, X_train, protein_cols)
        Xtr, Xte = X_train, X_test
    _, thr = f1_at_best_threshold(y_train, model_final.predict_proba(Xtr)[:, 1])
    y_prob = model_final.predict_proba(Xte)[:, 1]
    auc, lo, hi = auroc_with_ci(y_test, y_prob)
    cm = classification_metrics_at_threshold(y_test, y_prob, thr)
    shap_df.merge(enet_df[["protein", "coef"]], on="protein", how="left").to_csv(
        os.path.join(out_dir, f"{cancer}_{model_name}_proteins.csv"), index=False)
    r = dict(cancer=cancer, model=model_name, n_cases_train=int(y_train.sum()), n_cases_test=int(y_test.sum()),
             n_controls=n_controls, auroc=auc, ci_lo=lo, ci_hi=hi, pr_auc=pr_auc(y_test, y_prob),
             brier=brier_score(y_test, y_prob), f1=cm["f1"], f1_threshold=cm["threshold"],
             sensitivity=cm["sensitivity"], specificity=cm["specificity"], ppv=cm["ppv"], npv=cm["npv"],
             tp=cm["tp"], fp=cm["fp"], tn=cm["tn"], fn=cm["fn"], n_proteins=len(selected),
             proteins=",".join(shap_df["protein"].tolist()))
    print(f"  {cancer} {model_name}: AUROC {auc:.3f} ({lo:.3f}-{hi:.3f}) proteins={len(selected)} "
          f"[{time.time()-t0:.0f}s]", flush=True)
    return r


def horizon(cancer, model_name, only_long=False):
    controls = controls_for(cancer)
    cases = df[df[cancer] == 1]
    col = f"{cancer}_Temporal_Horizon"
    cases = cases[cases[col] != PREV]
    if only_long:
        cases = cases[cases[col] == LONG]
    comb = pd.concat([cases, controls], ignore_index=True)
    X, y = comb[protein_cols].values, comb[cancer].values
    Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.20, stratify=y, random_state=RANDOM_STATE)
    return fit_eval(cancer, model_name, Xtr, ytr, Xte, yte, len(controls))


def chrono(cancer, model_name, exclude_prevalent):
    controls = controls_for(cancer)
    cases = df[df[cancer] == 1]
    if exclude_prevalent:
        cases = cases[cases[f"{cancer}_Temporal_Horizon"] != PREV]
    comb = pd.concat([cases, controls], ignore_index=True)
    tr, te = comb["eid"].isin(train_eids).values, comb["eid"].isin(test_eids).values
    X, y = comb[protein_cols].values, comb[cancer].values
    return fit_eval(cancer, model_name, X[tr], y[tr], X[te], y[te], len(controls))


cancers = only or ["Lung_Cancer", "Prostate_Cancer", "Breast_Cancer", "Endometrial_Cancer", "Colorectal_Cancer", "Melanoma"]
rows = []
for c in cancers:
    for fn, args in [(chrono, ("chrono_all", False)), (chrono, ("chrono_incident", True))]:
        rows.append(fn(c, *args))
        pd.DataFrame(rows).to_csv(os.path.join(out_dir, "ml_sexspecific_summary.csv"), index=False)
print("done", flush=True)
