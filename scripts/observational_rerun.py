"""Observational evidence layers, rerun with recorded sex (UKB field 31) for sex-specific cancers.
# NOTE: Run scripts/make_trueage_clinical.py first to generate a clinical file with true age (UKB field 21022).

Replaces the observational layers (differential abundance, adjusted OR, lead-time >3 yr, Cox HR)
used for tier assignment in the CIBM UKB Olink manuscript . ML/SHAP, MR and colocalisation
results are unchanged and come from the original analysis pipeline.

Design (described in Methods 2.3 of):
- Cases: incident (diagnosed >= 30 days after blood draw). Controls: free of all six cancers.
- Prostate: men only; breast and endometrial: women only (field 31). Other cancers: both sexes,
  sex as a covariate.
- Complete cases per protein (no imputation).
- DE and lead-time: linear regression of NPX (log2) on case status + age + BMI (+ sex).
  DE = all incident cases; lead-time strata = cases diagnosed <1, 1-3 and >3 years after blood draw.
  FDR (Benjamini-Hochberg) across all proteins within each cancer.
- Adjusted OR: logistic regression of case status on protein (per SD) + age + BMI + alcohol (+ sex).
- Cox: time from blood draw to diagnosis; controls censored at death or end of follow-up
  (2022-10-31); per SD protein, adjusted for age + BMI (+ sex).
  Adjusted OR and Cox FDR across the 54 pre-specified protein-cancer pairs (9 proteins x 6 cancers,
  as in the original Cox analysis).

Usage: python3 -I observational_rerun.py <olink_csv> <clinical_csv> <out_dir>
"""
import os
import sys
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests

CANCERS = ["Prostate_Cancer", "Breast_Cancer", "Lung_Cancer", "Colorectal_Cancer",
           "Endometrial_Cancer", "Melanoma"]
SEX_RESTRICT = {"Prostate_Cancer": "Male", "Breast_Cancer": "Female", "Endometrial_Cancer": "Female"}
COX_PROTEINS = ["gh1", "lep", "fabp4", "wfdc2", "cga", "klk3", "ceacam5", "ager", "msmb"]
STRATA = {"lt1": (30 / 365.25, 1), "lt1_3": (1, 3), "lt3": (3, np.inf)}
ALC = {"Never": 0, "Special occasions only": 1, "One to three times a month": 2,
       "Once or twice a week": 3, "Three or four times a week": 4, "Daily or almost daily": 5}
MIN_LEAD = 30 / 365.25


def load(olink_csv, clin_csv):
    clin = pd.read_csv(clin_csv)
    prot = pd.read_csv(olink_csv, dtype={"eid": np.int64}, engine="c")
    prot = prot.set_index("eid").astype(np.float32)
    clin = clin.set_index("eid").loc[prot.index.intersection(clin["eid"])]
    clin["male"] = (clin["Sex_for_stratification"] == "Male").astype(float)
    clin["alcohol"] = clin["Alcohol_Intake_Frequency"].map(ALC)
    clin["cancer_free"] = (clin[CANCERS].fillna(0).sum(axis=1) == 0)
    return clin, prot.loc[clin.index]


def sample(clin, cancer):
    sex = SEX_RESTRICT.get(cancer)
    c = clin if sex is None else clin[clin["Sex_for_stratification"] == sex]
    lead = c[cancer + "_Lead_Time_Years"]
    incident = (c[cancer] == 1) & (lead >= MIN_LEAD)
    keep = (incident | c["cancer_free"]) & c["Age_at_Recruitment"].notna() & c["Clinical_BMI"].notna()
    covs = ["Age_at_Recruitment", "Clinical_BMI"] + ([] if sex else ["male"])
    return c[keep], incident[keep], lead[keep], covs


def ols_all_proteins(y_mat, case, X_cov):
    """Per-protein complete-case OLS of NPX on case + covariates. Returns beta, se, p, n_case."""
    X = np.column_stack([np.ones(len(case)), case.astype(float), X_cov])
    out = np.full((y_mat.shape[1], 4), np.nan)
    for j in range(y_mat.shape[1]):
        y = y_mat[:, j]
        m = ~np.isnan(y)
        if m.sum() < 100 or case[m].sum() < 5:
            continue
        Xm, ym = X[m], y[m].astype(float)
        xtx_inv = np.linalg.inv(Xm.T @ Xm)
        b = xtx_inv @ (Xm.T @ ym)
        resid = ym - Xm @ b
        dof = m.sum() - Xm.shape[1]
        se = np.sqrt((resid @ resid) / dof * xtx_inv[1, 1])
        out[j] = (b[1], se, 2 * stats.t.sf(abs(b[1] / se), dof), case[m].sum())
    return out


def de_and_leadtime(clin, prot):
    rows = []
    for cancer in CANCERS:
        s, incident, lead, covs = sample(clin, cancer)
        y = prot.loc[s.index].to_numpy(dtype=np.float64)
        Xc = s[covs].to_numpy(dtype=float)
        res = {"de": ols_all_proteins(y, incident.to_numpy(), Xc)}
        for key, (lo, hi) in STRATA.items():
            case_k = (incident & (lead >= lo) & (lead < hi)).to_numpy()
            keep = case_k | ~incident.to_numpy()
            res[key] = ols_all_proteins(y[keep], case_k[keep], Xc[keep])
        df = pd.DataFrame({"cancer": cancer, "protein": prot.columns})
        for key, arr in res.items():
            df[f"{key}_log2fc"], df[f"{key}_se"], df[f"{key}_p"], df[f"{key}_ncase"] = arr.T
            ok = df[f"{key}_p"].notna()
            df.loc[ok, f"{key}_fdr"] = multipletests(df.loc[ok, f"{key}_p"], method="fdr_bh")[1]
        df["n_controls"] = int((~incident).sum())
        rows.append(df)
    return pd.concat(rows, ignore_index=True)


def or_and_cox(clin, prot):
    rows = []
    for cancer in CANCERS:
        s, incident, lead, covs = sample(clin, cancer)
        for p in COX_PROTEINS:
            d = s.assign(prot=prot.loc[s.index, p].astype(float), case=incident.astype(float),
                         lead=lead)
            d = d.dropna(subset=["prot"])
            d["z"] = (d["prot"] - d["prot"].mean()) / d["prot"].std()
            r = dict(cancer=cancer, protein=p, sex_restriction=SEX_RESTRICT.get(cancer, "both"))
            a = d.dropna(subset=["alcohol"])
            Xa = sm.add_constant(a[["z"] + covs + ["alcohol"]])
            m = sm.Logit(a["case"], Xa).fit(disp=0)
            b, se = m.params["z"], m.bse["z"]
            r.update(adj_OR=np.exp(b), adj_OR_lo=np.exp(b - 1.96 * se), adj_OR_hi=np.exp(b + 1.96 * se),
                     adj_p=m.pvalues["z"], adj_n=len(a), adj_ncase=int(a["case"].sum()))
            t = np.where(d["case"] == 1, d["lead"], d["Overall_Followup_Years"])
            c = PHReg(t, d[["z"] + covs].to_numpy(dtype=float), status=d["case"].to_numpy(int),
                      ties="breslow").fit()
            b, se = c.params[0], c.bse[0]
            r.update(cox_HR=np.exp(b), cox_HR_lo=np.exp(b - 1.96 * se), cox_HR_hi=np.exp(b + 1.96 * se),
                     cox_p=c.pvalues[0], cox_events=int(d["case"].sum()), cox_n=len(d))
            rows.append(r)
    df = pd.DataFrame(rows)
    for k in ("adj", "cox"):
        df[f"{k}_fdr"] = multipletests(df[f"{k}_p"], method="fdr_bh")[1]
    return df


def main(olink_csv, clin_csv, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    clin, prot = load(olink_csv, clin_csv)
    print("participants:", len(clin), "proteins:", prot.shape[1])
    de = de_and_leadtime(clin, prot)
    de.to_csv(os.path.join(out_dir, "de_leadtime_all_proteins.csv"), index=False)
    oc = or_and_cox(clin, prot)
    oc.to_csv(os.path.join(out_dir, "adjOR_cox_54pairs.csv"), index=False)
    print("done")


if __name__ == "__main__":
    main(*sys.argv[1:4])
