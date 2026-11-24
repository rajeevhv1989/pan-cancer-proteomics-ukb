"""Sex-restriction check for the observational evidence layers (CIBM UKB Olink paper).
# NOTE: Run scripts/make_trueage_clinical.py first to generate a clinical file with true age (UKB field 21022).

Reproduces the four observational layers (DE, adjusted OR, lead-time >3 yr, Cox HR) for the
sex-specific cancers, (a) in both sexes, as in the original analysis, and
(b) restricted to the relevant sex (prostate: men; breast/endometrial: women).
Lung is included as a pipeline check (not sex-specific).

Inputs (UK Biobank):
  olink_csv     UKB-PPP Olink NPX (eid + proteins)
  clinical_csv  clinical/temporal file with p31 sex, covariates and diagnosis dates
Usage: python3 -I sex_restricted_check.py <olink_csv> <clinical_csv> <out_dir>
"""
import sys
import os
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.duration.hazard_regression import PHReg

PROTEINS = ["klk3", "cga", "msmb", "ager", "wfdc2", "ceacam5"]
PAIRS = [  # cancer, protein, sex restriction
    ("Prostate_Cancer", "klk3", "Male"), ("Prostate_Cancer", "cga", "Male"),
    ("Prostate_Cancer", "msmb", "Male"),
    ("Breast_Cancer", "cga", "Female"), ("Breast_Cancer", "klk3", "Female"),
    ("Breast_Cancer", "msmb", "Female"),
    ("Endometrial_Cancer", "msmb", "Female"), ("Endometrial_Cancer", "cga", "Female"),
    ("Endometrial_Cancer", "klk3", "Female"),
    ("Lung_Cancer", "wfdc2", None), ("Lung_Cancer", "ceacam5", None), ("Lung_Cancer", "ager", None),
]
ALC = {"Never": 0, "Special occasions only": 1, "One to three times a month": 2,
       "Once or twice a week": 3, "Three or four times a week": 4, "Daily or almost daily": 5}
MIN_LEAD = 30 / 365.25  # incident = diagnosed >= 30 days after blood draw


def load(olink_csv, clin_csv):
    clin = pd.read_csv(clin_csv)
    prot = pd.read_csv(olink_csv, usecols=["eid"] + PROTEINS)
    d = clin.merge(prot, on="eid", how="inner")
    d["male"] = (d["Sex_for_stratification"] == "Male").astype(float)
    d["alcohol"] = d["Alcohol_Intake_Frequency"].map(ALC)
    d["age"] = d["Age_at_Recruitment"]
    d["bmi"] = d["Clinical_BMI"]
    return d


def cohort(d, cancer, sex):
    x = d if sex is None else d[d["Sex_for_stratification"] == sex]
    status = x[cancer] == 1
    lead = x[cancer + "_Lead_Time_Years"]
    incident = status & (lead >= MIN_LEAD)
    control = ~status
    return x, incident, control, lead


def fit_layers(d, cancer, prot, sex, sex_cov):
    x, incident, control, lead = cohort(d, cancer, sex)
    covs = ["age", "bmi"] + (["male"] if sex_cov else [])
    out = dict(cancer=cancer, protein=prot, restriction=sex or "both sexes",
               sex_covariate=sex_cov)

    # DE and lead-time: OLS of NPX (log2) on case indicator, incident cases + controls
    for label, case_mask in (("de", incident), ("lt3", incident & (lead > 3))):
        s = x[case_mask | control].dropna(subset=[prot] + covs)
        y = s[prot]
        X = sm.add_constant(pd.concat([(s[cancer] == 1).astype(float).rename("case"), s[covs]], axis=1))
        m = sm.OLS(y, X).fit()
        out[f"{label}_log2fc"] = m.params["case"]
        out[f"{label}_p"] = m.pvalues["case"]
        out[f"{label}_ncase"] = int((s[cancer] == 1).sum())

    # Adjusted OR: logistic, per SD protein, + alcohol
    acov = covs + ["alcohol"]
    s = x[incident | control].dropna(subset=[prot] + acov)
    z = (s[prot] - s[prot].mean()) / s[prot].std()
    X = sm.add_constant(pd.concat([z.rename("z"), s[acov]], axis=1))
    m = sm.Logit((s[cancer] == 1).astype(float), X).fit(disp=0)
    out["adj_or"] = float(np.exp(m.params["z"]))
    out["adj_or_p"] = m.pvalues["z"]

    # Cox: prevalent/undated cases excluded; controls censored at follow-up end
    s = x[incident | control].dropna(subset=[prot] + covs + ["Overall_Followup_Years"])
    t = np.where(s[cancer] == 1, s[cancer + "_Lead_Time_Years"], s["Overall_Followup_Years"])
    ev = (s[cancer] == 1).astype(int).values
    z = (s[prot] - s[prot].mean()) / s[prot].std()
    X = pd.concat([z.rename("z"), s[covs]], axis=1)
    m = PHReg(t, X.values, status=ev, ties="breslow").fit()
    b, se = m.params[0], m.bse[0]
    out.update(cox_hr=float(np.exp(b)), cox_lo=float(np.exp(b - 1.96 * se)),
               cox_hi=float(np.exp(b + 1.96 * se)), cox_p=float(m.pvalues[0]),
               cox_events=int(ev.sum()), cox_n=int(len(s)))
    return out


def main(olink_csv, clin_csv, out_dir):
    d = load(olink_csv, clin_csv)
    rows = []
    for cancer, prot, sex in PAIRS:
        # (a) both sexes, as in the original analysis (with and without a sex covariate), (b) sex-restricted
        rows.append(fit_layers(d, cancer, prot, None, sex_cov=False))
        rows.append(fit_layers(d, cancer, prot, None, sex_cov=True))
        if sex is not None:
            rows.append(fit_layers(d, cancer, prot, sex, sex_cov=False))
    res = pd.DataFrame(rows)
    os.makedirs(out_dir, exist_ok=True)
    res.to_csv(os.path.join(out_dir, "sex_restricted_check_results.csv"), index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    cols = ["cancer", "protein", "restriction", "sex_covariate", "de_log2fc", "de_p",
            "lt3_log2fc", "lt3_p", "adj_or", "adj_or_p", "cox_hr", "cox_p", "cox_events", "cox_n"]
    print(res[cols].to_string(index=False, float_format=lambda v: f"{v:.3g}"))


if __name__ == "__main__":
    main(*sys.argv[1:4])
