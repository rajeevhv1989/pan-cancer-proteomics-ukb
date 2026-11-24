"""Combine the rerun observational layers with the GWAS/MR columns from the original pipeline -> Supplementary Table 1,
# NOTE: Run scripts/make_trueage_clinical.py first to generate a clinical file with true age (UKB field 21022).
final tier table, and a proportional-hazards check for the tiered pairs.

Usage: python3 -I build_evidence.py <rerun_out_dir> <supp_table1_csv> <olink_csv> <clinical_csv>
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

out_dir, st1_path, olink_csv, clin_csv = sys.argv[1:5]
de = pd.read_csv(os.path.join(out_dir, "de_leadtime_all_proteins.csv"))
oc = pd.read_csv(os.path.join(out_dir, "adjOR_cox_54pairs.csv"))
st1 = pd.read_csv(st1_path)

# Pairs no longer tiered and not SHAP-stable: drop (they were only listed because they were tiered)
st1 = st1[~((st1["cancer"] == "Endometrial_Cancer") & (st1["protein"] == "msmb"))]
st1 = st1[~((st1["cancer"] == "Prostate_Cancer") & (st1["protein"] == "cga"))]

d = de.set_index(["cancer", "protein"])
o = oc.set_index(["cancer", "protein"])
obs_cols = ["de_log2fc", "de_fdr", "de_sig", "adj_OR", "adj_fdr", "adj_sig",
            "lt3yr_log2fc", "lt3yr_fdr", "lt3yr_sig", "cox_HR", "cox_fdr", "cox_sig"]
for c in obs_cols:
    st1[c] = np.nan
st1[["de_sig", "adj_sig", "lt3yr_sig", "cox_sig"]] = False
for i, r in st1.iterrows():
    k = (r["cancer"], r["protein"])
    if k in d.index:
        st1.loc[i, ["de_log2fc", "de_fdr"]] = d.loc[k, ["de_log2fc", "de_fdr"]].values
        st1.loc[i, "de_sig"] = bool(d.loc[k, "de_fdr"] < 0.05)
    if k in o.index:  # layers 2-4 evaluated for the 54 pre-specified pairs
        st1.loc[i, ["lt3yr_log2fc", "lt3yr_fdr"]] = d.loc[k, ["lt3_log2fc", "lt3_fdr"]].values
        st1.loc[i, "lt3yr_sig"] = bool(d.loc[k, "lt3_fdr"] < 0.05 and np.sign(d.loc[k, "lt3_log2fc"]) == np.sign(d.loc[k, "de_log2fc"]))
        st1.loc[i, ["adj_OR", "adj_fdr", "cox_HR", "cox_fdr"]] = o.loc[k, ["adj_OR", "adj_fdr", "cox_HR", "cox_fdr"]].values
        st1.loc[i, "adj_sig"] = bool(o.loc[k, "adj_fdr"] < 0.05)
        st1.loc[i, "cox_sig"] = bool(o.loc[k, "cox_fdr"] < 0.05)

st1["gwas_sig"] = st1["gwas_sig"].astype(str).str.lower().eq("true")
st1["mr_replicated"] = st1["mr_replicated"].astype(str).str.lower().eq("true")
st1["evidence_score"] = st1[["de_sig", "adj_sig", "lt3yr_sig", "cox_sig", "gwas_sig", "mr_replicated"]].sum(axis=1).astype(int)
st1["n_observational"] = st1[["de_sig", "adj_sig", "lt3yr_sig", "cox_sig"]].sum(axis=1).astype(int)


def tier(r):
    if r["tier"] == "Exploratory":
        return "Exploratory"
    if r["mr_replicated"] and r["n_observational"] >= 2:
        return "1A"
    if r["n_observational"] >= 4:
        return "1B"
    if r["n_observational"] >= 2 and r["protein"] in {"klk3", "ager", "wfdc2", "ceacam5", "cga", "msmb"}:
        return "2"
    return "3"


st1["tier"] = st1.apply(tier, axis=1)
st1["sex_restriction"] = st1["cancer"].map({"Prostate_Cancer": "male only", "Breast_Cancer": "female only",
                                            "Endometrial_Cancer": "female only"}).fillna("both sexes (sex covariate)")
SPECIAL = {("Breast_Cancer", "cga"): "Tier 1B in sex-mixed analysis; no layer supported when restricted to women",
           ("Lung_Cancer", "ager"): None}


def make_note(r):
    k = (r["cancer"], r["protein"])
    if k in SPECIAL and SPECIAL[k]:
        return SPECIAL[k]
    if k == ("Lung_Cancer", "ager"):
        return f"Lead-time >3 yr tested, not significant (FDR={r['lt3yr_fdr']:.2f})"
    if r["tier"] == "Exploratory":
        return "MR only; no observational layer supported"
    if r["evidence_score"] == 0:
        return "No validation layer supported"
    if r["n_observational"] == 1 and r["de_sig"] and r["evidence_score"] == 1:
        return "Differential abundance only"
    return ""


st1["note"] = st1.apply(make_note, axis=1)
order = {"1A": 0, "1B": 1, "2": 2, "Exploratory": 3, "3": 4}
st1 = st1.sort_values(["tier", "cancer", "mean_abs_shap"], key=lambda s: s.map(order) if s.name == "tier" else s,
                      ascending=[True, True, False])
st1.to_csv(os.path.join(out_dir, "Supplementary_Table1_CandidateProteins_v24.csv"), index=False)
print(st1["tier"].value_counts().to_dict())
print("evidence score 0:", st1.loc[st1.evidence_score == 0, ["cancer", "protein"]].values.tolist())
print(st1.loc[st1.tier.isin(["1A", "1B", "2", "Exploratory"]) | (st1.protein == "cga"),
              ["tier", "cancer", "protein", "de_sig", "adj_sig", "lt3yr_sig", "cox_sig", "gwas_sig", "mr_replicated", "evidence_score"]].to_string(index=False))

# Proportional-hazards check (Schoenfeld residuals vs time) for the tiered pairs
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import observational_rerun as orr
from statsmodels.duration.hazard_regression import PHReg
clin = pd.read_csv(clin_csv).set_index("eid")
clin["male"] = (clin["Sex_for_stratification"] == "Male").astype(float)
clin["alcohol"] = clin["Alcohol_Intake_Frequency"].map(orr.ALC)
clin["cancer_free"] = clin[orr.CANCERS].fillna(0).sum(axis=1) == 0
prot = pd.read_csv(olink_csv, usecols=["eid", "klk3", "ager", "wfdc2", "ceacam5"]).set_index("eid")
clin = clin.loc[clin.index.intersection(prot.index)]
rows = []
for cancer, p in [("Prostate_Cancer", "klk3"), ("Lung_Cancer", "ager"), ("Lung_Cancer", "wfdc2"), ("Lung_Cancer", "ceacam5")]:
    s, inc, lead, covs = orr.sample(clin, cancer)
    x = s.assign(z=prot.loc[s.index, p], case=inc.astype(int), lead=lead).dropna(subset=["z"])
    x["z"] = (x["z"] - x["z"].mean()) / x["z"].std()
    t = np.where(x["case"] == 1, x["lead"], x["Overall_Followup_Years"])
    m = PHReg(t, x[["z"] + covs].to_numpy(float), status=x["case"].to_numpy(), ties="breslow").fit()
    sr = m.schoenfeld_residuals[:, 0]
    ev = x["case"].to_numpy() == 1
    rho, pv = stats.spearmanr(t[ev], sr[ev])
    rows.append(dict(cancer=cancer, protein=p, rho_time=rho, p_ph=pv))
ph = pd.DataFrame(rows)
ph.to_csv(os.path.join(out_dir, "cox_PH_check.csv"), index=False)
print(ph.to_string(index=False))
