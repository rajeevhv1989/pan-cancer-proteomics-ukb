"""Smoking sensitivity analysis for the observational evidence layers.

Same models as observational_rerun.py (true age, field 21022; BMI; sex where applicable; sex-restricted
analysis of prostate, breast and endometrial cancer), with smoking status at recruitment (UK Biobank
field 20116, instance 0) added as a covariate: indicators for previous and current smoking, never
smoking as reference. Participants with "Prefer not to answer" or missing smoking status are excluded.

Run make_trueage_clinical.py first and use its output as <clinical_csv>.
Usage (from the repository root): python3 -I scripts/smoking_sensitivity.py scripts <olink_csv> <clinical_csv> <csv_with_eid_and_p20116_i0> <out_dir>
Results are reported in Supplementary Table 7.
"""
import os
import sys

rerun_dir, olink_csv, clin_csv, smoke_csv, out_dir = sys.argv[1:6]
sys.path.insert(0, rerun_dir)
import pandas as pd  # noqa: E402
import observational_rerun as orr  # noqa: E402

_load, _sample = orr.load, orr.sample


def load(olink_csv, clin_csv):
    clin, prot = _load(olink_csv, clin_csv)
    sm = pd.read_csv(smoke_csv, usecols=["eid", "p20116_i0"]).set_index("eid")["p20116_i0"]
    s = sm.reindex(clin.index)
    clin["smoke_prev"] = (s == "Previous").astype(float)
    clin["smoke_curr"] = (s == "Current").astype(float)
    clin["smoke_ok"] = s.isin(["Never", "Previous", "Current"])
    print("smoking status: never/previous/current/excluded =",
          int((s == "Never").sum()), int((s == "Previous").sum()), int((s == "Current").sum()),
          int((~clin["smoke_ok"]).sum()))
    return clin, prot


def sample(clin, cancer):
    s, incident, lead, covs = _sample(clin, cancer)
    ok = s["smoke_ok"]
    return s[ok], incident[ok], lead[ok], covs + ["smoke_prev", "smoke_curr"]


orr.load, orr.sample = load, sample
orr.main(olink_csv, clin_csv, out_dir)
