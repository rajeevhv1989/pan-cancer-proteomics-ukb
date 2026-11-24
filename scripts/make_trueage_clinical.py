"""Prepare the clinical file used by the observational scripts.

In the clinical extract, the column labelled 'Age_at_Recruitment' is UK Biobank field 21002 (body weight, kg).
This script renames that column to 'Weight_kg_p21002' and adds true age at recruitment (UK Biobank field 21022,
column 'p21022') under the name 'Age_at_Recruitment', so the downstream scripts use true age.

Usage: python3 -I make_trueage_clinical.py <clinical_csv> <csv_with_eid_and_p21022> <out_clinical_csv>

Run this first, then pass <out_clinical_csv> as the clinical file to:
  scripts/observational_rerun.py <olink_csv> <out_clinical_csv> <out_dir>
  scripts/build_evidence.py <out_dir> <supp_table1_csv> <olink_csv> <out_clinical_csv>
  scripts/sex_restricted_check.py <olink_csv> <out_clinical_csv> <out_dir>
"""
import sys
import pandas as pd

clin_csv, age_csv, out_csv = sys.argv[1:4]
c = pd.read_csv(clin_csv).rename(columns={"Age_at_Recruitment": "Weight_kg_p21002"})
a = pd.read_csv(age_csv, usecols=["eid", "p21022"]).rename(columns={"p21022": "Age_at_Recruitment"})
c = c.merge(a, on="eid", how="left")
assert c["Age_at_Recruitment"].notna().all(), "true age (field 21022) missing for some participants"
c.to_csv(out_csv, index=False)
