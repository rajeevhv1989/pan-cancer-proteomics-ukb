# Sex restriction for sex-specific cancers: check and comparison

## Background
In the earlier observational analyses, models for prostate, breast and endometrial cancer included participants of both
sexes (Cox n ≈ 42,000). Because several candidate proteins differ strongly between men and women, this produced
sex-related associations, for example KLK3 appearing protective for breast (HR 0.68) and endometrial cancer (HR 0.82).

## Check (`sex_restricted_check.py`)
The four observational layers were refitted for the sex-specific pairs (a) in both sexes without a sex covariate,
(b) in both sexes with a sex covariate, and (c) restricted to the relevant sex using the recorded sex field (UKB field 31).
Runs (a) reproduce the sex-related pattern; (b) and (c) remove it. Lung pairs change little with sex adjustment.
Results: `sex_restricted_check_results.csv`. The final analysis is in `scripts/observational_rerun.py`.

## Conclusion
Recorded sex (field 31) is complete for all 52,995 participants and is used for all sex-restricted analyses.
