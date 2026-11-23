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

## Recorded sex versus KLK3-based sex imputation (`gmm_sex_comparison.csv`)
A two-component Gaussian mixture on KLK3 classifies about 2,000 men (7.8%) as women in this cohort, including 149
prostate cancer cases. Restricting by KLK3-imputed sex therefore leaves residual sex mixing. With imputed sex, CGA–breast
appears associated in all four layers and KLK3 itself appears associated with breast cancer; with recorded sex, both are null.

| Pair | Sex definition | DE log2FC (p) | Adj OR (p) | Cox HR (p) |
|---|---|---|---|---|
| CGA – Breast | KLK3-imputed | 0.135 (5×10⁻⁴) | 1.14 (5×10⁻⁴) | 1.15 (2×10⁻⁴) |
| CGA – Breast | recorded (field 31) | 0.050 (0.16) | 1.04 (0.18) | 1.05 (0.096) |
| KLK3 – Breast | KLK3-imputed | −0.053 (0.005) | 0.91 (0.003) | 0.91 (0.005) |
| KLK3 – Breast | recorded (field 31) | 0.002 (0.91) | 1.00 (0.97) | 1.00 (0.94) |

(p-values from the check script; the final values with FDR are in Supplementary Table 1.)

## Conclusion
Recorded sex (field 31) is complete for all 52,995 participants and is used for all sex-restricted analyses.
