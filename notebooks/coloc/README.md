# Colocalisation scripts

These R scripts test whether deCODE pQTL signals and FinnGen R9 GWAS signals at the same locus share
a causal variant, using `coloc.abf` (approximate Bayes factors) and `susieR` (SuSiE, multi-signal).

| Script | Description |
|---|---|
| `24_run_coloc_abf.R` | Standard ABF colocalisation across ±1 Mb windows; outputs PP.H0–H4 per pair |
| `25_run_susie_coloc.R` | SuSiE-based credible-set colocalisation; runs L = 3, 5 and 10 |
| `26_audit_coloc.R` | Audit checks and summary across both methods |

**Protein–cancer pairs tested:** AGER–lung and KLK3–prostate (deCODE pQTL vs FinnGen R9).

**Output:** Results feed into Supplementary Table 4. The analyses use public deCODE and FinnGen summary
statistics only; no UK Biobank individual-level data are used here.

**Note on AGER–lung.** The MHC region around AGER is complex. ABF favours distinct signals (PP.H3 ≈ 0.98);
SuSiE is inconclusive in this region. These results do not directly test the primary UKB-PPP AGER MR,
which uses UKB-PPP pQTL instruments. See Methods 2.6 and Supplementary Table 4.
