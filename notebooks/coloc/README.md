# README FOR STUDENT

Please read this document carefully before reviewing the rest of the package. 

### Key Context

1. **These are supplementary deCODE pQTL–FinnGen R9 colocalization analyses.**
2. **They do not directly test the primary UKB-PPP MR signals** because regional UKB-PPP pQTL summary statistics were unavailable.
3. **The manuscript should therefore NOT remove or downgrade the primary Tier 1A assignments** solely because of these analyses.
4. **AGER and KLK3 have different colocalization conclusions and must not be described identically.**

### Final Interpretation

**AGER–lung:**
deCODE pQTL vs FinnGen R9 lung cancer. Standard `coloc.abf` across ±1 Mb gave PP.H3=0.9804 and PP.H4=0.0008, favoring distinct regional signals under the standard single-signal model. SuSiE could not resolve a sufficiently reliable multi-signal credible-set comparison in the complex MHC region, so SuSiE colocalization is technically inconclusive. This does not directly test the primary UKB-PPP AGER MR.

**KLK3–prostate:**
deCODE pQTL vs FinnGen R9 prostate cancer. Standard ABF gave PP.H3≈1.000 and PP.H4=1.97×10⁻⁶. SuSiE signal-level analysis also strongly favored distinct signals, with maximum PP.H4 approximately 10⁻⁶ or lower and stable results across L=3, 5 and 10. This is strong evidence for distinct regional deCODE KLK3 pQTL and FinnGen prostate-cancer signals. It does not directly test the primary UKB-PPP KLK3 MR.
