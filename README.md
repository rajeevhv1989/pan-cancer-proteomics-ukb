# Plasma proteomic cancer biomarker prioritisation in UK Biobank

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24621823.svg)](https://doi.org/10.5281/zenodo.24621823)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Analysis code for the manuscript:

> **A multi-layer computational framework for plasma proteomic cancer biomarker prioritisation in UK Biobank**
> Rajeev H Venkatesh, Naisarg Patel, Prakash Lingasamy, Andres Salumets, Vijayachitra Modhukur.
> Submitted to *Computational and Structural Biotechnology Journal* (2026).

| Author | ORCID |
|---|---|
| Rajeev H Venkatesh | [0009-0007-8854-1571](https://orcid.org/0009-0007-8854-1571) |
| Naisarg Patel | [0009-0000-6473-9224](https://orcid.org/0009-0000-6473-9224) |
| Prakash Lingasamy | [0000-0002-8826-4531](https://orcid.org/0000-0002-8826-4531) |
| Andres Salumets | [0000-0002-1251-8160](https://orcid.org/0000-0002-1251-8160) |
| Vijayachitra Modhukur (corresponding) | [0000-0002-7123-9903](https://orcid.org/0000-0002-7123-9903) |

---

## Overview

The framework ranks plasma proteins as candidate biomarkers for six cancers (prostate, lung, breast, colorectal,
endometrial and melanoma) using 2,909 Olink proteins measured in 52,995 UK Biobank participants. Each
protein–cancer pair is assessed in three independent layers of evidence:

1. **Machine learning** – LightGBM classifiers with cross-validated forward feature selection and SHAP stability,
   checked with incident-only and date-based chronological validation.
2. **Observational epidemiology** – covariate-adjusted differential abundance, adjusted odds ratios, lead-time
   (>3 years before diagnosis) and Cox regression, with sex-restricted and smoking sensitivity analyses.
3. **Genetics** – two-sample Mendelian randomisation (MR) with UKB-PPP cis-pQTLs against FinnGen R9 and R13,
   reverse MR, deCODE pQTL validation, colocalisation and an LD-aware MR for AGER.

The layers are combined into evidence tiers (Tier 1A, Tier 1B, Tier 3, Exploratory); see Methods 2.4.

```mermaid
flowchart TD
    A["UK Biobank Olink proteomics<br/>52,995 participants · 2,909 proteins · 6 cancers"]
    G["Public summary statistics<br/>UKB-PPP and deCODE pQTL<br/>FinnGen R9/R13 · 1000 Genomes"]

    subgraph ML["1. Machine learning"]
        ML1["LightGBM + forward selection<br/>SHAP stability"]
        ML2["Incident-only and date-based<br/>chronological validation"]
        ML1 --> ML2
    end

    subgraph OBS["2. Observational epidemiology"]
        O1["Differential abundance · adjusted OR<br/>lead-time >3 years · Cox HR"]
        O2["Sex-restricted and<br/>smoking sensitivity"]
        O1 --> O2
    end

    subgraph GEN["3. Genetics"]
        G1["Two-sample MR (R9, R13 replication)<br/>reverse MR · deCODE validation"]
        G2["Colocalisation (ABF, SuSiE)<br/>LD-aware MR for AGER<br/>Open Targets GWAS support"]
        G1 --> G2
    end

    T["Evidence integration<br/>Tier 1A · Tier 1B · Tier 3 · Exploratory"]

    A --> ML
    A --> OBS
    G --> GEN
    ML --> T
    OBS --> T
    GEN --> T

    classDef box fill:#ffffff,stroke:#000000,stroke-width:1px,color:#000000;
    class A,G,ML1,ML2,O1,O2,G1,G2,T box;
    style ML fill:#ffffff,stroke:#000000,stroke-width:1px,color:#000000
    style OBS fill:#ffffff,stroke:#000000,stroke-width:1px,color:#000000
    style GEN fill:#ffffff,stroke:#000000,stroke-width:1px,color:#000000
```

---

## Data

This repository contains **code only**. No individual-level UK Biobank data, and no files derived from them,
are included.

| Data | Source | Used in |
|---|---|---|
| UK Biobank Olink Explore 3072 NPX and clinical fields | [UK Biobank](https://www.ukbiobank.ac.uk/enable-your-research/apply-for-access) (approved application required) | ML, observational layers |
| UKB-PPP pQTL summary statistics | Sun et al. 2023, *Nature* ([doi](https://doi.org/10.1038/s41586-023-06592-6)); Synapse syn51364943 | MR instruments |
| deCODE pQTL summary statistics | Ferkingstad et al. 2021, *Nat Genet* ([doi](https://doi.org/10.1038/s41588-021-00978-w)) | Supplementary MR, colocalisation |
| FinnGen R9 and R13 GWAS summary statistics | [FinnGen](https://www.finngen.fi/en/access_results) | MR outcomes, colocalisation |
| 1000 Genomes Phase 3 (GRCh38, EUR) | [IGSR](https://www.internationalgenome.org/) | LD matrix for AGER MR |
| Open Targets Platform (release 26.09) | [GraphQL API](https://platform.opentargets.org/) | GWAS support layer |

UK Biobank fields used directly: age at recruitment (21022), recorded sex (31) and smoking status (20116).
Place downloaded data under `data/`, which is excluded from git by `.gitignore`.

---

## Installation

Tested with Python 3.11 on macOS and Linux.

```bash
conda env create -f environment.yml
conda activate pan_cancer
```

Or, with pip: `pip install -r requirements.txt`.
Colocalisation uses R (≥ 4.2) with `coloc`, `susieR`, `data.table` and `dplyr`.

---

## Reproducing the manuscript

Run the steps in this order. Scripts in `scripts/` take input paths as arguments; see each script's header for usage.

| Step | Code | Produces (manuscript) |
|---|---|---|
| 0 | `scripts/make_trueage_clinical.py` | Clinical file with true age (field 21022); **run first** |
| 1 | `notebooks/03_aim1_all_cancers.ipynb` (uses `src/`) | Base LightGBM models, SHAP-stable proteins – Table 2, Suppl. Table 5, Suppl. Fig. 2 |
| 2 | `scripts/ml_chrono_datecut.py` | Incident-only and date-based chronological validation – Table 2, Suppl. Table 5 (Methods 2.9) |
| 3 | `scripts/observational_rerun.py` | Differential abundance, adjusted OR, lead-time, Cox HR (Methods 2.3) |
| 4 | `scripts/sex_restricted_check.py` | Sex-restricted analysis – Results 3.10 |
| 5 | `scripts/smoking_sensitivity.py` | Smoking sensitivity – Suppl. Table 7 |
| 6 | `notebooks/07_pqtl_gwas_lookup.ipynb` | pQTL lookup and Open Targets GWAS support |
| 7 | `scripts/download_ukbppp_pqtl.py`, `notebooks/18_two_sample_mr.ipynb` | Forward MR in FinnGen R9 – Table 4, Suppl. Table 2 |
| 8 | `notebooks/19_finngen_r13_replication.ipynb` | MR replication in FinnGen R13 – Suppl. Table 3 |
| 9 | `scripts/ager_ld_aware_mr.py` | LD-aware MR for AGER – Results 3.7, Suppl. Tables 2–3 |
| 10 | `notebooks/22_decode_pqtl_mr.ipynb` | deCODE pQTL validation – Methods 2.6, Table 5 |
| 11 | `notebooks/23_reverse_mr.ipynb` | Reverse MR – Table 4 (Reverse MR column), Results 3.6 |
| 12 | `notebooks/coloc/24–26_*.R` | Colocalisation (ABF and SuSiE) – Suppl. Table 4 |
| 13 | `scripts/build_evidence.py` | Evidence tiers and proportional-hazards check – Table 3, Suppl. Table 1 |
| 14 | `scripts/build_evidence_summary.py` | Evidence summary – Suppl. Table 6 |

### Earlier and exploratory code

Kept for transparency. These files are **not** needed to reproduce the reported results.

| Code | Status |
|---|---|
| `notebooks/17_mr_colocalisation.ipynb` | Earlier proxy MR using Open Targets genetic scores (before UKB-PPP pQTL instruments were available); replaced by notebooks 18–23 and R scripts 24–26 |
| `notebooks/14_lead_time_temporal.ipynb`, `16_candidate_table.ipynb` | Earlier observational analyses, replaced by steps 3 and 13 |
| `notebooks/20_horizon_sensitivity_classification.ipynb`, `21_chronological_split_classification.ipynb` | Earlier validation models, replaced by step 2 (sex-specific controls and date-based split) |
| `notebooks/04_aim2_shared_signatures.ipynb`, `05_aim3_specific_signatures.ipynb`, `08_full_de_pathway_enrichment.ipynb`, `src/aim4_latent.py` | Exploratory analyses not reported in the manuscript |
| `scripts/compare_results.py`, `notebooks/compare_shap_fold_methods.py` | Development checks |

---

## Repository structure

```
.
├── notebooks/        Analysis notebooks (outputs cleared)
│   └── coloc/        R colocalisation scripts
├── scripts/          Standalone analysis scripts (final analyses)
├── src/              Shared Python modules (data loading, QC, models, metrics, plots)
├── data/             Input data – not tracked
├── outputs/          Results – not tracked
├── environment.yml
├── requirements.txt
└── LICENSE
```

---

## Notes

- **Age variable.** Age is UK Biobank field 21022. An earlier clinical extract labelled field 21002 (body weight, kg)
  as age; `make_trueage_clinical.py` corrects this, and all reported results use true age.
- **Sex-specific cancers.** Prostate models use men only; breast and endometrial models use women only (field 31).
  In the ML models this applies to controls; in the observational analyses to cases and controls.
- **Imputation.** The chronological models impute missing values with training-set medians only.
- **Small numbers.** Any summary file shared here follows the UK Biobank rule of at least 5 participants per cell.

---

## Citation

If you use this code, please cite the Zenodo archive (and the article once published):

> Venkatesh RH, Patel N, Lingasamy P, Salumets A, Modhukur V. Code for: A multi-layer computational framework for
> plasma proteomic cancer biomarker prioritisation in UK Biobank (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.24621823

---

## Acknowledgements and licence

This research was conducted using the UK Biobank Resource under Application Number 1224312. We thank the
participants of UK Biobank and FinnGen, and the UKB-PPP and deCODE consortia for making summary statistics available.

Code is released under the [MIT License](LICENSE). Use of UK Biobank data is governed by the UK Biobank Access Agreement.

## Contact

Vijayachitra Modhukur, University of Tartu – vijayachitra.modhukur@ut.ee
