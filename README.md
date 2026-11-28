# UK Biobank Pan-Cancer Proteomics

Code and analysis notebooks for the manuscript:

> **A multi-layer computational framework for plasma proteomic cancer biomarker prioritisation in UK Biobank**  
> Rajeev H Venkatesh [![ORCID](https://img.shields.io/badge/ORCID-0009--0007--8854--1571-brightgreen)](https://orcid.org/0009-0007-8854-1571), Naisarg Patel [![ORCID](https://img.shields.io/badge/ORCID-0009--0000--6473--9224-brightgreen)](https://orcid.org/0009-0000-6473-9224), Prakash Lingasamy [![ORCID](https://img.shields.io/badge/ORCID-0000--0002--8826--4531-brightgreen)](https://orcid.org/0000-0002-8826-4531), Andres Salumets [![ORCID](https://img.shields.io/badge/ORCID-0000--0002--1251--8160-brightgreen)](https://orcid.org/0000-0002-1251-8160), Vijayachitra Modhukur [![ORCID](https://img.shields.io/badge/ORCID-0000--0002--7123--9903-brightgreen)](https://orcid.org/0000-0002-7123-9903)  
> manuscript submitted

---

## Data

This repository contains **code only**. The underlying data are not included:

| Data source | Access |
|---|---|
| UK Biobank Olink Explore 3072 NPX values | [UK Biobank Access Application](https://www.ukbiobank.ac.uk/enable-your-research/apply-for-access) |
| UKB-PPP pQTL summary statistics | [Sun et al. 2023, *Nature*](https://doi.org/10.1038/s41586-023-06592-6) — download via `scripts/download_ukbppp_pqtl.py` |
| FinnGen R9 GWAS | [FinnGen R9 results](https://www.finngen.fi/en/access_results) |
| FinnGen R13 GWAS | [FinnGen R13 results](https://www.finngen.fi/en/access_results) |
| deCODE pQTL summary statistics | [Ferkingstad et al. 2021, *Nature Genetics*](https://doi.org/10.1038/s41588-021-00978-w) |

Place downloaded data under `data/` (excluded from git via `.gitignore`).

---

## Setup

```bash
conda env create -f environment.yml
conda activate pan_cancer
# or: pip install -r requirements.txt
```

---

## Notebook order

Run notebooks in numeric order.

| Notebook | Description |
|---|---|
| `03_aim1_all_cancers.ipynb` | LightGBM classification — base model (all cancers) |
| `04_aim2_shared_signatures.ipynb` | Shared protein signatures across cancers |
| `05_aim3_specific_signatures.ipynb` | Cancer-specific protein signatures |
| `07_pqtl_gwas_lookup.ipynb` | pQTL / GWAS lookup for candidate proteins |
| `08_full_de_pathway_enrichment.ipynb` | Differential expression + pathway enrichment |
| `14_lead_time_temporal.ipynb` | Lead-time temporal analysis |
| `16_candidate_table.ipynb` | Candidate protein–cancer pair table |
| `17_mr_colocalisation.ipynb` | Colocalisation analysis (Python) |
| `18_two_sample_mr.ipynb` | Two-sample Mendelian randomisation (FinnGen R9) |
| `19_finngen_r13_replication.ipynb` | MR replication in FinnGen R13 |
| `20_horizon_sensitivity_classification.ipynb` | Sensitivity: horizon classification |
| `21_chronological_split_classification.ipynb` | Sensitivity: chronological split |
| `22_decode_pqtl_mr.ipynb` | deCODE pQTL MR |
| `23_reverse_mr.ipynb` | Reverse MR (cancer → protein) |

### R-based colocalisation
```bash
Rscript notebooks/coloc/24_run_coloc_abf.R
```

---

## Scripts

| Script | Description |
|---|---|
| `scripts/download_ukbppp_pqtl.py` | Download UKB-PPP pQTL summary stats |
| `scripts/compare_results.py` | Compare result tables across versions |
| `scripts/make_trueage_clinical.py` | Prepare corrected clinical file (run first; see script header) |
| `scripts/sex_restricted_check.py` | Sex-stratified observational sensitivity check |
| `scripts/observational_rerun.py` | Rerun observational analyses (DE, OR, Cox) |
| `scripts/build_evidence.py` | Build evidence integration table |
| `scripts/build_evidence_summary.py` | Build Supplementary Table 6 (evidence summary) |
| `scripts/smoking_sensitivity.py` | Smoking sensitivity analysis (adds UKB field 20116 as covariate; results in Supplementary Table 7) |
| `scripts/ml_chrono_datecut.py` | Date-based chronological split classification (calendar-date cutoff; imputation with training-set medians only; results in Table 2 / Supplementary Table 5) |
| `scripts/ager_ld_aware_mr.py` | LD-aware (correlation-adjusted) IVW Mendelian randomisation for AGER → lung cancer using public FinnGen and 1000 Genomes data |

---

## Repository structure

```
.
├── notebooks/          # Analysis notebooks (in run order)
│   └── coloc/          # R-based colocalisation
├── src/                # Shared Python modules
├── scripts/            # Standalone analysis scripts
├── outputs/            # Analysis outputs (not tracked)
├── data/               # Data files (NOT tracked — UK Biobank access)
├── environment.yml
└── requirements.txt
```

---

## Age variable correction
> **Note on age variable:** Age is UKB field 21022. An earlier clinical extract mislabelled field 21002 (body weight in kg) as age; the reported observational results use the corrected field.

---

## Note on UK Biobank data

All data use is governed by the UK Biobank Access Agreement.
No participant-level data, NPX values, or derived participant files are included
in this repository. protein-level results with cell counts ≥ 5.
