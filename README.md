# UK Biobank Pan-Cancer Proteomics

Code and analysis notebooks for the manuscript:

> **Multi-cancer plasma proteomics using UK Biobank Olink data**  
> Rajeev H V, Naisarg Patel, Prakash Lingasamy, Andres Salumets, Vijaya Chitra Modhukur  
> *Computers in Biology and Medicine* (2026)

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

Run notebooks in numeric order. Each notebook saves its outputs to `outputs/results/`.

| Notebook | Description |
|---|---|
| `03_aim1_all_cancers.ipynb` | LightGBM classification — base model (all cancers) |
| `04_aim2_shared_signatures.ipynb` | Shared protein signatures across cancers |
| `05_aim3_specific_signatures.ipynb` | Cancer-specific protein signatures |
| `07_pqtl_gwas_lookup.ipynb` | pQTL / GWAS lookup for candidate proteins |
| `08_full_de_pathway_enrichment.ipynb` | Differential expression + pathway enrichment |
| `13_bmi_adjusted_associations.ipynb` | BMI-adjusted OR and lead-time associations |
| `14_lead_time_temporal.ipynb` | Lead-time temporal analysis |
| `15_cox_time_to_event.ipynb` | Cox proportional-hazards time-to-event models |
| `16_candidate_table.ipynb` | Candidate protein–cancer pair table |
| `17_mr_colocalisation.ipynb` | Colocalisation analysis (Python) |
| `18_two_sample_mr.ipynb` | Two-sample Mendelian randomisation (FinnGen R9) |
| `19_finngen_r13_replication.ipynb` | MR replication in FinnGen R13 |
| `20_horizon_sensitivity_classification.ipynb` | Sensitivity: horizon classification |
| `21_chronological_split_classification.ipynb` | Sensitivity: chronological split |
| `22_decode_pqtl_mr.ipynb` | deCODE pQTL MR |
| `23_reverse_mr.ipynb` | Reverse MR (cancer → protein) |
| `24_sex_restricted_observational.ipynb` | Sex-restricted observational analyses |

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
| `scripts/sex_restricted_check.py` | Sex-stratified observational sensitivity check |
| `scripts/observational_rerun.py` | Rerun observational analyses (DE, OR, Cox) |
| `scripts/build_evidence.py` | Build evidence integration table |
| `scripts/build_st7.py` | Build Supplementary Table 7 |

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
