from pathlib import Path

BASE_DIR    = Path(__file__).parent.parent
DATA_DIR    = BASE_DIR / "data"
OUTPUT_DIR  = BASE_DIR / "outputs"
FIGURES_DIR = OUTPUT_DIR / "figures"
RESULTS_DIR = OUTPUT_DIR / "results"
MODELS_DIR  = OUTPUT_DIR / "models"

for d in [FIGURES_DIR, RESULTS_DIR, MODELS_DIR]:
    d.mkdir(parents=True, exist_ok=True)

DATA_FILE = DATA_DIR / "pan_cancer_olink_enriched.csv"
SEX_COL   = "Sex_for_stratification"

CANCER_LABELS = [
    "Breast_Cancer",
    "Prostate_Cancer",
    "Colorectal_Cancer",
    "Lung_Cancer",
    "Melanoma",
    "Endometrial_Cancer",
]

ICD10_MAP = {
    "Breast_Cancer":     "C50",
    "Prostate_Cancer":   "C61",
    "Colorectal_Cancer": "C18-C20",
    "Lung_Cancer":       "C34",
    "Melanoma":          "C43",
    "Endometrial_Cancer":"C54",
}

ID_COL         = "eid"
RANDOM_STATE   = 42
CV_FOLDS       = 5
TRAIN_FRACTION = 0.80
MISSING_THRESH = 0.20
TOP_N_PROTEINS = 50

# Chronological split (train on earlier blood draws, test on later) is implemented
# in notebook 21_chronological_split_classification.ipynb.
# Base models use stratified random split.
SPLIT_METHOD = "stratified"

# 1:10 case:control ratio used for Endometrial sensitivity analysis only.
ENDOMETRIAL_SENSITIVITY_RATIO = 10
