"""
Download UKB-PPP pGWAS summary statistics for Tier 1/2 candidate proteins.
Source: Synapse syn51364943 (Sun et al. 2023, Nature)
Cohort: European (discovery), N=54,219

Run from the project root with the project venv active:
    python scripts/download_ukbppp_pqtl.py

You will be prompted to enter your Synapse username and password.
Nothing is printed to screen — credentials are handled by synapseclient internally.

Output: data/ukbppp/{GENE}_*.tar files, then extracted to data/ukbppp/{GENE}/
"""

import synapseclient
from synapseclient import Synapse
import synapseutils
from pathlib import Path
import tarfile
import sys

# ── Config ────────────────────────────────────────────────────────────────────
FOLDER_SYN_ID  = "syn51365303"   # European (discovery) folder
TARGET_GENES   = {"KLK3", "WFDC2", "CEACAM5", "CGA", "MSMB", "AGER"}
OUT_DIR        = Path("data/ukbppp")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ── Login (prompts for credentials — nothing stored in transcript) ─────────────
print("Logging in to Synapse...")
syn = synapseclient.login()   # prompts for username + password interactively
print(f"Logged in as: {syn.credentials.username}\n")

# ── Find matching files in the European (discovery) folder ────────────────────
print(f"Querying folder {FOLDER_SYN_ID} for {TARGET_GENES}...")
children = syn.getChildren(FOLDER_SYN_ID, includeTypes=["file"])

to_download = {}  # gene -> (synId, fileName)
for child in children:
    name = child["name"]
    gene = name.split("_")[0]
    if gene in TARGET_GENES:
        to_download[gene] = (child["id"], name)
        print(f"  Found: {name}  ({child['id']})")

missing = TARGET_GENES - set(to_download.keys())
if missing:
    print(f"\nWARNING: Not found in folder: {missing}")
    print("These proteins may not be on the Olink Explore panel covered by UKB-PPP.")

print(f"\nDownloading {len(to_download)} files (~520 MB each) to {OUT_DIR}/")

# ── Download and extract ───────────────────────────────────────────────────────
for gene, (syn_id, fname) in to_download.items():
    tar_path = OUT_DIR / fname
    extract_dir = OUT_DIR / gene

    if extract_dir.exists() and any(extract_dir.iterdir()):
        print(f"  {gene}: already extracted, skipping.")
        continue

    print(f"  Downloading {fname}...")
    entity = syn.get(syn_id, downloadLocation=str(OUT_DIR))
    print(f"  Extracting {fname}...")
    with tarfile.open(tar_path, "r") as tf:
        tf.extractall(extract_dir)
    tar_path.unlink()  # remove tar after extraction to save disk
    print(f"  {gene}: done → {extract_dir}/")

print("\nAll downloads complete.")
print("Files in data/ukbppp/:")
for d in sorted(OUT_DIR.iterdir()):
    print(f"  {d.name}/")
    for f in sorted(d.iterdir())[:3]:
        print(f"    {f.name}")
