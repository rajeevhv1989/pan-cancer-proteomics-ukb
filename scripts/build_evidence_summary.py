"""Update Supplementary Table 6 (evidence summary) with the sex-restricted observational layers.
Usage: python3 -I build_evidence_summary.py <st6_docx> <rerun_out_dir> <out_docx>
"""
import os
import sys
import math
import pandas as pd
import docx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from docx_tools import clear_highlights, set_cell, remove_row, replace_once

SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def fdr(p):
    if p == 0 or p < 1e-300:
        return "<10⁻³⁰⁰"
    if p >= 0.001:
        return f"{p:.3f}" if p < 0.01 else f"{p:.2f}"
    m, e = f"{p:.1e}".split("e")
    return f"{m}×10{str(int(e)).translate(SUP)}"


src, rerun, dst = sys.argv[1:4]
de = pd.read_csv(os.path.join(rerun, "de_leadtime_all_proteins.csv")).set_index(["cancer", "protein"])
oc = pd.read_csv(os.path.join(rerun, "adjOR_cox_54pairs.csv")).set_index(["cancer", "protein"])
CAN = {"Prostate": "Prostate_Cancer", "Lung": "Lung_Cancer", "Colorectal": "Colorectal_Cancer"}

d = docx.Document(src)
clear_highlights(d)
t = d.tables[0]
log = []
for row in list(t.rows[1:]):
    c = row.cells
    tier, canc, prot = c[0].text.strip(), c[1].text.strip(), c[2].text.strip()
    if (canc, prot) in {("Breast", "CGA"), ("Endometrial", "MSMB")}:
        remove_row(t, row)
        log.append(f"removed {canc} {prot}")
        continue
    k = (CAN[canc], prot.lower())
    a, b = de.loc[k], oc.loc[k]
    lt_ns = "" if a.lt3_fdr < 0.05 else "; NS"
    set_cell(c[3], f"{a.de_log2fc:.2f} ({fdr(a.de_fdr)})")
    set_cell(c[4], f"{b.adj_OR:.2f} ({fdr(b.adj_fdr)})")
    set_cell(c[5], f"{a.lt3_log2fc:.2f} ({fdr(a.lt3_fdr)}{lt_ns})")
    set_cell(c[6], f"{b.cox_HR:.2f} ({fdr(b.cox_fdr)})")
    log.append(f"updated {canc} {prot}")

legend_old = "Legend: Green shading = supported;"
for p in d.paragraphs:
    if p.text.startswith(legend_old):
        replace_once(d, legend_old,
                     "Observational layers (differential expression, adjusted OR, lead time >3 yr, Cox HR) are from the "
                     "sex-restricted analysis: prostate cancer in men only and breast and endometrial cancer in women only; "
                     "other cancers in both sexes with sex as a covariate. Values are estimate (FDR); FDR across all proteins "
                     "within each cancer (differential expression, lead time) or across 54 pre-specified protein–cancer pairs "
                     "(adjusted OR, Cox). CGA–breast and MSMB–endometrial were removed because no observational layer was "
                     "supported after sex restriction. " + legend_old, log)
        break
d.save(dst)
print("\n".join(log))
