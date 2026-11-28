"""LD-aware (correlation-adjusted) IVW Mendelian randomisation for AGER -> lung cancer.

Inputs (all public): four UKB-PPP AGER cis-pQTL instruments (Table 5; betas refer to the second allele in the
UKB-PPP variant ID), FinnGen R9 C3_BRONCHUS_LUNG_EXALLC and R13 C3_BRONCHUS_LUNG_WIDE summary statistics at the
four GRCh38 positions (r9.txt, r13.txt, fetched with tabix), and 1000 Genomes Phase 3 GRCh38 genotypes for the
503 EUR samples (geno.vcf, fetched with bcftools). Estimator: generalised IVW
  beta = (bx' O^-1 by) / (bx' O^-1 bx),  se = sqrt(1 / (bx' O^-1 bx)),  O_ij = se_yi se_yj r_ij,
with multiplicative random effects se * sqrt(max(1, Q/(J-1))). With r = I this reproduces the original IVW.

Data retrieval (run once):
  R9=https://storage.googleapis.com/finngen-public-data-r9/summary_stats/finngen_R9_C3_BRONCHUS_LUNG_EXALLC.gz
  R13=https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_C3_BRONCHUS_LUNG_WIDE.gz
  for p in 32187804 31636578 31130357 32715035; do tabix $R9 6:$p-$p; done   (header via tabix -H)  > r9.txt
  V=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ALL.chr6.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz
  bcftools view -S eur.txt -r 6:32187804,6:31636578,6:31130357,6:32715035 $V | grep -v '^##' > geno.vcf
Usage: python3 -I ager_ld_aware_mr.py <dir_with_r9_r13_geno>
"""
import sys, os
import numpy as np, pandas as pd
from scipy import stats

d = sys.argv[1]
POS = [32187804, 31636578, 31130357, 32715035]          # GRCh38; UKB-PPP IDs 6:32155581:A:G, 6:31604355:C:A, 6:31098134:A:T, 6:32682812:C:A
ALT = {32187804: 'G', 31636578: 'A', 31130357: 'T', 32715035: 'A'}
BX = np.array([-0.170, -0.248, -0.128, -0.137])          # UKB-PPP beta for the ALT (second) allele

L = [l.rstrip('\n').split('\t') for l in open(os.path.join(d, 'geno.vcf'))]
G = {int(r[1]): np.array([sum(int(a) for a in g.split(':')[0].replace('|', '/').split('/')) for g in r[9:]]) for r in L[1:]}
for r in L[1:]:
    assert r[4] == ALT[int(r[1])], 'allele mismatch in 1000G'
R = np.corrcoef(np.vstack([G[p] for p in POS]))
print('pairwise r2 range', round(np.min(R[np.triu_indices(4, 1)] ** 2), 3), '-', round(np.max(R[np.triu_indices(4, 1)] ** 2), 3))
rows = []
for rel, f in [('R9', 'r9.txt'), ('R13', 'r13.txt')]:
    t = pd.read_csv(os.path.join(d, f), sep='\t').set_index('pos').loc[POS]
    assert list(t.alt) == [ALT[p] for p in POS], 'allele mismatch in FinnGen'
    by, sy = t.beta.values, t.sebeta.values
    w = (BX / sy) ** 2; b0 = np.sum(w * by / BX) / np.sum(w); s0 = np.sqrt(1 / np.sum(w))
    Oi = np.linalg.inv(np.outer(sy, sy) * R)
    b = (BX @ Oi @ by) / (BX @ Oi @ BX); s = np.sqrt(1 / (BX @ Oi @ BX))
    res = by - b * BX; Q = res @ Oi @ res; sre = s * np.sqrt(max(1, Q / (len(BX) - 1)))
    for m, bb, ss in [('IVW, independence (reproduces primary)', b0, s0), ('IVW, LD-adjusted fixed', b, s), ('IVW, LD-adjusted random', b, sre)]:
        rows.append(dict(release=rel, method=m, beta=bb, se=ss, p=2 * stats.norm.sf(abs(bb / ss)), OR=np.exp(bb),
                         lo=np.exp(bb - 1.96 * ss), hi=np.exp(bb + 1.96 * ss)))
    rows.append(dict(release=rel, method='Cochran Q (LD-adjusted)', beta=Q, p=stats.chi2.sf(Q, len(BX) - 1)))
out = pd.DataFrame(rows); print(out.round(4).to_string(index=False))
out.to_csv(os.path.join(d, 'ager_ld_aware_mr.csv'), index=False)
