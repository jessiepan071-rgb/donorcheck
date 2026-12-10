"""Donor-identity audit, GEO-wide case GSE182694 (local): the library deposited as MDA-MB-361 (GSM5534773) is genetically identical to
MDA-MB-231 libraries of an independent submission (GSE253036; 0 opposite homozygotes at ~1,200 sites each, 21 libraries). Independent
check from the authors' own processed counts: pseudobulk CPM of luminal / HER2 / mesenchymal markers in six lines of the series.
MDA-MB-361 is ER+ and ERBB2-amplified (luminal B); MDA-MB-231 is ER-negative, E-cadherin-negative, vimentin-high (claudin-low).
Input: GEO sample supplementary features/matrix files (downloaded with ncurl into the directory given). Output raw/audit/geo/case_gse182694_markers.tsv."""
import sys
import numpy as np, pandas as pd, scipy.io
D = sys.argv[1]
GENES = ["ESR1", "PGR", "GATA3", "FOXA1", "TFF1", "ERBB2", "KRT8", "KRT18", "KRT19", "EPCAM", "CDH1", "CLDN4", "VIM", "CD44", "KRT5"]
LINES = {"GSM5534773": "MDA-MB-361 (as deposited)", "GSM5534772": "MDA-MB-231", "GSM5534774": "MDA-MB-436", "GSM5534768": "HCC1954",
         "GSM5534769": "MCF7", "GSM5534779": "SK-BR-3"}
out = {}
for g, n in LINES.items():
    F = pd.read_csv(f"{D}/{g}_features.tsv.gz", sep="\t", header=None); M = scipy.io.mmread(f"{D}/{g}_matrix.mtx.gz").tocsr()
    s = pd.Series(np.asarray(M.sum(1)).ravel() / M.sum() * 1e6, index=F[1]); out[n] = s[~s.index.duplicated()].reindex(GENES)
T = pd.DataFrame(out).round(1); T.index.name = "gene"; T.to_csv("raw/audit/geo/case_gse182694_markers.tsv", sep="\t"); print(T.round(0).to_string())
