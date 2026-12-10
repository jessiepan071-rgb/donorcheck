"""Donor-identity audit, step 4: nuclear genotype agreement for flagged pairs and controls (exploration; local).
Usage: 04_nuclear.py <nuclear_ad.tsv.gz from fp_nuclear.py> <claims.tsv> <out.tsv>
Per pair, sites where both samples have >= 8 reads and either has alt AF >= 0.3; opposite homozygotes (one AF <= 0.05, the other >= 0.95)
cannot occur within one person except through errors, so their share separates same person (~0) from different people."""
import sys, itertools, gzip
import numpy as np, pandas as pd
F, CL, OUT = sys.argv[1:4]
with gzip.open(F, "rt") as f: hdr = f.readline().lstrip("# ").rstrip("\n").split("\t")
X = pd.read_csv(F, sep="\t", comment="#", header=None, dtype=str)
names = [h.split("]")[-1].split(":")[0] for h in hdr[4:]]
X = X[~X[0].isin(["chrM", "chrX", "chrY"])]
ad = np.array([[list(map(int, (v if v != "." else "0,0").split(","))) for v in X[c]] for c in range(4, 4 + len(names))], dtype=float)  # samples x sites x 2
dp = ad.sum(2); af = ad[..., 1] / np.maximum(dp, 1)
C = pd.read_csv(CL, sep="\t").set_index("gsm"); rows = []
for i, j in itertools.combinations(range(len(names)), 2):
    b = (dp[i] >= 8) & (dp[j] >= 8) & ((af[i] >= 0.3) | (af[j] >= 0.3)); n = int(b.sum())
    opp = int((b & (((af[i] <= 0.05) & (af[j] >= 0.95)) | ((af[j] <= 0.05) & (af[i] >= 0.95)))).sum())
    a, c = names[i], names[j]
    rows.append(dict(gsm_a=a, gse_a=C.gse.get(a), gsm_b=c, gse_b=C.gse.get(c), sites=n, opposite_hom=opp, opp_rate=round(opp / max(n, 1), 4),
                     claimed=("same" if C.claim_donor.get(a) == C.claim_donor.get(c) else "different") if C.gse.get(a) == C.gse.get(c) else "other series"))
R = pd.DataFrame(rows); R.to_csv(OUT, sep="\t", index=False)
print(len(X), "sites;", len(names), "samples"); print(R.groupby("claimed").opp_rate.describe().round(4).to_string())
