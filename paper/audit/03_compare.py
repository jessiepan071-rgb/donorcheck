"""Donor-identity audit, step 3: compare mtDNA fingerprints with the donor structure each series states (exploration; local).
Usage: 03_compare.py <fingerprint dir with <gsm>.npz> <claims.tsv> <out prefix> [sex_counts.tsv]
Polymorphic positions: any sample has a non-reference allele at AF >= 0.9 with >= 20 molecules (artefact windows excluded).
Per sample a site is called when depth >= 10 and the major allele has AF >= 0.9. Pairs: compared = sites called in both;
informative = compared sites where either sample departs from the pilot-majority allele; same person = 0 discordant with >= 8
informative; different = >= 2 discordant; samples with < 100 called sites are 'low coverage'.
Mixture: for each other pilot sample j, the AF of j's alleles in sample i at >= 5 sites (depth >= 50) where their calls differ; flagged when
the median share is >= 1% and >= 80% of those sites carry j's allele (a second person's mtDNA, not one or two heteroplasmies)."""
import sys, itertools
import numpy as np, pandas as pd
D, CL, OUT = sys.argv[1:4]; SEX = sys.argv[4] if len(sys.argv) > 4 else None
ART = set(range(302, 317)) | set(range(513, 526)) | set(range(3105, 3110)) | set(range(16182, 16195)) | {2617}
ref = open(f"{D}/../in/fp_mini.fa").read().split(">")[1].split("\n", 1)[1].split("\n")[0].upper()
REFI = np.array(["ACGT".find(c) for c in ref])
C = pd.read_csv(CL, sep="\t").fillna("")
mt, keep = {}, []
for g in C.gsm:
    try: z = np.load(f"{D}/{g}.npz"); mt[g] = z["mt"].astype(float); keep.append(g)
    except FileNotFoundError: pass
C = C[C.gsm.isin(keep)].reset_index(drop=True); G = list(C.gsm)
A = np.stack([mt[g] for g in G]); dp = A.sum(2); af = A / np.maximum(dp, 1)[..., None]
maj = af.argmax(2); majaf = af.max(2)
mask = np.ones(16569, bool); mask[[p - 1 for p in ART]] = False; mask &= REFI >= 0
hom = (dp >= 20) & (majaf >= 0.9)
poly = mask & ((hom & (maj != REFI[None, :])).any(0))
P = np.where(poly)[0]; print(len(G), "samples;", len(P), "polymorphic positions")
call = np.where((dp[:, P] >= 10) & (majaf[:, P] >= 0.9), maj[:, P], -1)
# pilot-majority allele per position: sharing it says little, so pairs are judged on sites where either sample departs from it
common = np.array([np.bincount(c[c >= 0], minlength=4).argmax() if (c >= 0).any() else -1 for c in call.T])
# alleles seen homoplasmic anywhere in the pilot, per polymorphic position
seen = [set(maj[hom[:, p], p]) for p in P]
MINCALL = 100
S = C.copy(); S["mean_depth"] = dp.mean(1).round(1); S["sites_called"] = (call >= 0).sum(1)
# mixture: for each candidate second person j (any other pilot sample with its own haplotype), the share of j's alleles in sample i at
# sites where their calls differ; a real mixture gives one consistent share across all such sites (heteroplasmy hits one or two)
best = []
for i in range(len(G)):
    r = (0, 0.0, "", 0)
    for j in range(len(G)):
        if i == j or S.sites_called[j] < MINCALL: continue
        b = (call[i] >= 0) & (call[j] >= 0) & (call[i] != call[j]) & (dp[i, P] >= 50)
        if b.sum() < 5: continue
        fr = af[i, P[b], call[j][b]]
        if np.median(fr) >= 0.01 and (fr >= 0.005).mean() >= 0.8 and np.median(fr) > r[1]: r = (int(b.sum()), float(np.median(fr)), G[j], float((fr >= 0.005).mean()))
    best.append(r)
S["mix_sites"] = [x[0] for x in best]; S["mix_share"] = [round(x[1], 3) for x in best]; S["mix_source_like"] = [x[2] for x in best]
S["mixed"] = S.mix_sites >= 5
rows = []
for i, j in itertools.combinations(range(len(G)), 2):
    b = (call[i] >= 0) & (call[j] >= 0); n = int(b.sum()); d = int((call[i][b] != call[j][b]).sum())
    inf = int((b & ((call[i] != common) | (call[j] != common))).sum())
    if min(S.sites_called[i], S.sites_called[j]) < MINCALL: obs = "low coverage"
    else: obs = "same" if (inf >= 8 and d == 0) else ("different" if d >= 2 else "unresolved")
    same_series = S.gse[i] == S.gse[j]
    if not same_series and obs != "same": continue                      # across series keep only identical people
    rows.append(dict(gse_a=S.gse[i], gsm_a=G[i], gse_b=S.gse[j], gsm_b=G[j], compared=n, informative=inf, discordant=d, observed=obs,
                     claimed=("same" if S.claim_donor[i] == S.claim_donor[j] else "different") if same_series else "other series"))
Pr = pd.DataFrame(rows)
if SEX:
    X = pd.read_csv(SEX, sep="\t", header=None, names=["gsm", "locus", "n"]).pivot_table(index="gsm", columns="locus", values="n", fill_value=0)
    Y = ["RPS4Y1", "ZFY", "USP9Y", "DDX3Y", "UTY", "KDM5D", "EIF1AY"]; XG = ["RPS4X", "ZFX", "USP9X", "DDX3X", "KDM6A", "KDM5C", "EIF1AX"]
    X["y_reads"] = X.reindex(columns=Y, fill_value=0).sum(1); X["x_reads"] = X.reindex(columns=XG, fill_value=0).sum(1)
    X["xist"] = X.get("XIST", 0); X["y_frac"] = X.y_reads / (X.y_reads + X.x_reads).clip(lower=1)
    S = S.merge(X[["y_reads", "x_reads", "xist", "y_frac"]], left_on="gsm", right_index=True, how="left")
S.to_csv(OUT + ".samples.tsv", sep="\t", index=False); Pr.to_csv(OUT + ".pairs.tsv", sep="\t", index=False)
w = Pr[Pr.claimed != "other series"]
print(pd.crosstab(w.claimed, w.observed))
print("cross-series identical pairs:", (Pr.claimed == "other series").sum()); print("mixed samples:", int(S.mixed.sum()))
