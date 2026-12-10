"""Donor-identity audit, full-run comparison (local): fp_full.py <gsm>.npz -> per-sample sex and coverage, per-pair nuclear and mtDNA agreement.
Usage: 06_compare_full.py <npz dir> <claims.tsv> <out prefix>
Nuclear: panel sites where both samples have >= 8 reads and either alt AF >= 0.3; opposite homozygotes = one AF <= 0.05, the other >= 0.95;
same person = >= 300 sites, rate < 0.5% and < 0.15 x the lower of the two samples' baselines (median rate against all partners), both
baselines >= 2% (pilot: same-person controls 0-0.02%, different people >= 0.96%); a baseline < 2% marks a mixed library (pool, hashtag mix,
contamination), whose pairs are not called; different = rate >= 1% between calibrated single-person libraries.
2026-11-07: "same" also needs the binomial lower tail P(X <= observed | sites, 0.5 x lower baseline) below 0.05 / all screened pairs: with
~860k pairs, 1 opposite homozygote in ~340 sites arose between people whose mtDNA differs at 16 sites. identity combines both layers;
nuclear same with mtDNA different = "conflict".
mtDNA: positions where any sample in the set is homoplasmic non-majority (AF >= 0.9, depth >= 20), excluding the artefact windows of
03_compare.py; a sample calls a position at depth >= 10 and major AF >= 0.9; discordant = both call, different alleles.
Pairs are within series, plus any cross-series pair called the same person (all pairs screened by matrix products). Sex: y_frac = Y/(X+Y) gametolog reads, male >= 0.15, female <= 0.03."""
import sys, itertools
from pathlib import Path
import numpy as np, pandas as pd
D, CL, OUT = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
C = pd.read_csv(CL, sep="\t").set_index("gsm")
F = {p.stem: dict(np.load(p)) for p in sorted(D.glob("*.npz"))}; G = list(F)   # read fully: a lazy NpzFile keeps its file open
NP = max(int(f["nuc_idx"].max()) for f in F.values() if len(f["nuc_idx"])) + 1
ref = np.zeros((len(G), NP), np.int32); alt = np.zeros_like(ref)
for k, g in enumerate(G):
    ref[k, F[g]["nuc_idx"]] = F[g]["nuc_ref"]; alt[k, F[g]["nuc_idx"]] = F[g]["nuc_alt"]
dp = ref + alt; af = (alt / np.maximum(dp, 1)).astype(np.float32); del ref, alt
mt = np.stack([F[g]["mt"] for g in G]).astype(float); md = mt.sum(2); maj = mt.argmax(2); mf = mt.max(2) / np.maximum(md, 1)
ART = np.zeros(16569, bool)
for s, e in [(300, 320), (513, 525), (2610, 2625), (3105, 3110), (8465, 8475), (4925, 4935), (15440, 15450), (16180, 16195)]: ART[s - 1:e] = True
call = (md >= 10) & (mf >= 0.9)
cons = np.array([np.bincount(maj[call[:, p], p], minlength=4).argmax() if call[:, p].any() else -1 for p in range(16569)])
poly = ~ART & (((md >= 20) & (mf >= 0.9) & (maj != cons[None])).any(0))
rows = []
for k, g in enumerate(G):
    sx = dict(zip(F[g]["sex_genes"], F[g]["sex_reads"])); y = sum(v for s, v in sx.items() if s.endswith("Y") or s.endswith("Y1") or s in ("UTY", "ZFY", "KDM5D"))
    x = sum(v for s, v in sx.items() if s not in ("XIST",)) - y
    yf = y / (x + y) if x + y >= 20 else np.nan
    rows.append(dict(gsm=g, gse=C.gse.get(g), claim_donor=C.claim_donor.get(g), claim_sex=C.claim_sex.get(g), run=str(F[g]["run"]), info=str(F[g]["info"]),
                     n_mapped=int(F[g]["n_mapped"]), mt_mean_depth=round(md[k].mean(), 1), mt_called=int((call[k] & poly).sum()),
                     panel_dp8=int((dp[k] >= 8).sum()), x_reads=x, y_reads=y, xist=int(sx.get("XIST", 0)), y_frac=round(yf, 3),
                     obs_sex="male" if yf >= 0.15 else "female" if yf <= 0.03 else "unclear" if yf == yf else "low reads"))
S = pd.DataFrame(rows); S.to_csv(f"{OUT}.samples.tsv", sep="\t", index=False)
# all-pairs nuclear counts as matrix products (float32 indicator matrices, samples x panel sites)
cv = dp >= 8; V = (cv & (af >= 0.3)).astype(np.float32); Cf = cv.astype(np.float32)
H0 = (cv & (af <= 0.05)).astype(np.float32); H1 = (cv & (af >= 0.95)).astype(np.float32)
OPP = H0 @ H1.T; OPP = OPP + OPP.T
SITES = Cf @ V.T; SITES = SITES + SITES.T - V @ V.T
del V, Cf, H0, H1
gse = np.array([C.gse.get(g) for g in G]); iu = np.triu_indices(len(G), 1)
n_all, o_all = SITES[iu], OPP[iu]; r_all = np.where(n_all > 0, o_all / np.maximum(n_all, 1), np.nan)
# per-sample baseline: median rate against every partner with >= 300 sites (>= 10 partners; most partners are other people). A library that is
# not one diploid person (pool, hashtag mix, contamination) shows few clean homozygotes against anyone: baseline < 2% = "mixed library".
cal = n_all >= 300; base = np.full(len(G), np.nan)
for k in range(len(G)):
    m = cal & ((iu[0] == k) | (iu[1] == k))
    if m.sum() >= 10: base[k] = np.median(r_all[m])
bmin = np.fmin(base[iu[0]], base[iu[1]]); mixed = (base[iu[0]] < 0.02) | (base[iu[1]] < 0.02)
from scipy.stats import binom
p_same = np.ones_like(r_all); ok = cal & ~mixed & (bmin >= 0.02)
p_same[ok] = binom.cdf(o_all[ok], n_all[ok], 0.5 * bmin[ok])           # this few opposite homozygotes if the two were different people
same_all = ok & (r_all < 0.005) & (p_same < 0.05 / len(n_all))          # Bonferroni over every screened pair
keep = (gse[iu[0]] == gse[iu[1]]) | same_all
S["base_rate"] = np.round(base, 4); S["library"] = np.where(np.isnan(base), "uncalibrated", np.where(base < 0.02, "mixed", "single"))
S.to_csv(f"{OUT}.samples.tsv", sep="\t", index=False)
pairs = []
for i, j, n, opp, rate, sm, mx, bm, ps in zip(iu[0][keep], iu[1][keep], n_all[keep].astype(int), o_all[keep].astype(int), r_all[keep],
                                              same_all[keep], mixed[keep], bmin[keep], p_same[keep]):
    a, b = G[i], G[j]; same_gse = gse[i] == gse[j]
    nuc = ("same" if sm else "mixed library" if mx else "low sites" if n < 300 else "uncalibrated" if np.isnan(bm)
           else "different" if rate >= 0.01 else "ambiguous")
    q = call[i] & call[j] & poly; inf = q & ((maj[i] != cons) | (maj[j] != cons))
    disc = int((q & (maj[i] != maj[j])).sum())
    mtc = "same" if disc == 0 and inf.sum() >= 8 else "different" if disc >= 2 else "unresolved"
    claimed = ("same" if C.claim_donor.get(a) == C.claim_donor.get(b) else "different") if same_gse else "other series"
    pairs.append(dict(gse_a=gse[i], gsm_a=a, gse_b=gse[j], gsm_b=b, claimed=claimed, nuc_sites=n, opposite_hom=opp, opp_rate=round(float(rate), 4),
                      p_same=float(f"{ps:.2g}"), nuclear=nuc, mt_compared=int(q.sum()), mt_informative=int(inf.sum()), mt_discordant=disc, mt=mtc))
P = pd.DataFrame(pairs)
P["identity"] = np.select([(P.nuclear == "same") & (P.mt == "different"), P.nuclear == "same", (P.nuclear == "different") | (P.mt == "different"),
                           P.mt == "same"], ["conflict", "same", "different", "same (mtDNA only)"], "unresolved")
P.to_csv(f"{OUT}.pairs.tsv", sep="\t", index=False)
np.save(f"{OUT}.allpairs_rate.npy", np.stack([iu[0], iu[1], n_all, o_all]).astype(np.int32))   # every pair, for calibration plots
print(len(G), "samples;", int(poly.sum()), "mt positions;", len(P), "pairs kept of", len(n_all))
print(pd.crosstab(P.claimed, P.identity).to_string()); print(pd.crosstab(P.nuclear, P.mt).to_string())
