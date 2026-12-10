"""Cell-line authentication against CCLE (local; plan notes/donoraudit_2026-11-10_cellline_auth_plan.md with amendments 1-2, fixed before results).
Usage: 20_cellline_auth.py <CCLE npz dir> <out prefix>
Query: GEO cell_line samples, first-pass fingerprints (raw/audit/geo/fp), replaced by the confirmation fingerprint where one exists (fpconf).
Pair statistic as in 06_compare_full.py: sites = panel sites with depth >= 8 in both and alt AF >= 0.3 in either; opposite homozygote = one
AF <= 0.05, the other >= 0.95; rate = opposite / sites; a pair needs >= 300 sites.
Per query sample (names from 19_cellline_map.py):
- matches named line: rate to the named CCLE line < 0.5%, or to a CCLE line of the same individual (Cellosaurus OI / HI group);
- not the named line: rate >= 1% to the named line and to every same-individual CCLE line; then 'identified as X' if another CCLE line is < 0.5%,
  else 'no CCLE match';
- inconclusive: otherwise (0.5-1%, or < 300 sites).
Primary endpoint: share of authenticable samples (named line in CCLE, >= 300 sites to it) that are not the named line, per sample (unweighted)
and per series (>= 1 such sample; GEO weights and Wilson interval at Kish n_eff as in 13_geo_findings.py).
Calibration: CCLE x CCLE rates, distinct individuals vs same-individual pairs."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm
CD, OUT = Path(sys.argv[1]), sys.argv[2]
QM = pd.read_csv("raw/audit/ccle/query_map.tsv", sep="\t", dtype=str).fillna("")
CM = pd.read_csv("raw/audit/ccle/ccle_map.tsv", sep="\t", dtype=str).fillna("")
SER = pd.read_csv("raw/audit/geo/geo2.series.tsv", sep="\t").set_index("gse")
LIB = pd.read_csv("raw/audit/geo/geo2.samples.tsv", sep="\t").set_index("gsm").library
NP = sum(1 for _ in open("raw/audit/ccle/in/panel.tsv"))


def load(p):
    z = np.load(p); r = np.zeros(NP, np.int32); a = np.zeros(NP, np.int32)
    r[z["nuc_idx"]] = z["nuc_ref"]; a[z["nuc_idx"]] = z["nuc_alt"]; return r, a


def mats(paths):
    R = np.zeros((len(paths), NP), np.int32); A = np.zeros_like(R)
    for k, p in enumerate(paths): R[k], A[k] = load(p)
    dp = R + A; af = A / np.maximum(dp, 1); cv = dp >= 8
    return dict(V=(cv & (af >= 0.3)).astype(np.float32), C=cv.astype(np.float32),
                H0=(cv & (af <= 0.05)).astype(np.float32), H1=(cv & (af >= 0.95)).astype(np.float32), dp8=cv.sum(1))


def compare(X, Y):
    opp = X["H0"] @ Y["H1"].T + X["H1"] @ Y["H0"].T
    sites = X["C"] @ Y["V"].T + X["V"] @ Y["C"].T - X["V"] @ Y["V"].T
    return sites, opp


qp = []
for g in QM.gsm:
    c, f = Path(f"raw/audit/geo/fpconf/{g}.npz"), Path(f"raw/audit/geo/fp/{g}.npz")
    qp.append(c if c.exists() else f if f.exists() else None)
QM["fingerprint"] = ["confirmation" if p and "fpconf" in str(p) else "first pass" if p else "none" for p in qp]
QM = QM[[p is not None for p in qp]].reset_index(drop=True); qp = [p for p in qp if p is not None]
CC = CM[[(CD / f"{c}.npz").exists() for c in CM.ccle]].reset_index(drop=True)
Q, R = mats(qp), mats([CD / f"{c}.npz" for c in CC.ccle])
S, O = compare(Q, R); RATE = np.where(S >= 300, O / np.maximum(S, 1), np.nan)
grp = dict(zip(CC.ccle, CC.donor_group)); cix = {c: k for k, c in enumerate(CC.ccle)}
print(len(QM), "query samples with a fingerprint;", len(CC), "CCLE lines fingerprinted; median CCLE panel sites >= 8x:", int(np.median(R["dp8"])))

rows = []
for i, q in QM.iterrows():
    named = q.ccle_ref; ng = grp.get(named, "") if named else ""
    same_ind = [k for k, c in enumerate(CC.ccle) if c == named or (ng and grp[c] == ng)]
    r = RATE[i]; s = S[i]; order = np.argsort(np.where(np.isnan(r), 9, r))
    best = order[0] if np.isfinite(r[order[0]]) else None
    others = [k for k in order if k not in same_ind and np.isfinite(r[k])]
    d = dict(gse=q.gse, gsm=q.gsm, claim_name=q.claim_name, ccle_ref=named, route=q.route, fingerprint=q.fingerprint, library=LIB.get(q.gsm, ""),
             query_dp8=int(Q["dp8"][i]), best_ccle=CC.ccle[best] if best is not None else "", best_rate=float(r[best]) if best is not None else np.nan,
             best_sites=int(s[best]) if best is not None else 0, lines_below_05=int(np.nansum(r < 0.005)),
             other_best=CC.ccle[others[0]] if others else "", other_rate=float(r[others[0]]) if others else np.nan)
    if named and named in cix:
        k = cix[named]; d.update(named_sites=int(s[k]), named_rate=float(r[k]) if np.isfinite(r[k]) else np.nan)
        sr = [r[k2] for k2 in same_ind if np.isfinite(r[k2])]
        if not np.isfinite(r[k]): call = "inconclusive (sites)"
        elif min(sr) < 0.005: call = "matches named line"
        elif min(sr) >= 0.01: call = "not the named line: identified as " + CC.ccle[others[0]] if others and r[others[0]] < 0.005 else "not the named line: no CCLE match"
        else: call = "inconclusive (rate)"
    else:
        d.update(named_sites=0, named_rate=np.nan)
        call = (("not authenticable: " + q.route.split(":")[0].split(";")[-1].strip()) if not named else "named line not yet fingerprinted") + (
            f"; matches {CC.ccle[best]}" if best is not None and r[best] < 0.005 else "")
    d["call"] = call; rows.append(d)
T = pd.DataFrame(rows); T.to_csv(f"{OUT}.samples.tsv", sep="\t", index=False)


def wprop(y, w):
    y, w = np.asarray(y, float), np.asarray(w, float)
    if len(y) == 0: return dict(n=0, events=0, p=np.nan, lo=np.nan, hi=np.nan, n_eff=np.nan)
    p = (w * y).sum() / w.sum(); n = w.sum() ** 2 / (w ** 2).sum(); z = norm.ppf(0.975)
    c = (p + z * z / (2 * n)) / (1 + z * z / n); h = z / (1 + z * z / n) * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return dict(n=len(y), events=int(y.sum()), p=p, lo=c - h, hi=c + h, n_eff=n)


A = T[(T.ccle_ref != "") & (T.named_sites >= 300)].copy(); A["not_named"] = A.call.str.startswith("not the named line")
est = [dict(endpoint="not the named line (sample, unweighted)", **wprop(A.not_named, np.ones(len(A))))]
Sr = A.groupby("gse").agg(samples=("gsm", "size"), not_named=("not_named", "sum")); Sr["any"] = Sr.not_named > 0; Sr["w"] = SER.w.reindex(Sr.index)
est.append(dict(endpoint="series with >= 1 sample not the named line (GEO-weighted)", **wprop(Sr["any"], Sr.w)))
E = pd.DataFrame(est); E.to_csv(f"{OUT}.estimates.tsv", sep="\t", index=False); Sr.to_csv(f"{OUT}.series.tsv", sep="\t")

# calibration: CCLE x CCLE
s2, o2 = compare(R, R); iu = np.triu_indices(len(CC), 1); n2, k2 = s2[iu], o2[iu]; r2 = np.where(n2 >= 300, k2 / np.maximum(n2, 1), np.nan)
g = CC.donor_group.to_numpy(); sameg = (g[iu[0]] == g[iu[1]]) & (g[iu[0]] != "")
K = pd.DataFrame(dict(a=CC.ccle.to_numpy()[iu[0]], b=CC.ccle.to_numpy()[iu[1]], sites=n2.astype(int), opposite=k2.astype(int), rate=r2, same_individual=sameg))
K.to_csv(f"{OUT}.ccle_pairs.tsv", sep="\t", index=False)
print(E.round(4).to_string(index=False)); print(T.call.str.split(":").str[0].value_counts().to_string())
d_ = K[~K.same_individual & K.rate.notna()].rate
print("CCLE distinct-individual pairs:", len(d_), "rate quantiles 0/0.1%/1%/50%:", np.round(np.quantile(d_, [0, 0.001, 0.01, 0.5]), 4) if len(d_) else "-",
      "below 0.5%:", int((d_ < 0.005).sum()))
print("CCLE same-individual pairs:\n", K[K.same_individual].to_string(index=False))
# amendment 3 calibration: CCLE runs are sliced at run-relative positions, so two CCLE runs share few sites (median ~170); the distinct-individual
# distribution is instead taken from query samples that match their named line, against every CCLE line of another individual.
mi = T.index[T.call == "matches named line"]; nul = []
for i in mi:
    ng = grp.get(T.ccle_ref[i], "")
    for k, c in enumerate(CC.ccle):
        if c != T.ccle_ref[i] and not (ng and grp[c] == ng) and np.isfinite(RATE[i, k]):
            nul.append(dict(gsm=T.gsm[i], named=T.ccle_ref[i], other=c, sites=int(S[i, k]), rate=float(RATE[i, k])))
N = pd.DataFrame(nul); N.to_csv(f"{OUT}.null_pairs.tsv", sep="\t", index=False)
if len(N): print("query (matched) x other-individual CCLE pairs:", len(N), "from", N.gsm.nunique(), "samples; rate quantiles 0/0.1%/1%/50%:",
                 np.round(np.quantile(N.rate, [0, 0.001, 0.01, 0.5]), 4), "below 0.5%:", int((N.rate < 0.005).sum()), "below 1%:", int((N.rate < 0.01).sum()))
