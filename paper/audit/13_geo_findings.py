"""Donor-identity audit, GEO-wide extension: series-level findings and weighted estimates (local).
Usage: 13_geo_findings.py <prefix of 06_compare_full.py outputs> <claims.tsv> <out prefix>
Applies the plan fixed on 2026-11-07 (notes/donoraudit_2026-11-04.md, 'GEO-wide extension'), with no change to thresholds or definitions:
- exclusions: series GSE227872 (mouse experiment listed as human); samples with sample_type xenograft_or_mixed_species; pairs where either
  sample is a stated pool.
- finding definitions as in 07_findings.py: within a series, both samples carry a stated claim (explicit, label or design) and identity is the
  opposite of the claim. Evaluable series = >= 1 resolved stated pair (identity same or different).
- primary endpoint: weighted share of evaluable series with >= 1 identity discrepancy, overall and by the series' majority sample type.
  Weight = frame series in that publication year / series drawn that year; 95% CI = Wilson interval at the Kish effective sample size.
- secondary: weighted logistic regression of discrepancy on year (robust SE); per-sample sex conflict rate among samples with a stated sex
  and a clear call (07 thresholds); weighted share of series with an undeclared mixed library; cross-series same-person pairs.
"""
import sys
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy.stats import norm
PRE, CL, OUT = sys.argv[1:4]
P = pd.read_csv(f"{PRE}.pairs.tsv", sep="\t"); S = pd.read_csv(f"{PRE}.samples.tsv", sep="\t"); C = pd.read_csv(CL, sep="\t").set_index("gsm")
FR = pd.read_csv("raw/audit/geo/frame.tsv", sep="\t"); DR = pd.read_csv("raw/audit/geo/sample.tsv", sep="\t")
EXCL_SERIES = {"GSE227872"}
W = (FR.groupby("year").size() / DR.groupby("year").size()).rename("w")
year = DR.set_index("gse").year

S["sample_type"] = S.gsm.map(C.sample_type); S["claim_pool"] = S.gsm.map(C.claim_pool).fillna(False).astype(bool)
S["claim_sex"] = S.gsm.map(C.claim_sex); S["title"] = S.gsm.map(C.title)
S["excluded"] = np.select([S.gse.isin(EXCL_SERIES), S.sample_type == "xenograft_or_mixed_species"], ["mouse series", "xenograft or mixed species"], "")
keep_s = set(S.gsm[S.excluded == ""]); pool = set(S.gsm[S.claim_pool])
for c in "ab": P["basis_" + c] = P["gsm_" + c].map(C.claim_basis); P["type_" + c] = P["gsm_" + c].map(C.sample_type)
P["excluded"] = ~(P.gsm_a.isin(keep_s) & P.gsm_b.isin(keep_s)) | P.gsm_a.isin(pool) | P.gsm_b.isin(pool)
stated = (P.basis_a != "unstated") & (P.basis_b != "unstated") & P.basis_a.notna() & P.basis_b.notna()
within = P.claimed != "other series"; ok = ~P.excluded
P["finding"] = ""
P.loc[ok & within & stated & (P.claimed == "different") & (P.identity == "same"), "finding"] = "stated different, same person"
P.loc[ok & within & stated & (P.claimed == "same") & (P.identity == "different"), "finding"] = "stated same, different people"
P.loc[ok & within & ~stated & (P.identity == "same"), "finding"] = "unstated, same person"
P.loc[ok & ~within & (P.identity == "same"), "finding"] = "same person in two series"
# cross-series pairs: a named cell line seen in two submissions is expected; tissue from one person in two series is a reuse question
name = lambda g: str(C.claim_donor.get(g, "")).split(":", 1)[-1].strip().lower()
P["cross_kind"] = ""
x = P.finding == "same person in two series"
P.loc[x, "cross_kind"] = [("same named cell line" if ta == tb == "cell_line" and name(a) == name(b)
                           else "cell lines, different names" if ta == tb == "cell_line" else "involves non-cell-line samples")
                          for a, b, ta, tb in zip(P.gsm_a[x], P.gsm_b[x], P.type_a[x], P.type_b[x])]

male = (S.y_frac >= 0.25) & (S.xist <= 10); female = (S.y_frac <= 0.03) & (S.xist >= 20)
S["sex_evaluable"] = (S.excluded == "") & S.claim_sex.isin(["M", "F"]) & (male | female)
S["sex_conflict"] = S.sex_evaluable & (((S.claim_sex == "F") & male) | ((S.claim_sex == "M") & female))
S["undeclared_mix"] = (S.excluded == "") & (S.library == "mixed") & ~S.claim_pool

ev_pair = P[ok & within & stated & P.identity.isin(["same", "different"])].groupby("gse_a").size()
F = P[P.finding != ""]; rows = []
for g, s in S.groupby("gse"):
    f = F[(F.gse_a == g) | (F.gse_b == g)]; k = s[s.excluded == ""]
    tp = k.sample_type.value_counts()
    rows.append(dict(gse=g, year=int(year.get(g, 0)), samples=len(s), analysed=len(k), stratum=tp.index[0] if len(tp) else "excluded",
                     resolved_stated_pairs=int(ev_pair.get(g, 0)), sex_evaluable=int(k.sex_evaluable.sum()),
                     stated_diff_same=int((f.finding == "stated different, same person").sum()),
                     stated_same_diff=int((f.finding == "stated same, different people").sum()),
                     unstated_same=int((f.finding == "unstated, same person").sum()), cross_series=int((f.finding == "same person in two series").sum()),
                     sex_conflicts=int(k.sex_conflict.sum()), undeclared_mixed=int(k.undeclared_mix.sum()), excluded_series=g in EXCL_SERIES))
R = pd.DataFrame(rows); R["w"] = R.year.map(W)
R["evaluable"] = (R.resolved_stated_pairs > 0) & ~R.excluded_series
R["identity_discrepancy"] = (R.stated_diff_same + R.stated_same_diff) > 0
R["mixed_series"] = R.undeclared_mixed > 0


def wprop(y, w):
    y, w = np.asarray(y, float), np.asarray(w, float)
    if len(y) == 0: return dict(n=0, events=0, p=np.nan, lo=np.nan, hi=np.nan, n_eff=np.nan)
    p = (w * y).sum() / w.sum(); n = w.sum() ** 2 / (w ** 2).sum(); z = norm.ppf(0.975)
    c = (p + z * z / (2 * n)) / (1 + z * z / n); h = z / (1 + z * z / n) * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return dict(n=len(y), events=int(y.sum()), p=p, lo=c - h, hi=c + h, n_eff=n)


E = R[R.evaluable]; est = []
est.append(dict(endpoint="identity discrepancy", stratum="all", **wprop(E.identity_discrepancy, E.w)))
for t in ["primary_tissue", "primary_culture", "organoid", "cell_line", "other"]:
    e = E[E.stratum == t]; est.append(dict(endpoint="identity discrepancy", stratum=t, **wprop(e.identity_discrepancy, e.w)))
A = R[~R.excluded_series & (R.analysed > 0)]
est.append(dict(endpoint="undeclared mixed library (series)", stratum="all", **wprop(A.mixed_series, A.w)))
for t in ["primary_tissue", "primary_culture", "organoid", "cell_line"]:
    a = A[A.stratum == t]; est.append(dict(endpoint="undeclared mixed library (series)", stratum=t, **wprop(a.mixed_series, a.w)))
se = S[S.sex_evaluable]; sw = se.gse.map(R.set_index("gse").w)
est.append(dict(endpoint="sex conflict (sample)", stratum="all", **wprop(se.sex_conflict, sw)))
X = sm.add_constant(E.year - 2022); m = sm.GLM(E.identity_discrepancy.astype(float), X, family=sm.families.Binomial(),
                                               var_weights=E.w / E.w.mean()).fit(cov_type="HC0")
b, s_ = m.params.iloc[1], m.bse.iloc[1]
est.append(dict(endpoint="identity discrepancy: odds ratio per year", stratum="all", n=len(E), events=int(E.identity_discrepancy.sum()),
                p=np.exp(b), lo=np.exp(b - 1.96 * s_), hi=np.exp(b + 1.96 * s_), n_eff=m.pvalues.iloc[1]))
EST = pd.DataFrame(est)
P.to_csv(f"{OUT}.pairs.tsv", sep="\t", index=False); S.to_csv(f"{OUT}.samples.tsv", sep="\t", index=False)
R.to_csv(f"{OUT}.series.tsv", sep="\t", index=False); EST.to_csv(f"{OUT}.estimates.tsv", sep="\t", index=False)
print(len(R), "series;", int(A.shape[0]), "analysed;", len(E), "evaluable;", int(E.identity_discrepancy.sum()), "with identity discrepancy")
print(EST.round(4).to_string(index=False), "\n(last row: n_eff column holds the Wald P for year)")
print(F.groupby(["finding", "cross_kind"]).size().to_string())
print(R[R.identity_discrepancy | (R.cross_series > 0) | R.mixed_series | (R.sex_conflicts > 0)].drop(columns=["w"]).to_string(index=False))
