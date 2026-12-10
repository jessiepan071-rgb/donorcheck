"""Donor-identity audit, full run: series-level findings (local).
Usage: 07_findings.py <prefix of 06_compare_full.py outputs> <claims.tsv> <out prefix>
A pair contradicts the record when both samples carry a stated claim (basis explicit, label or design) and identity (nuclear and mtDNA
combined) is the opposite of the claim. Pairs where either sample is 'unstated' only describe structure the record left open.
Excluded by reading the records (2026-11-07):
- GSE293514: METTL3 KO / rescue share a line whose parent is not named, so "KO differs from A1" is not stated.
- GSE227733: "derived from DPSC/PDLSC" is read from sample names only, so its pairs are graded 'inferred'.
- Cross-series pairs of the same cell line or clone (H9 in GSE230195/GSE267139; PDL clones in GSE94599/GSE94600) are expected.
Sex: the stated sex is contradicted when the observed call is clear: male y_frac >= 0.25 with XIST <= 10 reads, or female y_frac <= 0.03
with XIST >= 20 reads. Mixed libraries: baseline < 2% (06_compare_full.py) without a stated pool."""
import sys
import pandas as pd
PRE, CL, OUT = sys.argv[1:4]
P = pd.read_csv(f"{PRE}.pairs.tsv", sep="\t"); S = pd.read_csv(f"{PRE}.samples.tsv", sep="\t"); C = pd.read_csv(CL, sep="\t").set_index("gsm")
INFERRED = {"GSE227733"}; NOT_STATED = {"GSE293514"}; EXPECTED_X = {("GSE230195", "GSE267139"), ("GSE94599", "GSE94600")}
for c in "ab": P["basis_" + c] = P["gsm_" + c].map(C.claim_basis)
stated = (P.basis_a != "unstated") & (P.basis_b != "unstated")
within = P.claimed != "other series"
P["finding"] = ""
P.loc[within & stated & (P.claimed == "different") & (P.identity == "same"), "finding"] = "stated different, same person"
P.loc[within & stated & (P.claimed == "same") & (P.identity == "different"), "finding"] = "stated same, different people"
P.loc[within & ~stated & (P.identity == "same"), "finding"] = "unstated, same person"
X = ~within & (P.identity == "same") & ~P.apply(lambda r: (r.gse_a, r.gse_b) in EXPECTED_X, axis=1)
P.loc[X, "finding"] = "same person in two series"
P.loc[P.gse_a.isin(NOT_STATED) & within, "finding"] = ""
P["grade"] = P.finding.ne("").map({True: "confirmed", False: ""})
P.loc[P.gse_a.isin(INFERRED) & P.finding.ne(""), "grade"] = "inferred claim"
P.loc[P.finding.ne("") & (P.nuclear != "same") & (P.identity == "same"), "grade"] = "mtDNA only"

S["claim_sex"] = S.gsm.map(C.claim_sex); S["claim_pool"] = S.gsm.map(C.claim_pool).fillna(False); S["title"] = S.gsm.map(C.title)
male = (S.y_frac >= 0.25) & (S.xist <= 10); female = (S.y_frac <= 0.03) & (S.xist >= 20)
S["sex_conflict"] = ((S.claim_sex == "F") & male) | ((S.claim_sex == "M") & female)
S["sex_evaluable"] = S.claim_sex.isin(["M", "F"]) & (male | female)
S["undeclared_mix"] = (S.library == "mixed") & ~S.claim_pool.astype(bool)

ev_pair = P[within & stated & P.identity.isin(["same", "different"]) & ~P.gse_a.isin(NOT_STATED)].groupby("gse_a").size()
ev_sex = S[S.sex_evaluable].groupby("gse").size()
F = P[P.finding != ""]
rows = []
for g in sorted(set(S.gse)):
    f = F[(F.gse_a == g) | (F.gse_b == g)]
    rows.append(dict(gse=g, samples=int((S.gse == g).sum()), resolved_stated_pairs=int(ev_pair.get(g, 0)), sex_evaluable=int(ev_sex.get(g, 0)),
                     stated_diff_same=int((f.finding == "stated different, same person").sum()),
                     stated_same_diff=int((f.finding == "stated same, different people").sum()),
                     unstated_same=int((f.finding == "unstated, same person").sum()),
                     cross_series=int((f.finding == "same person in two series").sum()),
                     sex_conflicts=int(S[(S.gse == g)].sex_conflict.sum()), undeclared_mixed=int(S[(S.gse == g)].undeclared_mix.sum()),
                     grade=";".join(sorted(set(f.grade))) if len(f) else ""))
R = pd.DataFrame(rows)
R["evaluable"] = (R.resolved_stated_pairs > 0) | (R.sex_evaluable > 0)
R["identity_discrepancy"] = (R.stated_diff_same + R.stated_same_diff) > 0
R["any_discrepancy"] = R.identity_discrepancy | (R.sex_conflicts > 0)
P.to_csv(f"{OUT}.pairs.tsv", sep="\t", index=False); S.to_csv(f"{OUT}.samples.tsv", sep="\t", index=False); R.to_csv(f"{OUT}.series.tsv", sep="\t", index=False)
e = R[R.evaluable]
print(len(R), "series;", len(e), "evaluable;", int(e.identity_discrepancy.sum()), "with identity discrepancy;", int(e.any_discrepancy.sum()),
      "with identity or sex discrepancy;", int((R.undeclared_mixed > 0).sum()), "with undeclared mixed libraries")
print(R[R.any_discrepancy | (R.unstated_same > 0) | (R.cross_series > 0) | (R.undeclared_mixed > 0)].drop(columns=["evaluable"]).to_string(index=False))
