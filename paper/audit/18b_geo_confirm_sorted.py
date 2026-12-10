"""(2026-11-13: same grading for pairs first flagged on the completed sample; flagged list confirm_pairs_sorted.tsv.) Donor-identity audit, GEO-wide: grade flagged pairs on disjoint reads (local; rule in notes/donoraudit_2026-11-09_confirm_plan.md, fixed
before results). Input: 06_compare_full.py outputs on the confirmation fingerprints (spots 1,000,001-6,000,000), the flagged pairs
(confirm_pairs.tsv, first-pass calls) and the 12 same-person controls (confirm_controls.tsv).
Usage: 18_geo_confirm.py <prefix of 06 outputs on confirmation fingerprints> <out prefix>"""
import sys
import numpy as np, pandas as pd
PRE, OUT = sys.argv[1:3]
D = pd.read_csv(f"{PRE}.pairs.tsv", sep="\t")
A = np.load(f"{PRE}.allpairs_rate.npy"); G = list(pd.read_csv(f"{PRE}.samples.tsv", sep="\t").gsm)
key = lambda a, b: tuple(sorted((a, b)))
deep = {key(a, b): r for a, b, r in zip(D.gsm_a, D.gsm_b, D.to_dict("records"))}
F = pd.read_csv("raw/audit/geo/confirm_pairs_sorted.tsv", sep="\t").assign(role="flagged")
K = pd.read_csv("raw/audit/geo/confirm_controls.tsv", sep="\t").assign(role="control (stated same, same at 1M)")
rows = []
for r in pd.concat([F, K]).to_dict("records"):
    d = deep.get(key(r["gsm_a"], r["gsm_b"]))
    first = r["identity"]; want = "same" if first.startswith("same") else first
    if d is None: g, dn, di, ds, do, dm = "unresolved (not fingerprinted)", "", "", 0, 0, ""
    else:
        di = d["identity"]; dn = d["nuclear"]; ds = d["nuc_sites"]; do = d["opposite_hom"]; dm = d["mt"]
        call = "same" if di.startswith("same") else di
        g = ("confirmed, nuclear" if call == want and dn == want else "confirmed" if call == want
             else "not confirmed" if call in ("same", "different") else "unresolved")
    rows.append(dict(role=r["role"], gse=r["gse_a"], gsm_a=r["gsm_a"], gsm_b=r["gsm_b"], finding=r.get("finding", ""), first_identity=first,
                     first_sites=r["nuc_sites"], first_rate=r["opp_rate"], deep_identity=di, deep_nuclear=dn, deep_sites=ds, deep_opposite=do,
                     deep_rate=round(do / ds, 4) if ds else np.nan, deep_mt=dm, grade=g))
T = pd.DataFrame(rows); T.to_csv(f"{OUT}.pairs.tsv", sep="\t", index=False)
S = (T[T.role == "flagged"].groupby("gse").agg(pairs=("grade", "size"), confirmed=("grade", lambda x: x.str.startswith("confirmed").sum()),
                                                nuclear=("grade", lambda x: (x == "confirmed, nuclear").sum()),
                                                not_confirmed=("grade", lambda x: (x == "not confirmed").sum())))
S["series_confirmed"] = S.confirmed > 0; S.to_csv(f"{OUT}.series.tsv", sep="\t")
print(T.groupby(["role", "grade"]).size().to_string()); print(S.to_string())
print(T[T.role != "flagged"][["gse", "deep_identity", "deep_sites", "deep_rate", "grade"]].to_string(index=False))
