"""Cell-line authentication, post hoc sensitivity (2026-11-10, labelled post hoc; after 20_cellline_auth.py results were seen).
Usage: 21_cellline_pooled.py <CCLE npz dir> <out prefix of 20_cellline_auth.py>
Why: at 300-500 shared sites the distinct-individual rates (query samples matching their named line vs other-individual CCLE lines) reach 0.8-1.1%,
so the 1% cut-off does not separate same from different individuals. Libraries of one series that state the same line are pooled (base counts
summed) to raise the number of shared sites; the pooled profile is compared with every fingerprinted CCLE line by the same statistic.
A pool is the named line if the named line is the closest CCLE line and its rate lies below every other-individual rate observed for that pool."""
import sys, importlib.util
from pathlib import Path
import numpy as np, pandas as pd
CD, PRE = Path(sys.argv[1]), sys.argv[2]
T = pd.read_csv(f"{PRE}.samples.tsv", sep="\t", dtype={"ccle_ref": str}).fillna({"ccle_ref": ""})
CM = pd.read_csv("raw/audit/ccle/ccle_map.tsv", sep="\t", dtype=str).fillna("")
NP = sum(1 for _ in open("raw/audit/ccle/in/panel.tsv"))
def load(p):
    z = np.load(p); r = np.zeros(NP, np.int64); a = np.zeros(NP, np.int64); r[z["nuc_idx"]] = z["nuc_ref"]; a[z["nuc_idx"]] = z["nuc_alt"]; return r, a
def prof(R, A):
    dp = R + A; af = A / np.maximum(dp, 1); cv = dp >= 8
    return dict(V=(cv & (af >= 0.3)).astype(np.float32), C=cv.astype(np.float32), H0=(cv & (af <= 0.05)).astype(np.float32), H1=(cv & (af >= 0.95)).astype(np.float32))
CC = CM[[(CD / f"{c}.npz").exists() for c in CM.ccle]].reset_index(drop=True)
RR = np.stack([load(CD / f"{c}.npz")[0] for c in CC.ccle]); RA = np.stack([load(CD / f"{c}.npz")[1] for c in CC.ccle]); Rf = prof(RR, RA)
grp = dict(zip(CC.ccle, CC.donor_group))
B = T[(T.ccle_ref != "") & T.ccle_ref.isin(CC.ccle)]
rows = []
for (gse, ref), g in B.groupby(["gse", "ccle_ref"]):
    r = np.zeros(NP, np.int64); a = np.zeros(NP, np.int64)
    for gsm, fpk in zip(g.gsm, g.fingerprint):
        p = Path(f"raw/audit/geo/{'fpconf' if fpk == 'confirmation' else 'fp'}/{gsm}.npz"); x, y = load(p); r += x; a += y
    q = prof(r[None], a[None])
    opp = (q["H0"] @ Rf["H1"].T + q["H1"] @ Rf["H0"].T)[0]; s = (q["C"] @ Rf["V"].T + q["V"] @ Rf["C"].T - q["V"] @ Rf["V"].T)[0]
    rate = np.where(s >= 300, opp / np.maximum(s, 1), np.nan)
    k = list(CC.ccle).index(ref); ng = grp.get(ref, "")
    oth = [j for j, c in enumerate(CC.ccle) if c != ref and not (ng and grp[c] == ng) and np.isfinite(rate[j])]
    jmin = oth[int(np.argmin(rate[oth]))] if oth else None
    named_best = np.isfinite(rate[k]) and (jmin is None or rate[k] < rate[jmin])
    rows.append(dict(gse=gse, ccle_ref=ref, samples=len(g), per_sample_calls="; ".join(f"{c.split(':')[0]} x{n}" for c, n in g.call.value_counts().items()),
                     pooled_sites=int(s[k]), pooled_rate=float(rate[k]) if np.isfinite(rate[k]) else np.nan,
                     closest_other=CC.ccle[jmin] if jmin is not None else "", closest_other_sites=int(s[jmin]) if jmin is not None else 0,
                     closest_other_rate=float(rate[jmin]) if jmin is not None else np.nan,
                     pooled_call="named line" if named_best else ("too few sites" if not np.isfinite(rate[k]) else "not the named line")))
P = pd.DataFrame(rows); P.to_csv(f"{PRE}.pooled.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(P.to_string(index=False))
