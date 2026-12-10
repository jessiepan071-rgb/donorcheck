"""GSE123604 (CDSeq deconvolution benchmark, PMID 31790389): which cell line is in each library? (post hoc identification, 2026-11-12;
notes/donoraudit_2026-11-10_cellline_auth_plan.md, amendment 4). No new statistic: pair rates exactly as in 20_cellline_auth.py.
Usage: 22_gse123604_identity.py <GEO sample-title table (gsm<TAB>title)> <out prefix>
References: the 40 complete-run CCLE lines (raw/audit/ccle/fpfull) plus NAMALWA and HS343T (raw/audit/ccle/fpfu); hTERT-HME1 has no CCLE run.
Per library: heterozygous fraction, rate and sites to every reference, best line, and the 'call' rule of 20_cellline_auth.py
(< 0.5% matches; >= 1% to all = no match). Mixture libraries are expected to sit between lines and are reported, not called."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
TT, OUT = sys.argv[1:3]
NP = sum(1 for _ in open("raw/audit/ccle/in/panel.tsv"))


def prof(p):
    z = np.load(p); r = np.zeros(NP); a = np.zeros(NP); r[z["nuc_idx"]] = z["nuc_ref"]; a[z["nuc_idx"]] = z["nuc_alt"]
    dp = r + a; return dp >= 8, a / np.maximum(dp, 1)


def rate(x, y):
    (c1, a1), (c2, a2) = x, y; both = c1 & c2
    s = (both & ((a1 >= .3) | (a2 >= .3))).sum(); o = (both & (((a1 <= .05) & (a2 >= .95)) | ((a1 >= .95) & (a2 <= .05)))).sum()
    return int(s), int(o)


T = pd.read_csv(TT, sep="\t", header=None, names=["gsm", "title"])
# the CCLE MDA-MB-361 profile carries a second genotype (amendment 4) and is left out, as in the auth2x sensitivity analysis
R = {p.stem: prof(p) for d in ["raw/audit/ccle/fpfull", "raw/audit/ccle/fpfu"] for p in sorted(Path(d).glob("*.npz")) if p.stem != "MDAMB361_BREAST"}
rows, mat = [], []
for g, t in zip(T.gsm, T.title):
    p = Path(f"raw/audit/geo/fpconf/{g}.npz"); p = p if p.exists() else Path(f"raw/audit/geo/fp/{g}.npz")
    if not p.exists(): continue
    q = prof(p); c, a = q; het = float((c & (a > .1) & (a < .9)).sum() / max((c & (a >= .05)).sum(), 1))
    rr = {}
    for k, ref in R.items():
        s, o = rate(q, ref); rr[k] = o / s if s >= 300 else np.nan
        mat.append(dict(gsm=g, ccle=k, sites=s, opposite=o, rate=rr[k]))
    srt = sorted((v, k) for k, v in rr.items() if np.isfinite(v))
    best, second = srt[0], srt[1]
    call = f"matches {best[1]}" if best[0] < .005 else ("no CCLE match" if best[0] >= .01 else "inconclusive (rate)")
    rows.append(dict(gsm=g, title=t, het_frac=round(het, 3), best=best[1], best_rate=best[0], second=second[1], second_rate=second[0],
                     mcf7=rr.get("MCF7_BREAST"), namalwa=rr.get("NAMALWA_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE"), hs343t=rr.get("HS343T_FIBROBLAST"), call=call))
D = pd.DataFrame(rows); D.to_csv(f"{OUT}.libraries.tsv", sep="\t", index=False); pd.DataFrame(mat).to_csv(f"{OUT}.pairs.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(D.assign(**{c: D[c].map(lambda v: f"{100*v:.2f}%" if pd.notna(v) else "-") for c in ["best_rate", "second_rate", "mcf7", "namalwa", "hs343t"]}).to_string(index=False))
print(D.call.value_counts().to_string())
