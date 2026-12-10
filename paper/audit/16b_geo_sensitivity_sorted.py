"""Donor-identity audit, GEO-wide: the layers of 16_geo_sensitivity.py recomputed with the genome-ordered uploads added (completion of the
planned sample, 2026-11-13), plus two post hoc layers. Usage: 16b_geo_sensitivity_sorted.py <prefix of 13_geo_findings.py outputs> <out prefix>
Layers, each on top of the previous one (A is the pre-specified definition applied to the completed sample):
A  pre-specified.
B  record corrections (14_claim_review.md, and flagged_claim_review_pairs_sorted.tsv for pairs first flagged after the sorted runs were added)
   and genotype quality control (post hoc, 2026-11-13): a series in which any same-person call joins two libraries with clearly different
   sex (male Y fraction >= 0.25 with <= 10 XIST reads; female <= 0.03 with >= 20) carries an autosomal signal that is not its donors' and is
   removed entirely. Found in GSE197036 only (five stated donors of both sexes share one homozygous genotype distant from every reference).
C  gene-expression libraries only (SRA LibraryStrategy RNA-Seq for both runs).
D  confirmation on disjoint deeper reads (rule fixed 2026-11-09): conf2.series.tsv, and conf_sorted.series.tsv for series flagged after the
   sorted runs were added. Every series still flagged after C must have been through confirmation; the script stops otherwise.
E  consistency reading (post hoc, as in 16_geo_sensitivity.py).
F  linked publications read (post hoc, 2026-11-13): series whose discrepancy the paper explains or leaves ambiguous are not counted
   (donoraudit data/geo_paper_reconcile.tsv, counted_F false and not already removed at E)."""
import sys
import numpy as np, pandas as pd
from scipy.stats import norm
PRE, OUT = sys.argv[1:3]
G = "raw/audit/geo/"
P = pd.read_csv(f"{PRE}.pairs.tsv", sep="\t", low_memory=False); R = pd.read_csv(f"{PRE}.series.tsv", sep="\t").set_index("gse")
S = pd.read_csv(f"{PRE}.samples.tsv", sep="\t").set_index("gsm")
RV = pd.concat([pd.read_csv(G + "flagged_claim_review_pairs.tsv", sep="\t"), pd.read_csv(G + "flagged_claim_review_pairs_sorted.tsv", sep="\t")])
RI = pd.read_csv(G + "runinfo.tsv", sep="\t", dtype=str); FS = pd.read_csv(G + "full_samples.tsv", sep="\t", dtype=str)
strat = FS.merge(RI[["Run", "LibraryStrategy"]], on="Run", how="left").drop_duplicates("gsm").set_index("gsm").LibraryStrategy
key = lambda a, b: tuple(sorted((a, b)))
bad = {key(a, b) for a, b, c in zip(RV.gsm_a, RV.gsm_b, RV.claim_check) if c != "correct"}
P["review_drop"] = [key(a, b) in bad for a, b in zip(P.gsm_a, P.gsm_b)]
P["expr_both"] = P.gsm_a.map(strat).eq("RNA-Seq") & P.gsm_b.map(strat).eq("RNA-Seq")
# genotype QC: same-person calls between libraries of clearly different sex
clear = lambda g: "M" if (S.y_frac.get(g, 0) >= 0.25 and S.xist.get(g, 99) <= 10) else ("F" if (S.y_frac.get(g, 1) <= 0.03 and S.xist.get(g, 0) >= 20) else None)
sx = P[P.identity == "same"]
QC = sorted({r.gse_a for r in sx.itertuples() if clear(r.gsm_a) and clear(r.gsm_b) and clear(r.gsm_a) != clear(r.gsm_b)})
print("genotype QC: series removed from layer B on:", QC)
stated = P.basis_a.notna() & P.basis_b.notna() & (P.basis_a != "unstated") & (P.basis_b != "unstated")
base = ~P.excluded & (P.claimed != "other series") & stated & P.identity.isin(["same", "different"]) & ~P.gse_a.isin(R.index[R.excluded_series])
disc = P.finding.isin(["stated different, same person", "stated same, different people"])
CF = pd.concat([pd.read_csv(G + "conf2.series.tsv", sep="\t"), pd.read_csv(G + "conf_sorted.series.tsv", sep="\t")]).drop_duplicates("gse", keep="last").set_index("gse")
unconf = set(CF.index[~CF.series_confirmed]); weak = {"GSE118127", "GSE267108"}
RC = pd.read_csv("/Volumes/ResearchData/Claude/donoraudit/data/geo_paper_reconcile.tsv", sep="\t")
paper_out = set(RC.gse[~RC.counted_F]) - weak


def wprop(y, w):
    y, w = np.asarray(y, float), np.asarray(w, float); p = (w * y).sum() / w.sum(); n = w.sum() ** 2 / (w ** 2).sum(); z = norm.ppf(0.975)
    c = (p + z * z / (2 * n)) / (1 + z * z / n); h = z / (1 + z * z / n) * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return dict(series=len(y), with_discrepancy=int(y.sum()), share=p, lo=c - h, hi=c + h)


mB = base & ~P.review_drop & ~P.gse_a.isin(QC); mC = mB & P.expr_both
flagged_C = set(P[mC & disc].gse_a)
missing = flagged_C - set(CF.index)
if missing: sys.exit(f"series flagged after C without confirmation: {sorted(missing)}")
rows, per = [], {}
for lab, m, drop in [("A pre-specified", base, set()), ("B + record corrections and genotype QC", mB, set()),
                     ("C + expression libraries only", mC, set()), ("D + confirmed on deeper reads", mC, unconf),
                     ("E + consistency reading", mC, unconf | weak), ("F + linked publications read", mC, unconf | weak | paper_out)]:
    dd = disc & ~P.gse_a.isin(drop)
    ev = P[m].groupby("gse_a").size(); d = P[m & dd].groupby("gse_a").size()
    T = pd.DataFrame(dict(pairs=ev)).join(R[["stratum", "w", "year"]]); T["disc"] = T.index.isin(d.index); per[lab] = T
    rows.append(dict(layer=lab, stratum="all", **wprop(T.disc, T.w)))
    for t in ["primary_tissue", "primary_culture", "organoid", "cell_line"]:
        e = T[T.stratum == t]
        if len(e): rows.append(dict(layer=lab, stratum=t, **wprop(e.disc, e.w)))
E = pd.DataFrame(rows); E.to_csv(f"{OUT}.estimates.tsv", sep="\t", index=False)
L = pd.concat({k: v.disc for k, v in per.items()}, axis=1); L.to_csv(f"{OUT}.series_by_layer.tsv", sep="\t")
print(E[E.stratum == "all"].round(4).to_string(index=False)); print("discrepant at F:", sorted(L.index[L.iloc[:, -1].fillna(False).astype(bool)]))
