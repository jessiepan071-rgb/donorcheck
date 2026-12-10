"""Donor-identity audit, GEO-wide extension: post hoc sensitivity analyses of the primary endpoint (local; labelled post hoc, 2026-11-09).
Usage: 16_geo_sensitivity.py <prefix of 13_geo_findings.py outputs> <out prefix>
Layers, each applied on top of the previous one; the pre-specified estimate (13_geo_findings.py) is reported unchanged as layer A.
A  pre-specified.
B  claim corrections from reading the GEO records and papers of every flagged series (14_claim_review.md; done without genotype input):
   flagged pairs graded 'extraction error' or 'record ambiguous' are removed from numerator and denominator.
C  gene-expression libraries only: both runs have SRA LibraryStrategy RNA-Seq. Removes ATAC/ChIP/bisulfite/RIP/MNase and 'OTHER' libraries
   (TCR/BCR-enriched, feature-barcode, methylation) that the series deposit beside the expression data; the rule uses assay type only.
D  confirmation on disjoint deeper reads (spots 1,000,001-6,000,000; rule fixed before results in notes/donoraudit_2026-11-09_confirm_plan.md,
   graded by 18_geo_confirm.py): a series keeps its discrepancy only if >= 1 flagged pair recurs; pairs stay evaluable.
E  consistency reading (post hoc, after D): a series whose only support is an intransitive triangle (A=C, B=C, A!=B) or <= 6 mtDNA positions with
   no nuclear sites is not counted.
Weights, Wilson interval at Kish n_eff and evaluable definition as in 13_geo_findings.py."""
import sys
import numpy as np, pandas as pd
from scipy.stats import norm
PRE, OUT = sys.argv[1:3]
P = pd.read_csv(f"{PRE}.pairs.tsv", sep="\t"); R = pd.read_csv(f"{PRE}.series.tsv", sep="\t").set_index("gse")
RV = pd.read_csv("raw/audit/geo/flagged_claim_review_pairs.tsv", sep="\t")
RI = pd.read_csv("raw/audit/geo/runinfo.tsv", sep="\t", dtype=str); FS = pd.read_csv("raw/audit/geo/full_samples.tsv", sep="\t", dtype=str)
strat = FS.merge(RI[["Run", "LibraryStrategy"]], on="Run", how="left").drop_duplicates("gsm").set_index("gsm").LibraryStrategy
key = lambda a, b: tuple(sorted((a, b)))
bad = {key(a, b) for a, b, c in zip(RV.gsm_a, RV.gsm_b, RV.claim_check) if c != "correct"}
P["review_drop"] = [key(a, b) in bad for a, b in zip(P.gsm_a, P.gsm_b)]
P["expr_both"] = P.gsm_a.map(strat).eq("RNA-Seq") & P.gsm_b.map(strat).eq("RNA-Seq")
stated = P.basis_a.notna() & P.basis_b.notna() & (P.basis_a != "unstated") & (P.basis_b != "unstated")
base = ~P.excluded & (P.claimed != "other series") & stated & P.identity.isin(["same", "different"]) & ~P.gse_a.isin(R.index[R.excluded_series])
disc = P.finding.isin(["stated different, same person", "stated same, different people"])
CF = pd.read_csv("raw/audit/geo/conf2.series.tsv", sep="\t").set_index("gse")
unconf = set(CF.index[~CF.series_confirmed]); weak = {"GSE118127", "GSE267108"}   # E: see docstring and confirm notes


def wprop(y, w):
    y, w = np.asarray(y, float), np.asarray(w, float); p = (w * y).sum() / w.sum(); n = w.sum() ** 2 / (w ** 2).sum(); z = norm.ppf(0.975)
    c = (p + z * z / (2 * n)) / (1 + z * z / n); h = z / (1 + z * z / n) * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return dict(series=len(y), with_discrepancy=int(y.sum()), share=p, lo=c - h, hi=c + h)


rows, per = [], {}
for lab, m in [("A pre-specified", base), ("B + record corrections", base & ~P.review_drop), ("C + expression libraries only", base & ~P.review_drop & P.expr_both),
                ("D + confirmed on deeper reads", base & ~P.review_drop & P.expr_both),
                ("E + consistency reading", base & ~P.review_drop & P.expr_both)]:
    drop = set(unconf if lab[0] in "DE" else ()) | set(weak if lab[0] == "E" else ()); dd = disc & ~P.gse_a.isin(drop)
    ev = P[m].groupby("gse_a").size(); d = P[m & dd].groupby("gse_a").size()
    T = pd.DataFrame(dict(pairs=ev)).join(R[["stratum", "w", "year"]]); T["disc"] = T.index.isin(d.index); per[lab] = T
    rows.append(dict(layer=lab, stratum="all", **wprop(T.disc, T.w)))
    for t in ["primary_tissue", "primary_culture", "organoid", "cell_line"]:
        e = T[T.stratum == t]
        if len(e): rows.append(dict(layer=lab, stratum=t, **wprop(e.disc, e.w)))
E = pd.DataFrame(rows); E.to_csv(f"{OUT}.estimates.tsv", sep="\t", index=False)
L = pd.concat({k: v.disc for k, v in per.items()}, axis=1).fillna(False); L.to_csv(f"{OUT}.series_by_layer.tsv", sep="\t")
print(E.round(4).to_string(index=False))
for i in range(1, L.shape[1]):
    print(f"flagged in {L.columns[i-1][0]} not {L.columns[i][0]}:", sorted(L.index[L.iloc[:, i-1].astype(bool) & ~L.iloc[:, i].astype(bool)]))
print("series flagged in E:", sorted(L.index[L.iloc[:, -1].astype(bool)]))
