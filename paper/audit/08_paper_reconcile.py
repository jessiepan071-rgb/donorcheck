"""Donor-identity audit: genetics vs the donor structure stated in each linked paper (local, 2026-11-07).
Paper statements were extracted blind to the genetics (raw/audit/paper_donor_structure.tsv); genetics from audit_full_* (07_findings.py).
tier: 'contradicts paper' = genetics conflict with the publication itself; 'GEO metadata only' = the paper agrees with genetics and the GEO
record is wrong; 'no paper' = only GEO to compare with; 'agrees' = paper-stated multi-sample donors recovered (method check)."""
import pandas as pd
R = [
 ("GSE199280", "contradicts paper", "6 men (3 healthy aged 44-57, 3 ruptured aged 20-30)",
  "5 of 6 libraries one man (all 3 healthy + ruptured 2/3 wk and 6 mo); ruptured 1 wk is female"),
 ("GSE229711;GSE230808", "contradicts paper", "13 male post-mortem donors, one disc each, AF and NP from the same disc",
  "4 AF/NP pairs are two people; one person in 4 libraries across healthy and degenerated series, another in 4; 3 libraries female"),
 ("GSE328951", "contradicts paper", "3 fetal donors x 8 libraries", "3 people x 8 libraries, but donor 2 and 3 labels split across two people"),
 ("GSE176361", "contradicts paper", "2 donors (OA117, OA440) x 6 libraries", "more than two people; OA117 6 h vs 24 h libraries differ"),
 ("GSE214544", "contradicts paper", "Sample 1 female 26 y, Sample 2 male 50 y", "Sample 1 libraries male, Sample 2 libraries female"),
 ("GSE299518", "contradicts paper", "1 RA knee: cartilage, meniscus, synovium", "synovium a different person; cartilage = meniscus"),
 ("GSE287342", "contradicts paper", "30 donors, biopsy + derived cell line each", "ID18 cell line differs from ID18 biopsy; ID18 matches ID29"),
 ("GSE189916", "GEO metadata only", "1 neonate (3 levels) + 3 adults aged 76/57/66",
  "neonatal libraries one male (consistent); adults 3 people (consistent with paper, contradicts GEO 'one adult cadaver')"),
 ("GSE266852", "GEO metadata only", "GEO design: 3 healthy controls; 4 HC GSMs deposited", "HC-01 = HC-04: three healthy people"),
 ("GSE278962", "GEO metadata only", "12 children; GEO titles carry 14 codes (2519_04 vs 2518_04)", "2519_04 blood vs synovial fluid differ"),
 ("GSE324993", "no paper", "GEO: HC1-3 distinct healthy controls", "HC2 = HC3"),
 ("GSE348409", "no paper", "GEO donor field: HVSYN17, HVSYN18 distinct; preprint gives no count", "HVSYN17 = HVSYN18"),
 ("GSE153066", "no paper", "GEO: 12 M / 4 F", "7 M / 9 F"),
 ("GSE160756", "agrees", "Donor 2: two discs split into NP/AF/CEP (6 samples, 31 y)", "6 of 7 libraries one person"),
 ("GSE189916", "agrees", "three lumbar levels of one neonate", "neonatal libraries consistent with one person"),
 ("GSE299518", "agrees", "cartilage and meniscus from one knee", "cartilage = meniscus"),
 ("GSE184118;GSE209948", "undisclosed reuse", "two papers, each one 18-week fetus", "same male fetus in both studies"),
]
T = pd.DataFrame(R, columns=["gse", "tier", "paper_or_record_states", "genetics"])
T.to_csv("raw/audit/paper_reconcile.tsv", sep="\t", index=False); print(T.groupby("tier").size().to_string())
