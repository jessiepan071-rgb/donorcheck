"""Ingest the post hoc identification of the cell lines in GSE123604 (CDSeq deconvolution benchmark) against CCLE complete-run profiles
(scripts/audit/22_gse123604_identity.py; plan notes/donoraudit_2026-11-10_cellline_auth_plan.md, amendment 4) into db/cartprobe.duckdb."""
import sys
import pandas as pd
sys.path.insert(0, "/Volumes/ResearchData/Claude/rdata")
from rdata.proj import Project  # noqa: E402
P = Project(__file__); D = P.root / "raw/audit/ccle"
with P.run(__file__, params={"script": "scripts/audit/22_gse123604_identity.py", "post_hoc": True}) as run:
    run.input("geo_titles", path=str(P.root / "raw/audit/geo/records/GSE123604_titles.tsv"), note="GEO sample titles, GSE123604")
    run.input("mjob:cclefu", note="M5 job, fp_full.py complete runs: CCLE NAMALWA SRR8615345, HS343T_FIBROBLAST SRR8615421")
    run.input("mjob:cclefull", note="M5 job, fp_full.py complete runs: 40 named CCLE lines (MDA-MB-361 excluded here)")
    run.table("cellauth_gse123604_libraries", pd.read_csv(D / "g123604.libraries.tsv", sep="\t"),
              note="post hoc; per library best CCLE line, rates to MCF7/Namalwa/Hs 343.T, call (<0.5% match, >=1% to all = no match)")
    run.table("cellauth_gse123604_pairs", pd.read_csv(D / "g123604.pairs.tsv", sep="\t"), note="post hoc; library x CCLE sites, opposite homozygotes, rate")
