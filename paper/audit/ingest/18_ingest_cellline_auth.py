"""Ingest the cell-line authentication of GEO cell-line samples against CCLE RNA-seq (plan notes/donoraudit_2026-11-10_cellline_auth_plan.md,
amendments 1-3) into db/cartprobe.duckdb. Name mapping (19_cellline_map.py, Cellosaurus 2026-10), pair calls and calibration (20_cellline_auth.py),
pooled-series sensitivity (21_cellline_pooled.py, post hoc). Usage: 18_ingest_cellline_auth.py <prefix, e.g. auth1> <reference label>"""
import sys
import pandas as pd
sys.path.insert(0, "/Volumes/ResearchData/Claude/rdata")
from rdata.proj import Project  # noqa: E402
PRE, LAB = sys.argv[1:3]
P = Project(__file__); D = P.root / "raw/audit/ccle"
rd = lambda f, **k: pd.read_csv(D / f, sep="\t", **k)
with P.run(__file__, params={"prefix": PRE, "reference": LAB}) as run:
    run.input("cellosaurus", path=str(P.root / "raw/cellosaurus.txt"), note="Cellosaurus release 2026-10 (store/raw/cellosaurus_v2026_10)")
    run.input("ccle_runinfo", path=str(D / "ccle_rna_runinfo.csv"), note="SRA runinfo, BioProject PRJNA523380 (CCLE RNA-seq)")
    run.input(f"mjob:{LAB}", note="M5 job, scripts/audit/fp_full.py on CCLE runs")
    run.table("cellauth_query_map", rd("query_map.tsv"), note="GEO cell-line claim -> Cellosaurus accession -> CCLE reference (amendments 2-3)")
    run.table("cellauth_ccle_map", rd("ccle_map.tsv"), note="CCLE run -> Cellosaurus accession, same-individual group")
    for t in ["samples", "estimates", "series", "ccle_pairs", "null_pairs", "pooled"]:
        run.table(f"cellauth_{PRE}_{t}", rd(f"{PRE}.{t}.tsv"), note=f"reference {LAB}; {t}" + ("; post hoc" if t == "pooled" else ""))
