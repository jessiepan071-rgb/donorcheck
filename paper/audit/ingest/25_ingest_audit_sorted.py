"""Ingest the donor-identity audit after the genome-ordered uploads were fingerprinted (completion of the planned sample, 2026-11-13):
sorted-upload pass (Colab rounds spB00-30, spC01-29, spD01-05; scripts/audit/colab/fp_sorted_job.py), one M5 comparison of all fingerprints
(06_compare_full.py; GEO-wide 4,026 libraries -> geo4, musculoskeletal 1,459 -> full3), findings (13_geo_findings.py -> geo5, 07_findings.py ->
full4), confirmation of newly flagged pairs on disjoint reads, and layers A-F (16b_geo_sensitivity_sorted.py -> geo6).
The earlier tables (audit_geo_*, audit_full_*) stay as the record before completion; the new ones carry the suffix 4 (GEO) and 3 (MSK)."""
import sys, json
import pandas as pd
sys.path.insert(0, "/Volumes/ResearchData/Claude/rdata")
from rdata.proj import Project  # noqa: E402
P = Project(__file__); A = P.root / "raw/audit"; D = A / "geo"
rd = lambda f, **k: pd.read_csv(f, sep="\t", low_memory=False, **k)
with P.run(__file__, params={"sorted_runs": 236, "rounds": "spB00-30, spC01-29, spD01-05", "spots_first": 1000000, "spots_confirm": 5000000}) as run:
    run.input("mjob:cmp4", path=str(D / "geo4_full3.mjob_manifest.json"), note="M5, 06_compare_full.py on geo (4,026) and msk (1,459) fingerprints")
    run.input("sorted_pass_collected", path=str(A / "sorted_pass/collected.tsv"), note="236 of 236 runs, whole run read, per-spot hash selection")
    run.table("audit_sorted_pass_runs", rd(A / "sorted_pass/collected.tsv"), note="genome-ordered uploads: spots read, first and confirmation fingerprints, batch")
    run.table("audit_geo4_samples", rd(D / "geo5.samples.tsv"), note="per-library summary, completed sample (4,026)")
    run.table("audit_geo4_pairs", rd(D / "geo5.pairs.tsv"), note="within-series pairs + cross-series same-person pairs, identity and finding, completed sample")
    run.table("audit_geo4_series", rd(D / "geo5.series.tsv"), note="series evaluability, discrepancies, stratum, weight, completed sample")
    run.table("audit_geo4_estimates", rd(D / "geo5.estimates.tsv"), note="pre-specified weighted estimates on the completed sample")
    run.table("audit_geo4_sensitivity", rd(D / "geo6.estimates.tsv"), note="layers A-F on the completed sample (16b_geo_sensitivity_sorted.py)")
    run.table("audit_geo4_series_by_layer", rd(D / "geo6.series_by_layer.tsv"), note="per-series discrepancy flag at each layer")
    run.table("audit_geo4_claim_review_sorted", rd(D / "flagged_claim_review_pairs_sorted.tsv"), note="record review of pairs first flagged on the completed sample")
    run.table("audit_geo4_confirm_pairs", pd.concat([rd(D / "conf2.pairs.tsv"), rd(D / "conf_sorted.pairs.tsv")]), note="flagged pairs and controls re-called on disjoint reads")
    run.table("audit_geo4_confirm_series", pd.concat([rd(D / "conf2.series.tsv"), rd(D / "conf_sorted.series.tsv")]), note="series-level confirmation")
    run.table("audit_full3_samples", rd(A / "full3.samples.tsv"), note="musculoskeletal record, per-library summary incl. 25 genome-ordered uploads")
    run.table("audit_full3_pairs", rd(A / "full4.pairs.tsv"), note="musculoskeletal record, pairs with findings and grades")
    run.table("audit_full3_series", rd(A / "full4.series.tsv"), note="musculoskeletal record, series findings")
