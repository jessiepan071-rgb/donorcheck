"""Ingest the GEO-wide donor-identity audit into db/cartprobe.duckdb: stratified random sample of human single-cell GEO series 2018-2026
(10_geo_frame.py, seed 20261107), stated identity written blind (12_geo_claims.py), one-pass fingerprints of 3,815 runs (M5 job fpgeo),
all 7.3M pairs screened (06_compare_full.py), pre-specified findings (13_geo_findings.py), record review of flagged series
(14_claim_review.md) and post hoc sensitivity layers (16_geo_sensitivity.py). 211 position-sorted uploads are listed, not fingerprinted."""
import sys
import pandas as pd
sys.path.insert(0, "/Volumes/ResearchData/Claude/rdata")
from rdata.proj import Project  # noqa: E402
P = Project(__file__); D = P.root / "raw/audit/geo"
rd = lambda f, **k: pd.read_csv(D / f, sep="\t", **k)
with P.run(__file__, params={"spots": 1000000, "frame_seed": 20261107, "series_per_year": 45, "plan_commit": "a3a94c2"}) as run:
    run.input("mjob:fpgeo", note="M5 job, scripts/audit/fp_full.py on raw/audit/geo/full.tsv")
    run.input("mjob:geocmp", path=str(D / "geo1.mjob_manifest.json"), note="M5 job, 06_compare_full.py")
    run.input("geo_claims", path=str(D / "claims.tsv"), note="12_geo_claims.py, blind")
    run.input("mjob:fpconf", note="M5 job, fp_full.py --offset 1000000 --spots 5000000 on raw/audit/geo/confirm_runs.tsv (93 runs, 2h56m)")
    run.table("audit_geo_frame", rd("frame.tsv"), note="eligible GEO series (3-40 samples, 2018-2026, not super-series, not MSK)")
    run.table("audit_geo_drawn", rd("sample.tsv"), note="drawn series, 45 per year")
    run.table("audit_geo_runs", rd("full_samples.tsv"), note="GSM -> SRA run, spots, layout, model")
    run.table("audit_geo_claims", rd("claims.tsv"), note="stated donor, basis, sex, pool, sample type per GSM")
    run.table("audit_geo_samples", rd("geo2.samples.tsv"), note="per-sample fingerprint summary, library class, sex call, exclusions")
    run.table("audit_geo_pairs", rd("geo2.pairs.tsv"), note="within-series pairs + cross-series same-person pairs, identity and finding")
    run.table("audit_geo_series", rd("geo2.series.tsv"), note="series-level evaluability, discrepancies, stratum, weight")
    run.table("audit_geo_estimates", rd("geo2.estimates.tsv"), note="pre-specified weighted estimates (Wilson at Kish n_eff); year OR row")
    run.table("audit_geo_sensitivity", rd("geo3.estimates.tsv"), note="layers B record corrections, C expression only (post hoc), D confirmed on disjoint deeper reads (rule fixed before results), E consistency reading (post hoc)")
    run.table("audit_geo_claim_review", rd("flagged_claim_review.tsv"), note="record/paper review of the 27 flagged series")
    run.table("audit_geo_claim_review_pairs", rd("flagged_claim_review_pairs.tsv"), note="pair-level review grades")
    run.table("audit_geo_sorted_uploads", rd("fp/sorted_uploads.tsv", header=None, names=["gsm", "run", "spots"]), note="not fingerprinted")
    run.table("audit_geo_confirm_pairs", rd("conf2.pairs.tsv"), note="flagged pairs + 12 same-person controls re-called on spots 1,000,001-6,000,000")
    run.table("audit_geo_confirm_series", rd("conf2.series.tsv"), note="series-level confirmation; series_confirmed = >=1 flagged pair recurs")
    run.table("audit_geo_confirm_samples", rd("conf1.samples.tsv"), note="confirmation-pass fingerprint summary (93 runs)")
    run.table("audit_geo_case_gse182694", rd("case_gse182694_markers.tsv"), note="pseudobulk CPM: deposited MDA-MB-361 library vs other lines")
