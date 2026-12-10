"""Ingest the donor-identity audit full run (scripts/audit/fp_full.py, 06_compare_full.py, 07_findings.py) into db/cartprobe.duckdb.
1,413 public samples from 127 human musculoskeletal single-cell series: stated donor/sex/pool per GSM (02b_claims_full.py, written blind
to genetics), one-pass fingerprints from 1M spots per run (mtDNA, X/Y and XIST reads, 155,237-SNP autosomal panel), all ~1M pairs screened.
46 position-sorted uploads (raw/audit/sorted_uploads_true.tsv) are not yet fingerprinted."""
import sys
import pandas as pd
sys.path.insert(0, "/Volumes/ResearchData/Claude/rdata")
from rdata.proj import Project  # noqa: E402
P = Project(__file__); D = P.root / "raw/audit"
with P.run(__file__, params={"spots": 1000000, "panel_sites": 155237, "same_person": "rate <0.5%, binomial P < 0.05/pairs vs 0.5 x lower baseline, both single",
                             "mixed_library": "baseline < 2%", "different": "rate >= 1% or mtDNA >= 2 discordant"}) as run:
    for j in ("fpfull2", "fpsort", "fpt100"):
        run.input(f"mjob:{j}", note="M5 job, scripts/audit/fp_full.py")
    run.input("full_claims", path=str(D / "full_claims.tsv"), note="stated identity per GSM, 02b_claims_full.py")
    run.table("audit_full_claims", pd.read_csv(D / "full_claims.tsv", sep="\t"), note="stated donor, basis, sex, pool per GSM (all 128 series)")
    run.table("audit_full_samples", pd.read_csv(D / "full2.samples.tsv", sep="\t"),
              note="per-sample coverage, sex reads, y_frac, baseline opposite-homozygote rate, library class, sex conflict, undeclared mix")
    run.table("audit_full_pairs", pd.read_csv(D / "full2.pairs.tsv", sep="\t"),
              note="within-series pairs plus cross-series same-person pairs: nuclear and mtDNA calls, identity, finding, grade")
    run.table("audit_full_series", pd.read_csv(D / "full2.series.tsv", sep="\t"), note="series-level evaluability and discrepancy counts")
    run.table("audit_sorted_uploads", pd.read_csv(D / "sorted_uploads_true.tsv", sep="\t", header=None, names=["gsm", "run", "spots"]),
              note="position-sorted uploads awaiting a whole-run pass")
    run.table("audit_paper_structure", pd.read_csv(D / "paper_donor_structure.tsv", sep="\t"),
              note="donor structure stated in each flagged series' paper, extracted blind to genetics")
    run.table("audit_paper_reconcile", pd.read_csv(D / "paper_reconcile.tsv", sep="\t"), note="genetics vs paper: tier per series (08_paper_reconcile.py)")
