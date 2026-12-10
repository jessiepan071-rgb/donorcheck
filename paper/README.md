# Analysis scripts of the accompanying article

These are the scripts of the study "Deposited reads reveal sample identity errors that distort public sequencing benchmarks
and disease comparisons", as they were run. They write their results through a small provenance helper (`rdata.proj`, one
DuckDB database per project) and use the absolute paths of the authors' project layout, so they document the analysis rather
than run unchanged elsewhere. The `donorcheck` package at the top of this repository is the portable form of the check: it
reproduces every pair and library call of the random sample (see `tests/` and the validation section of the main README).

No per-library genotype is included here or anywhere in the repository.

## Order of the analysis

`audit/` (fingerprints, stated structure, comparisons)
1. Fingerprint panel and per-run fingerprints: `fp_ref.py`, `fp_stream.py`, `fp_full.py`, `fp_nuclear.py`; genome-ordered uploads read in
   full with a per-spot hash selection: `colab/fp_sorted_job.py`, collected by `24_collect_sorted.py`.
2. Musculoskeletal discovery set: `01_gse_meta.py`, `02_claims.py`, `02b_claims_full.py`, `03_compare.py`, `04_nuclear.py`,
   `05_cbshare.py`, `06_compare_full.py`, `07_findings.py`, `08_paper_reconcile.py`.
3. Random sample of human single-cell GEO series: `10_geo_frame.py` (sampling frame and draw), `11_geo_meta.py`, `12_geo_claims.py`,
   `13_geo_findings.py` (weighted estimates), `14_write_claim_review.py` (record review), `16_geo_sensitivity.py`,
   `16b_geo_sensitivity_sorted.py`, `18_geo_confirm.py`, `18b_geo_confirm_sorted.py` (confirmation on disjoint reads).
4. Cell-line authentication against reference genotypes: `19_cellline_map.py`, `20_cellline_auth.py`, `21_cellline_pooled.py`;
   identification of the lines in GSE123604: `22_gse123604_identity.py`; the GSE182694 case: `15_case_gse182694.py`.
5. `ingest/`: the scripts that wrote the audit tables used by the article.

`donoraudit/` (consequences, estimates and every number of the article)
1. Consequences of the discrepancies: `30_consequences.py`, `31_relatives.py`, `32_paper_reconcile.py`, `33_reuse.py`.
2. Ligament-injury study GSE199280: `35_gse199280_contrast.py`, `35b_gse199280_edger.R`, `35c_gse199280_ingest.py`.
3. Deconvolution benchmark GSE123604: `36_g123_reads.py` (reads, run on Colab with `colab/g123_job.py` and `colab/salmon_stage.py`),
   `37_g123_deposited.py`, `37b_g123_composition.py`, `38_g123_methods.R`; later reuse by two evaluations: `39_g123_reuse.py`.
4. Every number in the article: `40_values.py` (writes the values file from which the manuscript is filled).
5. Funnel, protocols, recall of the extraction and comparison with Somalier and ntsm: `41_platform_fetch.py`,
   `42_platform_funnel.py`, `43_extraction_recall.py`, `44_tool_compare.py`, `45_tool_compare_disc.py` (Colab job `colab/tc_job.py`).
6. Figures: `figures/` (panel scripts and composer; `render_v10.sh` rebuilds the six main figures); supplementary figures and
   files: `56_figS1_funnel.py`, `57_figS2_tools.py`, `60_additional_files.py`, `61_additional_file3.py`.
   `50`–`55` are earlier versions of the main-figure scripts, kept for the record.

## Inputs

All inputs are public: the GEO series and SRA runs listed in Additional file 2 of the article, complete RNA sequencing runs of the
Cancer Cell Line Encyclopedia, Cellosaurus, GENCODE v44 transcripts, GRCh38 without alternative contigs, and, for the reuse
analysis, the BrCL1 reference profiles of Amblard et al. (2025) from their public data record.
