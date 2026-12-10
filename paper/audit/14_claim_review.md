# Step 14: record check of the flagged stated-donor claims (2026-11-09)

Input: `raw/audit/geo/flagged_pairs_for_review.tsv`, 263 GSM pairs in 27 GEO series. These are pairs where the claim from
step 12 (`12_geo_claims.py`) and the genotype disagree. The genotype results were not used for any judgment below.

## What was read
- For every series: the GEO series record (`targ=self`: summary, overall design, PubMed id, SuperSeries/SubSeries links)
  and all sample records (`targ=gsm`: title, source, characteristics, description, growth/treatment/extract protocols).
  Everything was fetched with `ncurl`.
- SubSeries summaries where the SuperSeries text was empty: GSE107071/2 and GSE94453; GSE249056/7; GSE242523/4.
- Linked papers, through Europe PMC full text, where the GEO record left the structure open:
  - PMID 38605034 (GSE235866): patients 1A/1B/1C;
  - 31501518 (GSE135202): embryo ages;
  - 36692963 (GSE220468): source of the ECFC library;
  - 31996853 (GSE132672): line names;
  - 33236003 (GSE151878): preprint abstract only;
  - 34274346 (GSE173252): abstract only, so no sample-to-patient map.

## Decision rule
- **correct**: the record (sample fields, series design, or the paper) states the same/different structure that our
  claim gave the flagged pair.
- **extraction error**: the record states a different structure from our claim. The corrected reading is given. If only
  some pairs in a series are wrong, the series is labelled by its majority finding and each pair is labelled in the pairs file.
- **record ambiguous**: neither the record nor a quickly reachable paper states the structure either way.
- The explanation column notes any stated reason that would make the flagged pair expected: mixtures or co-cultures,
  relatives, a fetal vs maternal tissue, or a cell type named without a donor. It also notes the library type when every
  flagged pair involves one (scTCR-seq, RREMS methylation, oligo barcode, ATAC). A library type is not a donor reason.
- Quotes are kept under 15 words.

## Outputs
- `raw/audit/geo/flagged_claim_review.tsv`: one row per series.
- `raw/audit/geo/flagged_claim_review_pairs.tsv`: one row per input pair.

Results:
- Series: 20 correct, 6 extraction error, 1 record ambiguous.
- Pairs: 221 correct, 40 extraction error, 2 record ambiguous.

Extraction errors to carry back into step 12:
- GSE121477: CoFib1-3 are NHDF, not HT1080. Uncoded NHDF should count as unstated.
- GSE135202: a Carnegie stage is not an embryo; the two CS13 libraries come from embryos of different ages.
- GSE151878: the macrophage co-culture library is a mixture (pool).
- GSE214607: the -1/-2 suffixes are different patients.
- GSE220468: the CB-ECFC donor is unstated.
- GSE235866: RP13-1A/1B/1C are three related patients, not clones of one patient.

Side findings outside the flagged pairs:
- GSE107073: all GSMs are OCI-AML2 by source name.
- GSE132672: the 'H2B' donor field is the 13234 line.
- GSE310542: in batches 6158/6198, titles and library names disagree on tissue.
