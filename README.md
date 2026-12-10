# donorcheck

`donorcheck` checks whether sequencing libraries come from the people their records say they do. It reads each
library's alignments once and keeps a small genetic fingerprint: allele counts at a fixed panel of 155,237
common SNPs, base counts along the mitochondrial genome, and read counts at X/Y gametolog genes and *XIST*. It
then compares fingerprints pairwise (same person, different people, or unresolved; nuclear and mtDNA layers
separately), calls each library's sex, flags libraries that are not one person, and sets the calls against a
sample sheet of stated donors and sexes.

The package wraps the scripts of a donor-identity audit of public single-cell data without changing their rules;
the [validation](#validation) section shows that it reproduces that audit's stored calls exactly.

## Installation

```bash
pip install .                                                            # from a clone of this repository; Python >= 3.10; needs samtools (and minimap2, SRA Toolkit for reads)
micromamba env create -f environment.yml && micromamba activate donorcheck  # everything, with the audit's tool versions
docker build -t donorcheck:0.1.0 . && docker run --rm -v $PWD:/data donorcheck:0.1.0 donorcheck --help
apptainer build donorcheck.sif donorcheck.def                               # HPC without Docker
```

## Public data in one command

```bash
donorcheck sra --gse GSE199280 --ref GRCh38_noalt.sr.mmi --out fp/        # every sample of a GEO series with runs in the SRA
# or: donorcheck sra SRR18566389 SRR18566390 --ref GRCh38_noalt.sr.mmi --out fp/
```

For each GEO sample, `sra` resolves its runs (NCBI E-utilities), streams the first 1,000,000 spots of the cDNA read with
`fastq-dump` (nothing else is downloaded), fingerprints them, and writes `fp/sheet_template.tsv` with each sample's GEO title and
characteristics and empty `stated_donor` and `stated_sex` columns to fill from the records. A run deposited in genome order (most
mapped reads in one 1-Mb bin or in chrM) is detected after mapping and read again completely with the audit's per-spot hash
selection, so the fingerprint samples the whole run. Then run `compare` and `report` as below.

## Quick start

```bash
pip install ./tool                    # Python >= 3.10 (numpy, pandas, scipy); samtools on PATH
for s in S1 S2 S3 S4; do              # one GRCh38 BAM per library (UCSC names: chr1, chrM)
  donorcheck fingerprint --bam bams/$s.bam --sample $s --out fp/
done
# or from reads: donorcheck fingerprint --fastq S1_R2.fastq.gz --ref GRCh38_noalt.sr.mmi --sample S1 --out fp/
donorcheck compare fp/ --sheet samples.tsv --out study      # add --reference other_fp/ for small studies
donorcheck report study --sheet samples.tsv
cat study.report.txt
```

## Requirements

- Python >= 3.10 with numpy, pandas and scipy (installed by pip).
- `samtools` for `fingerprint` (tested with 1.22.1, the version used by the audit).
- For `--fastq` only: `minimap2` (tested with 2.31, as in the audit) and a minimap2 index of GRCh38 without alternative contigs,
  UCSC contig names, built for short reads, e.g.
  `minimap2 -x sr -d GRCh38_noalt.sr.mmi GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz`.

## Worked example: from BAM files to a report

A study has eight 10x Genomics libraries in two series. Cell Ranger BAMs are aligned to GRCh38 with UCSC names,
so they can be used as they are.

**1. Fingerprint each library** (about one pass over the BAM; the BAM is not modified):

```bash
donorcheck fingerprint --bam cellranger/A1/outs/possorted_genome_bam.bam --sample A1 --out fp/
```

This writes `fp/A1.npz`. A BAM must hold one library: if its read groups name several samples (`SM`), split it
first. An unsorted BAM is sorted into a temporary file; a BAM without an index gets a temporary one. Contig
lengths are checked against GRCh38, so an hg19 alignment stops with an error instead of giving a wrong
fingerprint. Starting from reads instead, give only the cDNA read (10x: read 2); several FASTQ files of one
library are mapped together as single-end reads:

```bash
donorcheck fingerprint --fastq A1_L001_R2.fastq.gz A1_L002_R2.fastq.gz --ref GRCh38_noalt.sr.mmi --sample A1 --out fp/
```

**2. Write the sample sheet** (tab-separated, `samples.tsv`): what the record states, blank where it says nothing.

```
sample  stated_donor  stated_sex  group  pool
A1      donor1        M           G1
A2      donor2        M           G1
A3      donor1                    G1
B1      donor3        F           G1
C1      donor3        F           G1
MIX1    donor4                    G1
C2      donor5        F           G2
H1      hashtags                  G2     true
```

`group` is the series, study or batch; pairs are evaluated within a group (plus any same-person pair across
groups). `pool` marks libraries stated to pool several people (for example cell hashing); they are not expected
to be one person.

**3. Compare.**

```bash
donorcheck compare fp/ --sheet samples.tsv --out study
```

| file | content |
|---|---|
| `study.samples.tsv` | per library: mapped reads, mtDNA depth, panel sites with >= 8 reads, X/Y/XIST reads, Y fraction, `obs_sex` (male / female / unclear / low reads), `base_rate` (baseline), `partners`, `library` (single / mixed / uncalibrated), `mixed` |
| `study.pairs.tsv` | per pair: `nuc_sites`, `opposite_hom`, `opp_rate`, `p_same`, `nuclear` call, `mt_compared`, `mt_informative`, `mt_discordant`, `mt` call, combined `identity` |
| `study.run.json` | pool size, number of pairs screened, same-person P threshold, baseline pool, informative mtDNA positions |

**4. Report.**

```bash
donorcheck report study --sheet samples.tsv
```

| file | content |
|---|---|
| `study.report.txt` | per group: one line per flagged pair or library, with the evidence behind it |
| `study.findings.tsv` | flagged pairs: stated different but same person; stated same but different people; same person where the record is silent; same person in two groups |
| `study.sample_flags.tsv` | libraries whose stated sex is contradicted by a clear sex call, and mixed libraries not declared as pools |
| `study.series.tsv` | per group: libraries, resolved pairs with stated donors, libraries with a stated sex and a clear call, counts of each flag |

An excerpt of `study.report.txt` (simulated libraries, as in `tests/`):

```
G1: 8 samples, 21 resolved pairs with stated donors, 6 samples with a stated sex and a clear sex call
  stated different, same person: A1 [donor1] and A2 [donor2]; evidence nuclear and mtDNA; nuclear same (0 opposite homozygotes at 1667 sites, 0.00%, P 1.2e-23); mtDNA same (0 discordant of 21 informative positions)
  stated same, different people: B1 [donor3] and C1 [donor3]; evidence nuclear and mtDNA; nuclear different (133 opposite homozygotes at 1850 sites, 7.19%, P 1); mtDNA different (37 discordant of 38 informative positions)
  same person in two groups: C1 [donor3] and C2 [donor5] (groups G1 and G2); evidence nuclear and mtDNA; nuclear same (0 opposite homozygotes at 1591 sites, 0.00%, P 3.5e-24); mtDNA same (0 discordant of 19 informative positions)
  sex conflict: B2 stated M, observed female (Y fraction 0.000, 86 XIST reads)
  undeclared mixed library: MIX1 (baseline 0.63%)
```

## How the calls are made

All thresholds are in `src/donorcheck/rules.py`; they are fixed, not options.

- **Fingerprint.** `samtools mpileup -q 20 -Q 20 -d 2000 -B` over the panel sites and chrM (duplicates,
  secondary and QC-failed reads are excluded by samtools' defaults); `samtools view -c -F 2308 -q 20` at each sex
  locus.
- **Nuclear comparison.** A panel site is compared when both libraries have >= 8 reads and at least one has alt
  allele fraction >= 0.3. Opposite homozygotes: one library <= 0.05, the other >= 0.95. Two samples of one
  person have almost none; two people have several per hundred compared sites.
- **Calibration.** Each library's baseline is its median opposite-homozygote rate against all partners in the
  calibration pool with >= 300 compared sites (>= 10 partners needed). A baseline < 2% means the library is not
  one diploid person (pool, hashtag mix, contamination): it is called mixed and its pairs get no nuclear call.
- **Nuclear call.** Same person: >= 300 sites, neither library mixed, lower baseline >= 2%, rate < 0.5%, and a
  binomial lower tail P(X <= observed | sites, half the lower baseline) below 0.05 divided by the number of pairs
  in the pool. Otherwise mixed library, low sites (< 300), uncalibrated, different (rate >= 1%) or ambiguous.
- **mtDNA call.** Positions where some library in the pool is homoplasmic (depth >= 20, allele fraction >= 0.9)
  for an allele other than the pool consensus are informative (eight artefact-prone windows excluded). Same:
  0 discordant calls at >= 8 positions where either library differs from the consensus; different: >= 2
  discordant calls.
- **Identity.** Conflict (nuclear same, mtDNA different), same (nuclear same), different (either layer
  different), same (mtDNA only), unresolved. Report findings use identity "same" and "different".
- **Sex.** Y fraction = Y / (X + Y) gametolog reads, with >= 20 reads: male >= 0.15, female <= 0.03. The report
  calls a stated sex contradicted only when the call is clear: male with Y fraction >= 0.25 and <= 10 *XIST*
  reads, or female with Y fraction <= 0.03 and >= 20 *XIST* reads.

### The calibration pool (`--reference`, `--baseline-pool`)

Three quantities are properties of the whole set of fingerprints compared together: each library's baseline, the
mtDNA consensus and informative positions, and the number of pairs in the multiple-testing correction. The audit
compared every library of its run in one pass, so a library's baseline was its median against thousands of
partners, nearly all of them other people.

- `--reference DIR` adds fingerprints to the pool without reporting them (a reference fingerprint appears in
  the pairs table only when it is the same person as a reported library). Use it when a study is small, or when
  most of its libraries come from one or a few people: the baseline needs >= 10 partners with >= 300 compared
  sites, and a median taken mostly over samples of the same person would be near zero and misread as a mixed
  library. Reporting a subset of a run with the rest of the run as `--reference` reproduces the calls of
  comparing the whole run.
- `--baseline-pool run` (default) takes baseline partners from the whole pool, as the audit did.
  `--baseline-pool group` takes them only from the library's own group. A group then needs >= 11 libraries to
  be calibrated at all, and a group of few donors gives low baselines; the option exists to show this
  dependence, not as a recommended setting. Only the baseline changes: mtDNA positions and the multiple-testing
  correction still use the whole pool.

## Fingerprint file (`<sample>.npz`)

| key | type | content |
|---|---|---|
| `mt` | int32, 16569 x 4 | A/C/G/T read counts at each chrM position (both strands) |
| `nuc_idx` | int32 | panel index (row of `panel.tsv.gz`, 0-based) of each panel site with reads |
| `nuc_ref`, `nuc_alt` | int32 | reads with the panel's ref and alt base at those sites |
| `sex_genes`, `sex_reads` | str, int64 | the 15 loci of `sexgenes.tsv` and their read counts |
| `n_mapped` | int | primary mapped reads |
| `run`, `info` | str | run label and how the fingerprint was made |

The layout is that of the audit's fingerprints, so both can be compared together. The panel (GRCh38, UCSC names)
and the sex loci ship with the package (`src/donorcheck/data/`), with checksums verified on load.

## Validation

`validation/equivalence.py` compares `donorcheck` with the stored output of the audit run it packages (a
GEO-wide random sample: 3,815 fingerprints, 31,150 reported pairs). Five series were chosen to cover every kind of
call: two whose stored pairs include record-discrepancy findings (both kinds between them), one with mixed-library calls and
two without findings (`SERIES` in the script). Their 79 fingerprints were reported with the whole run as
`--reference`. Every stored pair involving them (679, including same-person
pairs with libraries of other series) and every stored library matched in all compared columns: sites,
opposite homozygotes, rate, P value, nuclear call, mtDNA counts and call, identity, sex call, baseline and
mixed-library flag; so did the report's pair findings, sex conflicts and undeclared mixed libraries. The same held
for the whole run (31,150 pairs, 3,815 libraries), compared both with the stored database and, as text, with the
original program's own output files. In the database copy, which passed through one more read/write cycle,
52 of 31,150 P values differ from the original output by 1-2 units in the last binary place (relative
difference < 3e-16); the original output files match exactly. Running the original comparison script and
`donorcheck` on the same reduced pool (the 79 fingerprints alone) also gives identical tables. The column-wise
counts are in `validation/results/equivalence_summary.tsv`.

To rerun (needs the audit's fingerprints and database, and `duckdb` for reading it):

```bash
python validation/equivalence.py --db cartprobe.duckdb --fp fp/ --work /tmp/eq \
    --stored-tables geo1 --original 06_compare_full.py --claims claims.tsv --full
python validation/fingerprint_check.py --original fp_full.py --samtools "$(which samtools)" --work /tmp/fpcheck
```

`fingerprint_check.py` builds a small BAM with known counts (`tests/bamkit.py`) and checks that
`donorcheck fingerprint` and the audit's fingerprinting function write identical arrays.

## Tests

```bash
pip install './tool[test]'
pytest tool/tests        # fingerprint tests need samtools (PATH or DONORCHECK_SAMTOOLS)
```

The tests simulate libraries of known donors, compare `donorcheck compare` with a line-by-line transcription of
the audit's comparison code (`tests/oracle_06.py`), check the read-base parser against the original parser on
random pileup strings, and fingerprint a hand-built BAM with known counts.

## Licence

MIT (see `LICENSE`).

## Repository layout

- `src/donorcheck/`: the package (`fingerprint`, `sra`, `compare`, `report`) and the 155,237-site panel (positions and alleles only).
- `tests/`: unit tests (`pytest`), including a check that the per-spot hash equals the audit's C implementation.
- `paper/`: the analysis scripts of the accompanying article as they were run (the audit pipeline in `paper/audit`, the paper's
  tables and figures in `paper/donoraudit`). They read local copies of public data and the authors' result databases, so the paths
  in them are the authors'; `donorcheck` reproduces every library and pair call of the audit from public reads.

