"""Command line: donorcheck fingerprint | sra | compare | report."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__


def _fingerprint(a: argparse.Namespace) -> int:
    from .fingerprint import FingerprintError, fingerprint_bam, fingerprint_fastq
    try:
        if a.bam:
            out = fingerprint_bam(Path(a.bam), a.sample, Path(a.out), run=a.run, samtools=a.samtools)
        else:
            if not a.ref:
                raise FingerprintError("--fastq needs --ref (minimap2 index of GRCh38, UCSC names, no alternative contigs)")
            out = fingerprint_fastq([Path(f) for f in a.fastq], Path(a.ref), a.sample, Path(a.out), run=a.run,
                                    threads=a.threads, keep_bam=a.keep_bam, minimap2=a.minimap2, samtools=a.samtools)
    except FingerprintError as e:
        print(f"donorcheck fingerprint: {e}", file=sys.stderr)
        return 1
    print(out)
    return 0


def _sra(a: argparse.Namespace) -> int:
    """Public libraries straight from the SRA: runs of a GEO series (or given runs) -> fingerprints + sample-sheet template."""
    import csv as _csv
    import tempfile
    from .fingerprint import FingerprintError, fingerprint_fastq, map_fastq, fingerprint_bam
    from .sra import SRAError, runinfo, geo_samples, cdna_read, first_spots, hashed_spots, genome_ordered
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    try:
        rows = []
        for term in (a.gse or []) + (a.runs or []):
            rows += runinfo(term, a.api_key)
        meta = {}
        for g in a.gse or []:
            meta.update(geo_samples(g))
        by_sample = {}
        for r in rows:
            by_sample.setdefault(r.get("SampleName") or r["Run"], []).append(r)
        done = []
        for sample, rs in sorted(by_sample.items()):
            rs = sorted(rs, key=lambda r: r["Run"])
            use = rs if a.all_runs else rs[:1]
            with tempfile.TemporaryDirectory(dir=out) as tmp:
                fqs, mode = [], "first spots"
                for r in use:
                    k = cdna_read(r["Run"], a.fastq_dump); fq = Path(tmp) / f"{r['Run']}.fq"
                    first_spots(r["Run"], a.spots, fq, k, a.fastq_dump); fqs.append(fq)
                bam = Path(tmp) / f"{sample}.bam"
                map_fastq(fqs, Path(a.ref), bam, threads=a.threads, minimap2=a.minimap2, samtools=a.samtools)
                if genome_ordered(bam, a.samtools or "samtools"):             # sorted upload: re-read whole runs with the hash selection
                    mode, fqs = "hash selection over the whole run (genome-ordered upload)", []
                    for r in use:
                        k = cdna_read(r["Run"], a.fastq_dump); fq = Path(tmp) / f"{r['Run']}.h.fq"
                        hashed_spots(r["Run"], a.spots, int(r.get("spots") or 0), fq, k, a.fastq_dump); fqs.append(fq)
                    map_fastq(fqs, Path(a.ref), bam, threads=a.threads, minimap2=a.minimap2, samtools=a.samtools)
                fp = fingerprint_bam(bam, sample, out, run=",".join(r["Run"] for r in use), info=f"sra: {mode}", samtools=a.samtools)
            m = meta.get(sample, {})
            done.append(dict(sample=sample, run=",".join(r["Run"] for r in use), title=m.get("title", ""), characteristics=m.get("characteristics", ""),
                             stated_donor="", stated_sex="", group=(a.gse[0] if a.gse else ""), pool="", selection=mode))
            print(fp, flush=True)
        sheet = out / "sheet_template.tsv"
        with open(sheet, "w", newline="") as f:
            w = _csv.DictWriter(f, fieldnames=list(done[0]), delimiter="\t"); w.writeheader(); w.writerows(done)
        print(sheet)
        print("fill stated_donor / stated_sex (and pool for pooled libraries) from the records, then run donorcheck compare and report", file=sys.stderr)
    except (SRAError, FingerprintError) as e:
        print(f"donorcheck sra: {e}", file=sys.stderr)
        return 1
    return 0


def _compare(a: argparse.Namespace) -> int:
    from .compare import compare, write_outputs
    from .sheet import groups_of, read_sheet
    sheet = read_sheet(Path(a.sheet)) if a.sheet else None
    say = (lambda m: print(m, file=sys.stderr)) if not a.quiet else None
    S, P, summary = compare([Path(x) for x in a.inputs], [Path(x) for x in a.reference], groups_of(sheet),
                            baseline_pool=a.baseline_pool, block=a.block, progress=say)
    for p in write_outputs(a.out, S, P, summary):
        print(p)
    return 0


def _report(a: argparse.Namespace) -> int:
    from .report import write_report
    for p in write_report(a.prefix, Path(a.sheet), a.out):
        print(p)
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="donorcheck", description="Genetic donor-identity check for sequencing libraries.")
    ap.add_argument("--version", action="version", version=f"donorcheck {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("fingerprint", help="BAM or FASTQ -> <sample>.npz fingerprint")
    src = f.add_mutually_exclusive_group(required=True)
    src.add_argument("--bam", help="GRCh38 alignment (UCSC contig names) of one library")
    src.add_argument("--fastq", nargs="+", help="cDNA reads of one library (10x: read 2); mapped with minimap2 -ax sr")
    f.add_argument("--ref", help="minimap2 index (.mmi) of GRCh38 without alternative contigs (with --fastq)")
    f.add_argument("--sample", required=True, help="sample name; the output is <out>/<sample>.npz")
    f.add_argument("--out", required=True, help="output directory")
    f.add_argument("--run", help="run accession or label stored in the fingerprint (default: input file name)")
    f.add_argument("--threads", type=int, default=8, help="minimap2 threads (default 8)")
    f.add_argument("--keep-bam", action="store_true", help="keep <out>/<sample>.bam made from --fastq")
    f.add_argument("--samtools", help="samtools executable (default: from PATH)")
    f.add_argument("--minimap2", help="minimap2 executable (default: from PATH)")
    f.set_defaults(func=_fingerprint)

    s = sub.add_parser("sra", help="GEO series or SRA runs -> fingerprints of public libraries + sample-sheet template")
    s.add_argument("runs", nargs="*", help="SRA run, experiment or sample accessions (SRR..., SRX..., SRS...)")
    s.add_argument("--gse", nargs="+", help="GEO series accession(s): every sample with runs, and a sheet template from the records")
    s.add_argument("--ref", required=True, help="minimap2 index (.mmi) of GRCh38 without alternative contigs")
    s.add_argument("--out", required=True, help="output directory for <sample>.npz and sheet_template.tsv")
    s.add_argument("--spots", type=int, default=1_000_000, help="spots per library (default 1,000,000)")
    s.add_argument("--all-runs", action="store_true", help="pool every run of a sample (default: its first run)")
    s.add_argument("--threads", type=int, default=8, help="minimap2 threads (default 8)")
    s.add_argument("--api-key", help="NCBI API key (optional; raises the E-utilities request limit)")
    s.add_argument("--fastq-dump", default="fastq-dump", help="fastq-dump executable (SRA Toolkit)")
    s.add_argument("--samtools", help="samtools executable (default: from PATH)")
    s.add_argument("--minimap2", help="minimap2 executable (default: from PATH)")
    s.set_defaults(func=_sra)

    c = sub.add_parser("compare", help="fingerprints -> per-sample and per-pair tables")
    c.add_argument("inputs", nargs="+", help="directories of .npz fingerprints and/or .npz files")
    c.add_argument("--out", required=True, help="output prefix: PREFIX.samples.tsv, PREFIX.pairs.tsv, PREFIX.run.json")
    c.add_argument("--sheet", help="sample sheet; its group column limits pairs to within groups (plus same-person pairs)")
    c.add_argument("--reference", nargs="*", default=[],
                   help="fingerprints of other libraries that join the calibration pool without being reported")
    c.add_argument("--baseline-pool", choices=["run", "group"], default="run",
                   help="partners for each sample's baseline: every fingerprint in the pool (run, default and as the "
                        "original audit) or only the sample's own group (group)")
    c.add_argument("--block", type=int, default=256, help="samples per matrix block (memory ~ 5 MB x block)")
    c.add_argument("--quiet", action="store_true")
    c.set_defaults(func=_compare)

    r = sub.add_parser("report", help="comparison + sample sheet -> findings per group")
    r.add_argument("prefix", help="output prefix of donorcheck compare")
    r.add_argument("--sheet", required=True, help="sample sheet: sample, stated_donor, stated_sex[, group, pool]")
    r.add_argument("--out", help="output prefix (default: the compare prefix)")
    r.set_defaults(func=_report)

    a = ap.parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    sys.exit(main())
