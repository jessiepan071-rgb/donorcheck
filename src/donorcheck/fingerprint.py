"""One sequencing library -> one fingerprint file (``<sample>.npz``).

The steps are those of ``fingerprint()`` in fp_full.py:

1. ``samtools mpileup -l <panel BED + chrM> -q 20 -Q 20 -d 2000 -B`` over the coordinate-sorted BAM;
2. per chrM position, A/C/G/T counts (16569 x 4); per covered panel site, its panel index and the counts of
   the panel's ref and alt bases;
3. per sex locus, ``samtools view -c -F 2308 -q 20`` read counts, and the total of mapped primary reads.

The npz layout is unchanged, so fingerprints made by either program can be compared together:
``mt`` (int32, 16569 x 4), ``nuc_idx`` / ``nuc_ref`` / ``nuc_alt`` (int32), ``sex_genes`` (str),
``sex_reads`` (int64), ``n_mapped`` (int), ``run`` and ``info`` (str).

From FASTQ, the reads are first mapped as in the original pipeline: ``minimap2 -ax sr`` against GRCh38
(no alternative contigs, UCSC names), then ``samtools sort``. Give the cDNA read only (for 10x Genomics
libraries, read 2); several files of one library are mapped together as single-end reads.
"""
from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from . import panel
from .pileup import BASES, count_bases
from .rules import EXCLUDE_FLAGS, GRCH38_LENGTHS, MAX_DEPTH, MIN_BASEQ, MIN_MAPQ, MT_LENGTH

_SAFE_ID = re.compile(r"^[A-Za-z0-9._-]+$")


class FingerprintError(RuntimeError):
    pass


def _tool(name: str, given: str | None) -> str:
    exe = given or shutil.which(name)
    if not exe:
        raise FingerprintError(f"{name} not found; install it or pass --{name} PATH")
    return exe


def _run(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        raise FingerprintError(f"command failed ({r.returncode}): {' '.join(cmd)}\n{r.stderr.strip()[-2000:]}")
    return r


def check_header(samtools: str, bam: Path) -> dict:
    """Read the BAM header and stop early on inputs the panel cannot be applied to.

    The panel uses GRCh38 coordinates with UCSC contig names. Any panel contig present in the header must
    have its GRCh38 length (this catches hg19/GRCh37 alignments), and at least one must be present
    (this catches Ensembl-style names such as '1' and 'MT'). A BAM whose read groups name more than one
    sample (SM) holds several libraries and is refused: mpileup would report them as separate samples.
    """
    hdr = _run([samtools, "view", "-H", str(bam)]).stdout
    lengths, samples, sort_order = {}, set(), None
    for line in hdr.splitlines():
        f = line.split("\t")
        tags = dict(x.split(":", 1) for x in f[1:] if ":" in x)
        if f[0] == "@SQ":
            lengths[tags.get("SN")] = int(tags.get("LN", 0))
        elif f[0] == "@RG" and "SM" in tags:
            samples.add(tags["SM"])
        elif f[0] == "@HD":
            sort_order = tags.get("SO")
    shared = [c for c in GRCH38_LENGTHS if c in lengths]
    if not shared:
        raise FingerprintError(f"{bam}: no GRCh38 UCSC contig (chr1..chr22, chrX, chrY, chrM) in the header; "
                               "the panel needs GRCh38 alignments with UCSC names")
    wrong = [f"{c} ({lengths[c]} bp, GRCh38 {GRCH38_LENGTHS[c]})" for c in shared if lengths[c] != GRCH38_LENGTHS[c]]
    if wrong:
        raise FingerprintError(f"{bam}: contig lengths are not GRCh38: " + ", ".join(wrong))
    if len(samples) > 1:
        raise FingerprintError(f"{bam}: read groups name {len(samples)} samples ({', '.join(sorted(samples))}); "
                               "fingerprint one library per BAM")
    return dict(contigs=lengths, sort_order=sort_order)


def _own_index(samtools: str, bam: Path, tmp: Path) -> Path | None:
    """None when the BAM has an index next to it; otherwise build one in ``tmp`` and return its path."""
    for cand in (Path(str(bam) + ".bai"), Path(str(bam) + ".csi"), bam.with_suffix(".bai"), bam.with_suffix(".csi")):
        if cand.exists():
            return None
    idx = tmp / "input.bam.bai"
    _run([samtools, "index", "-o", str(idx), str(bam)])
    return idx


def _count_reads(samtools: str, bam: Path, idx: Path | None, opts: list[str], region: str | None = None) -> int:
    """samtools view -c -F 2308 [opts] BAM [region]: primary mapped reads (in the region)."""
    cmd = [samtools, "view", "-c", "-F", str(EXCLUDE_FLAGS), *opts]
    cmd += ["-X", str(bam), str(idx)] if idx else [str(bam)]
    if region:
        cmd.append(region)
    return int(_run(cmd).stdout.strip() or 0)


def fingerprint_bam(bam: Path, sample: str, out_dir: Path, *, run: str | None = None, info: str | None = None,
                    samtools: str | None = None) -> Path:
    """Fingerprint one coordinate-sorted BAM and write ``out_dir/<sample>.npz``; returns its path."""
    bam, out_dir = Path(bam), Path(out_dir)
    if not _SAFE_ID.match(sample):
        raise FingerprintError(f"sample id {sample!r}: use letters, digits, '.', '_' or '-' only")
    if not bam.exists():
        raise FingerprintError(f"{bam}: no such file")
    st = _tool("samtools", samtools)
    out_dir.mkdir(parents=True, exist_ok=True)
    hdr = check_header(st, bam)
    run = run if run is not None else bam.name
    pidx, rows = panel.panel_index(), panel.panel_rows()

    with tempfile.TemporaryDirectory(prefix="donorcheck_") as td:
        tmp = Path(td)
        if hdr["sort_order"] != "coordinate":                       # mpileup and region counts need sorted input
            sorted_bam = tmp / "sorted.bam"
            _run([st, "sort", "-o", str(sorted_bam), str(bam)])
            bam = sorted_bam
        idx = _own_index(st, bam, tmp)
        bed = panel.write_bed(tmp / "panel.bed")

        # 1-2. pileup over the panel sites and chrM
        mt = np.zeros((MT_LENGTH, 4), np.int32)
        ni, nr, na = [], [], []
        cmd = [st, "mpileup", "-l", str(bed), "-q", str(MIN_MAPQ), "-Q", str(MIN_BASEQ), "-d", str(MAX_DEPTH), "-B", str(bam)]
        err_file = tmp / "mpileup.err"
        with open(err_file, "w") as err, subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err, text=True) as pl:
            for line in pl.stdout:
                c, p, _, dp, s = line.split("\t")[:5]
                if dp == "0":
                    continue
                k = count_bases(s)
                if c == "chrM":
                    mt[int(p) - 1] = k
                else:
                    i = pidx.get((c, int(p)))
                    if i is None:
                        continue
                    ni.append(i)
                    nr.append(k[BASES.index(rows[i][2])])
                    na.append(k[BASES.index(rows[i][3])])
        if pl.returncode != 0:
            raise FingerprintError(f"samtools mpileup failed ({pl.returncode}): {err_file.read_text().strip()[-2000:]}")

        # 3. reads at the sex loci and in total
        sex = {}
        for g, c, s0, s1 in panel.sex_loci():
            sex[g] = _count_reads(st, bam, idx, ["-q", str(MIN_MAPQ)], f"{c}:{s0}-{s1}")
        n_mapped = _count_reads(st, bam, idx, [])

    out = out_dir / f"{sample}.npz"
    np.savez_compressed(out, mt=mt, nuc_idx=np.array(ni, np.int32), nuc_ref=np.array(nr, np.int32),
                        nuc_alt=np.array(na, np.int32), sex_genes=np.array(list(sex)), sex_reads=np.array(list(sex.values())),
                        n_mapped=n_mapped, run=run, info=info if info is not None else "from bam")
    return out


def map_fastq(fastqs: list[Path], ref_mmi: Path, out_bam: Path, *, threads: int = 8, minimap2: str | None = None,
              samtools: str | None = None) -> Path:
    """Map cDNA reads single-end with ``minimap2 -ax sr`` and write a sorted, indexed BAM."""
    mm, st = _tool("minimap2", minimap2), _tool("samtools", samtools)
    fastqs = [Path(f) for f in fastqs]
    for f in fastqs:
        if not f.exists():
            raise FingerprintError(f"{f}: no such file")
    if not Path(ref_mmi).exists():
        raise FingerprintError(f"{ref_mmi}: no such file")
    # one query stream: with two query files minimap2 would treat them as read 1 and read 2 of pairs
    feeder = subprocess.Popen(["cat", *map(str, fastqs)], stdout=subprocess.PIPE)
    mapper = subprocess.Popen([mm, "-t", str(threads), "-ax", "sr", str(ref_mmi), "-"], stdin=feeder.stdout,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    feeder.stdout.close()
    sorter = subprocess.Popen([st, "sort", "-@", "2", "-m", "768M", "-o", str(out_bam), "-"], stdin=mapper.stdout,
                              stderr=subprocess.PIPE)
    mapper.stdout.close()
    sort_err = sorter.communicate()[1]
    map_err = mapper.stderr.read()
    mapper.wait()
    feeder.wait()
    if feeder.returncode or mapper.returncode or sorter.returncode:
        raise FingerprintError("mapping failed:\n" + map_err.decode(errors="replace")[-1500:] + sort_err.decode(errors="replace")[-500:])
    _run([st, "index", str(out_bam)])
    return Path(out_bam)


def fingerprint_fastq(fastqs: list[Path], ref_mmi: Path, sample: str, out_dir: Path, *, run: str | None = None,
                      threads: int = 8, keep_bam: bool = False, minimap2: str | None = None,
                      samtools: str | None = None) -> Path:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    bam = out_dir / f"{sample}.bam"
    map_fastq(fastqs, ref_mmi, bam, threads=threads, minimap2=minimap2, samtools=samtools)
    try:
        return fingerprint_bam(bam, sample, out_dir, run=run if run is not None else Path(fastqs[0]).name,
                               info="from fastq", samtools=samtools)
    finally:
        if not keep_bam:
            bam.unlink(missing_ok=True)
            Path(str(bam) + ".bai").unlink(missing_ok=True)
