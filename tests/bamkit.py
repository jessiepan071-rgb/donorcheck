"""A tiny hand-built alignment with known counts at three panel sites, chrM and two sex loci.

Panel sites 0-2 are chr1:629218 A>G, chr1:629241 C>T and chr1:629274 G>A. Reads of 100 bp start at 629200
(offsets 18, 41 and 74). Reads that must not count: mapping quality 10, a duplicate, a base of quality 2,
the inserted bases of an insertion, a supplementary alignment and an unmapped read.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

HEADER = ("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:248956422\n@SQ\tSN:chrX\tLN:156040895\n"
          "@SQ\tSN:chrY\tLN:57227415\n@SQ\tSN:chrM\tLN:16569\n@RG\tID:lib1\tSM:test\n")
EXPECTED = {
    "nuc_idx": [0, 1, 2], "nuc_ref": [7, 6, 7], "nuc_alt": [5, 7, 6],
    "mt_reads": 12, "mt_start": 1001,
    "sex": {"XIST": 5, "RPS4Y1": 3}, "n_mapped": 37,
}


def _seq(s1: str, s2: str, s3: str, start: int = 629200) -> str:
    seq = ["C"] * 100
    for pos, b in ((629218, s1), (629241, s2), (629274, s3)):
        if 0 <= pos - start < 100:
            seq[pos - start] = b
    return "".join(seq)


def records() -> list[str]:
    q = "I" * 100
    r = []

    def add(name, flag, chrom, pos, mapq, cigar, seq, qual=q):
        r.append("\t".join([name, str(flag), chrom, str(pos), str(mapq), cigar, "*", "0", "0", seq, qual, "RG:Z:lib1"]))

    for k in range(6):                                   # s1 ref A, s2 alt T, s3 ref G
        add(f"r{k}", 0, "chr1", 629200, 60, "100M", _seq("A", "T", "G"))
    for k in range(4):                                   # s1 alt G, s2 ref C, s3 alt A; two on the reverse strand
        add(f"s{k}", 16 if k >= 2 else 0, "chr1", 629200, 60, "100M", _seq("G", "C", "A"))
    add("mq10", 0, "chr1", 629200, 10, "100M", _seq("G", "C", "A"))          # mapping quality < 20: not counted
    lowq = q[:18] + "#" + q[19:]
    add("bq2", 0, "chr1", 629200, 60, "100M", _seq("G", "C", "A"), lowq)     # s1 base quality 2: only s2, s3 count
    add("dup", 1024, "chr1", 629200, 60, "100M", _seq("G", "C", "A"))        # duplicate: not counted by mpileup
    ref = _seq("A", "T", "G")
    ins = ref[:42] + "AC" + ref[42:98]                   # 42M 2I 56M: s2 just before the insertion, s3 at read offset 76
    add("ins", 0, "chr1", 629200, 60, "42M2I56M", ins)
    add("start", 0, "chr1", 629218, 60, "100M", _seq("G", "C", "A", start=629218))   # read starts at s1
    mt = ("ACGT" * 25)
    for k in range(12):
        add(f"m{k}", 0, "chrM", 1001, 60, "100M", mt)
    add("mlow", 0, "chrM", 1001, 5, "100M", mt)
    for k in range(5):
        add(f"x{k}", 0, "chrX", 73830000, 60, "100M", "A" * 100)
    add("xq10", 0, "chrX", 73830000, 10, "100M", "A" * 100)
    add("xsup", 2048, "chrX", 73830000, 60, "100M", "A" * 100)
    for k in range(3):
        add(f"y{k}", 0, "chrY", 2850000, 60, "100M", "A" * 100)
    r.append("\t".join(["un", "4", "*", "0", "0", "*", "*", "0", "0", "A" * 100, q]))
    return r


def write_bam(samtools: str, out: Path, sort: bool = False) -> Path:
    sam = out.with_suffix(".sam")
    sam.write_text(HEADER + "\n".join(records()) + "\n")
    if sort:
        subprocess.run([samtools, "sort", "-o", str(out), str(sam)], check=True)
        subprocess.run([samtools, "index", str(out)], check=True)
    else:
        subprocess.run([samtools, "view", "-b", "-o", str(out), str(sam)], check=True)
    return out
