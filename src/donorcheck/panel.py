"""Packaged reference files.

- ``panel.tsv.gz``: the fixed panel of 155,237 SNPs (chrom, 1-based position, ref, alt; GRCh38, UCSC names).
  The row number (0-based) is the panel index stored in every fingerprint.
- ``sexgenes.tsv``: X/Y gametolog and XIST loci (gene, chrom, start, end) whose read counts give the sex call.

The BED file given to ``samtools mpileup -l`` is derived from the panel at run time: one line per panel site
plus the whole of chrM. It is byte-identical to the ``panel.bed`` used by the original pipeline.
"""
from __future__ import annotations

import gzip
import hashlib
from functools import lru_cache
from importlib import resources
from pathlib import Path

from .rules import MT_LENGTH

PANEL_SHA256 = "d5e3f969e40f97e511b578f7cec2d7904f70db8bb1bfa3ff0adc064d76fedc0f"     # uncompressed panel.tsv
PANEL_BED_SHA256 = "d4d87d9d17437c19e15013c61164c3c41269ba517fcb48e25e4d5574841061c9"  # derived BED
SEXGENES_SHA256 = "e6bb8a85c7f529a7a63f6bd61bf356f555099aee4e5827cd30e972ef2204a097"


def _data(name: str) -> bytes:
    return resources.files("donorcheck").joinpath("data", name).read_bytes()


@lru_cache(maxsize=1)
def panel_bytes() -> bytes:
    raw = gzip.decompress(_data("panel.tsv.gz"))
    if hashlib.sha256(raw).hexdigest() != PANEL_SHA256:
        raise RuntimeError("packaged panel.tsv.gz does not match its recorded checksum")
    return raw


@lru_cache(maxsize=1)
def panel_rows() -> tuple[tuple[str, int, str, str], ...]:
    """Panel sites in index order: (chrom, pos, ref, alt)."""
    rows = []
    for line in panel_bytes().decode().splitlines():
        c, p, r, a = line.split()
        rows.append((c, int(p), r, a))
    return tuple(rows)


def panel_size() -> int:
    return len(panel_rows())


@lru_cache(maxsize=1)
def panel_index() -> dict[tuple[str, int], int]:
    """(chrom, pos) -> panel index. Built as in fp_full.py (a repeated site would keep its last index)."""
    return {(c, p): i for i, (c, p, _, _) in enumerate(panel_rows())}


def bed_text() -> str:
    """0-based half-open BED: each panel site, then chrM in full."""
    body = "".join(f"{c}\t{p - 1}\t{p}\n" for c, p, _, _ in panel_rows())
    return body + f"chrM\t0\t{MT_LENGTH}\n"


def write_bed(path: Path) -> Path:
    path = Path(path)
    path.write_text(bed_text())
    return path


@lru_cache(maxsize=1)
def sex_loci() -> tuple[tuple[str, str, int, int], ...]:
    """(gene, chrom, start, end) in file order; the order is kept in the fingerprint."""
    raw = _data("sexgenes.tsv")
    if hashlib.sha256(raw).hexdigest() != SEXGENES_SHA256:
        raise RuntimeError("packaged sexgenes.tsv does not match its recorded checksum")
    out = []
    for line in raw.decode().splitlines():
        if line.strip():
            g, c, s, e = line.split()
            out.append((g, c, int(s), int(e)))
    return tuple(out)
