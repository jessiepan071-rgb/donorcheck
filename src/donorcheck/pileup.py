"""Parsing of ``samtools mpileup`` read-base strings.

mpileup is run without a reference, so every read base is printed as a letter (upper case on the forward
strand, lower case on the reverse). Besides bases the string holds read starts (``^`` followed by one
mapping-quality character), read ends (``$``), deletions (``*``, ``#``), reference skips (``>``, ``<``) and
indels (``+3ACG`` / ``-2TT``) whose sequence belongs to the next position, not this one.

The counts are those of ``bases()`` in fp_full.py: A/C/G/T, both strands merged, read-start markers and
indel sequences skipped, everything else ignored. ``count_bases`` gives the same result faster by
counting whole runs of ordinary characters at once.
"""
from __future__ import annotations

import re

BASES = "ACGT"
_INDEL = re.compile(r"[+-](\d+)")
_SPECIAL = re.compile(r"[\^+-]")


def count_bases(s: str) -> tuple[int, int, int, int]:
    """Read-base string -> (A, C, G, T) counts."""
    counts = [0, 0, 0, 0]
    i, n = 0, len(s)
    while i < n:
        m = _SPECIAL.search(s, i)
        j = m.start() if m else n
        if j > i:                                   # a run without markers: count its bases directly
            chunk = s[i:j]
            for k, b in enumerate(BASES):
                counts[k] += chunk.count(b) + chunk.count(b.lower())
        if m is None:
            break
        if s[j] == "^":                             # read start: skip the marker and its mapping-quality character
            i = j + 2
        else:                                       # indel: skip the sign, the length and that many bases
            mi = _INDEL.match(s, j)
            i = mi.end() + int(mi.group(1))
    return counts[0], counts[1], counts[2], counts[3]
