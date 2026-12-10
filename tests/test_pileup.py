import collections
import random
import re

from donorcheck.pileup import count_bases

_INDEL = re.compile(r"[+-](\d+)")


def bases_fp_full(s):
    """bases() of fp_full.py, verbatim: the reference for count_bases."""
    out = collections.Counter()
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "^":
            i += 2
            continue
        if ch in "+-":
            m = _INDEL.match(s, i)
            i = m.end() + int(m.group(1))
            continue
        u = ch.upper()
        if u in "ACGT":
            out[u] += 1
        i += 1
    return tuple(out[b] for b in "ACGT")


def test_examples():
    assert count_bases("AAcc") == (2, 2, 0, 0)
    assert count_bases("^IA$a") == (2, 0, 0, 0)            # start marker with its mapping quality, end marker
    assert count_bases("^AC") == (0, 1, 0, 0)              # the mapping-quality character 'A' is not a base
    assert count_bases("A+2CGT-1aG") == (1, 0, 1, 1)       # inserted CG and deleted a are skipped
    assert count_bases("A+12ACGTACGTACGTc") == (1, 1, 0, 0)
    assert count_bases("*#><NnA") == (1, 0, 0, 0)
    assert count_bases("^^G^+T") == (0, 0, 1, 1)           # '^' and '+' as mapping-quality characters
    assert count_bases("") == (0, 0, 0, 0)


def _random_pileup(rng: random.Random) -> str:
    out = []
    for _ in range(rng.randint(0, 60)):
        r = rng.random()
        if r < 0.1:
            out.append("^" + chr(rng.randint(33, 126)))
        elif r < 0.2:
            seq = "".join(rng.choice("ACGTNacgtn") for _ in range(rng.randint(1, 14)))
            out.append(rng.choice("+-") + str(len(seq)) + seq)
        out.append(rng.choice("ACGTacgtNn*#<>$"))
    return "".join(out)


def test_matches_fp_full_parser():
    rng = random.Random(1)
    for _ in range(20000):
        s = _random_pileup(rng)
        assert count_bases(s) == bases_fp_full(s), s
