"""donorcheck sra: the per-spot hash equals the audit's C implementation; the stream filter keeps the cDNA read of selected spots."""
import sys
from pathlib import Path
from donorcheck.sra import splitmix64_unit, _stream


def test_hash_matches_audit_c_code():
    # values from fqsample.c (seed = run number 8310981): spots 2 and 3 fall below 0.5, spots 1 and 1000 above
    u = [splitmix64_unit(8310981, s) for s in (1, 2, 3, 1000)]
    assert [round(x, 6) for x in u] == [0.684007, 0.275922, 0.013452, 0.68698]


def test_stream_keeps_selected_cdna_reads(tmp_path: Path):
    recs = "".join(f"@{s}.{r}\n{'A' * (26 if r == 1 else 90)}\n+\n{'I' * (26 if r == 1 else 90)}\n" for s in range(1, 6) for r in (1, 2))
    src = tmp_path / "in.fq"; src.write_text(recs)
    out = tmp_path / "out.fq"
    n = _stream([sys.executable, "-c", f"print(open({str(src)!r}).read(), end='')"], lambda s: s % 2 == 1, out, 2)
    assert n == 3
    heads = [l.strip() for l in out.read_text().splitlines()[::4]]
    assert heads == ["@1.2", "@3.2", "@5.2"]
