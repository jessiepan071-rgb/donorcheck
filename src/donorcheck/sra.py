"""Fetch the reads of public libraries straight from the Sequence Read Archive (``donorcheck sra``).

For a GEO series or a list of runs: resolve each GEO sample to its runs (NCBI E-utilities), stream the first N spots of the cDNA read
(the longest read of a spot; ties go to the lower read number) with ``fastq-dump``, fingerprint them, and write a sample-sheet template
from the GEO records for the user to fill. Runs uploaded in genome order (most mapped reads in one 1-Mb bin or in chrM) are detected
after mapping and re-read completely with a per-spot hash selection (splitmix64 of the run number and spot number, the selection used
by the audit), which gives the same spots however the run is read. No download beyond the selected spots is kept on disk."""
from __future__ import annotations

import csv
import io
import json
import re
import subprocess
import tempfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
MASK = (1 << 64) - 1


class SRAError(RuntimeError):
    pass


def _get(url: str, tries: int = 5, timeout: int = 60) -> bytes:
    err = None
    for t in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                data = r.read()
            if data:
                return data
        except Exception as e:              # network errors: retry with back-off
            err = e
        time.sleep(3 * (t + 1))
    raise SRAError(f"no response from {url[:90]} ({err})")


def runinfo(term: str, api_key: str | None = None) -> list[dict]:
    """SRA run table (Run, spots, SampleName = GEO sample, ...) for a GEO series, sample or SRA accession."""
    q = dict(db="sra", term=term, retmax=10000, retmode="json", usehistory="y")
    if api_key:
        q["api_key"] = api_key
    js = json.loads(_get(EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(q)))["esearchresult"]
    if int(js.get("count", 0)) == 0:
        raise SRAError(f"no SRA runs found for {term}")
    f = dict(db="sra", query_key=js["querykey"], WebEnv=js["webenv"], rettype="runinfo", retmode="csv")
    if api_key:
        f["api_key"] = api_key
    rows = list(csv.DictReader(io.StringIO(_get(EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(f)).decode())))
    return [r for r in rows if r.get("Run", "").startswith(("SRR", "ERR", "DRR"))]


def geo_samples(gse: str) -> dict[str, dict]:
    """Title and characteristics of every sample of a GEO series (brief text record)."""
    txt = _get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief").decode(errors="ignore")
    out, cur = {}, None
    for line in txt.splitlines():
        if line.startswith("^SAMPLE"):
            cur = line.split("=", 1)[1].strip(); out[cur] = {"title": "", "characteristics": []}
        elif cur and line.startswith("!Sample_title"):
            out[cur]["title"] = line.split("=", 1)[1].strip()
        elif cur and line.startswith("!Sample_characteristics"):
            out[cur]["characteristics"].append(line.split("=", 1)[1].strip())
    return {g: {"title": v["title"], "characteristics": "; ".join(v["characteristics"])} for g, v in out.items()}


def splitmix64_unit(seed: int, spot: int) -> float:
    """The audit's per-spot uniform number (identical to its C implementation fqsample.c)."""
    z = (seed ^ ((spot * 0x9E3779B97F4A7C15) & MASK)) & MASK
    z = (z + 0x9E3779B97F4A7C15) & MASK
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    z ^= z >> 31
    return (z >> 11) * (1.0 / 9007199254740992.0)


def cdna_read(run: str, fastq_dump: str = "fastq-dump") -> int:
    """Read number of the cDNA read: the longest read of the first 2,000 spots (ties: the lower number)."""
    with tempfile.TemporaryDirectory() as d:
        p = subprocess.run([fastq_dump, "-X", "2000", "--split-files", "-O", d, run], capture_output=True, text=True)
        fs = sorted(Path(d).glob("*.fastq"), key=lambda f: int(f.stem.rsplit("_", 1)[-1]) if "_" in f.stem else 1)
        if p.returncode != 0 or not fs:
            raise SRAError(f"{run}: fastq-dump probe failed ({p.stderr.strip()[-200:]})")
        lens = []
        for f in fs:
            with open(f) as x:
                x.readline(); lens.append(len(x.readline().rstrip()))
        k = max(range(len(fs)), key=lambda i: (lens[i], -i))
        return int(fs[k].stem.rsplit("_", 1)[-1]) if "_" in fs[k].stem else 1


def _stream(cmd: list[str], keep, out_fq: Path, read: int) -> int:
    """Write the records of ``read`` from fastq-dump's '@spot.read' stream for which keep(spot) is true; returns spots kept."""
    n = 0
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20) as p, open(out_fq, "w") as w:
        assert p.stdout is not None
        it = iter(p.stdout)
        for h in it:
            s, q, plus, qual = h, next(it), next(it), next(it)
            spot, _, r = s[1:].strip().partition(".")
            if r and int(r) == read and keep(int(spot)):
                w.write(s); w.write(q); w.write(plus); w.write(qual); n += 1
        if p.wait() != 0:
            raise SRAError(f"fastq-dump ended with code {p.returncode}")
    return n


def first_spots(run: str, n: int, out_fq: Path, read: int, fastq_dump: str = "fastq-dump") -> int:
    cmd = [fastq_dump, "--stdout", "--split-spot", "--defline-seq", "@$si.$ri", "--defline-qual", "+", "-X", str(n), run]
    return _stream(cmd, lambda s: True, out_fq, read)


def hashed_spots(run: str, n: int, total: int, out_fq: Path, read: int, fastq_dump: str = "fastq-dump") -> int:
    """Read the whole run and keep each spot with probability n / total by the audit's per-spot hash."""
    seed, f = int(re.sub(r"\D", "", run)), min(1.0, n / max(total, 1))
    cmd = [fastq_dump, "--stdout", "--split-spot", "--defline-seq", "@$si.$ri", "--defline-qual", "+", run]
    return _stream(cmd, lambda s: splitmix64_unit(seed, s) < f, out_fq, read)


def genome_ordered(bam: Path, samtools: str = "samtools") -> bool:
    """True when most mapped reads sit in one 1-Mb bin or in chrM (a coordinate-sorted upload read from its start)."""
    p = subprocess.run([samtools, "view", "-F", "0x904", str(bam)], capture_output=True, text=True)
    bins, n = {}, 0
    for line in p.stdout.splitlines():
        c = line.split("\t", 4)
        key = "chrM" if c[2] == "chrM" else f"{c[2]}:{int(c[3]) // 1_000_000}"
        bins[key] = bins.get(key, 0) + 1; n += 1
    return n > 0 and max(bins.values()) / n > 0.5
