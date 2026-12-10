"""--fastq path: map simulated reads to a toy chrM and fingerprint them (needs minimap2 and samtools)."""
import gzip
import os
import shutil
import subprocess

import numpy as np
import pytest

from donorcheck.fingerprint import fingerprint_fastq

SAMTOOLS = os.environ.get("DONORCHECK_SAMTOOLS") or shutil.which("samtools")
MINIMAP2 = os.environ.get("DONORCHECK_MINIMAP2") or shutil.which("minimap2")


@pytest.mark.skipif(not (SAMTOOLS and MINIMAP2), reason="needs minimap2 and samtools")
def test_fastq_to_fingerprint(tmp_path):
    rng = np.random.default_rng(3)
    ref = "".join(rng.choice(list("ACGT"), 16569))              # random sequence with the length of GRCh38 chrM
    (tmp_path / "ref.fa").write_text(">chrM\n" + ref + "\n")
    subprocess.run([MINIMAP2, "-x", "sr", "-d", str(tmp_path / "ref.mmi"), str(tmp_path / "ref.fa")], check=True, capture_output=True)
    alt_pos = 5000                                               # 1-based; every read carries another base here
    alt = "ACGT"[("ACGT".index(ref[alt_pos - 1]) + 1) % 4]
    sample = ref[:alt_pos - 1] + alt + ref[alt_pos:]
    starts = rng.integers(100, 16569 - 200, 600)
    fastqs = []
    for part in (0, 1):                                          # two files of one library
        f = tmp_path / f"reads_{part}.fastq.gz"
        with gzip.open(f, "wt") as w:
            for k, s in enumerate(starts[part::2]):
                w.write(f"@r{part}_{k}\n{sample[s:s + 100]}\n+\n{'I' * 100}\n")
        fastqs.append(f)
    out = fingerprint_fastq(fastqs, tmp_path / "ref.mmi", "toy", tmp_path / "fp", threads=2, minimap2=MINIMAP2, samtools=SAMTOOLS)
    fp = np.load(out)
    mt = fp["mt"]
    cover = int(((starts <= alt_pos - 1) & (starts + 100 > alt_pos - 1)).sum())
    assert cover > 0 and mt[alt_pos - 1, "ACGT".index(alt)] == cover and mt[alt_pos - 1].sum() == cover
    assert int(fp["n_mapped"]) == len(starts)
    assert mt.sum() == 100 * len(starts)
    assert len(fp["nuc_idx"]) == 0
    assert not (tmp_path / "fp" / "toy.bam").exists()           # intermediate BAM removed
