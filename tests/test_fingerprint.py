import os
import shutil

import numpy as np
import pytest

import bamkit
from donorcheck.fingerprint import FingerprintError, check_header, fingerprint_bam

SAMTOOLS = os.environ.get("DONORCHECK_SAMTOOLS") or shutil.which("samtools")
needs_samtools = pytest.mark.skipif(not SAMTOOLS, reason="samtools not available (set DONORCHECK_SAMTOOLS)")


@needs_samtools
@pytest.mark.parametrize("sort", [False, True])
def test_known_counts(tmp_path, sort):
    bam = bamkit.write_bam(SAMTOOLS, tmp_path / "test.bam", sort=sort)
    out = fingerprint_bam(bam, "test", tmp_path / "fp", samtools=SAMTOOLS)
    f = np.load(out)
    e = bamkit.EXPECTED
    assert f["nuc_idx"].tolist() == e["nuc_idx"]
    assert f["nuc_ref"].tolist() == e["nuc_ref"] and f["nuc_alt"].tolist() == e["nuc_alt"]
    mt = f["mt"]
    assert mt.shape == (16569, 4) and mt.dtype == np.int32
    start = e["mt_start"] - 1
    for k in range(100):
        assert mt[start + k, k % 4] == e["mt_reads"] and mt[start + k].sum() == e["mt_reads"]
    assert mt.sum() == 100 * e["mt_reads"]
    sex = dict(zip(f["sex_genes"].tolist(), f["sex_reads"].tolist()))
    assert len(sex) == 15 and all(sex[g] == e["sex"].get(g, 0) for g in sex)
    assert int(f["n_mapped"]) == e["n_mapped"]
    assert str(f["run"]) == "test.bam"


@needs_samtools
def test_header_checks(tmp_path):
    sam = tmp_path / "hg19.sam"
    sam.write_text("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:249250621\n")
    with pytest.raises(FingerprintError, match="not GRCh38"):
        check_header(SAMTOOLS, sam)
    sam.write_text("@HD\tVN:1.6\n@SQ\tSN:1\tLN:248956422\n@SQ\tSN:MT\tLN:16569\n")
    with pytest.raises(FingerprintError, match="UCSC"):
        check_header(SAMTOOLS, sam)
    sam.write_text("@HD\tVN:1.6\n@SQ\tSN:chrM\tLN:16569\n@RG\tID:a\tSM:x\n@RG\tID:b\tSM:y\n")
    with pytest.raises(FingerprintError, match="2 samples"):
        check_header(SAMTOOLS, sam)


def test_bad_sample_id(tmp_path):
    with pytest.raises(FingerprintError, match="sample id"):
        fingerprint_bam(tmp_path / "x.bam", "a/b", tmp_path)
