import hashlib

from donorcheck import panel


def test_panel_files():
    rows = panel.panel_rows()
    assert len(rows) == 155237
    assert rows[0] == ("chr1", 629218, "A", "G")
    assert all(r in "ACGT" and a in "ACGT" for _, _, r, a in rows)
    assert len(panel.panel_index()) == len(rows)
    assert hashlib.sha256(panel.bed_text().encode()).hexdigest() == panel.PANEL_BED_SHA256
    assert panel.bed_text().endswith("chrM\t0\t16569\n")
    loci = panel.sex_loci()
    assert len(loci) == 15 and loci[7][0] == "XIST"
