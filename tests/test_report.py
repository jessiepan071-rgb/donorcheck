import pandas as pd

from donorcheck.compare import compare, write_outputs
from donorcheck.report import write_report

# what a record might state about the synthetic libraries (truth in conftest.LIBRARIES)
SHEET = """sample\tstated_donor\tstated_sex\tgroup\tpool
A1\tdonor1\tM\tG1\t
A2\tdonor2\tM\tG1\t
A3\tdonor1\t\tG1\t
B1\tdonor3\tF\tG1\t
B2\tdonor3\tM\tG1\t
C1\tdonor3\tF\tG1\t
D1\t\tM\tG1\t
MIX1\tdonor4\t\tG1\t
C2\tdonor5\tF\tG2\t
E1\tdonor6\tF\tG2\t
F1\tdonor7\t\tG2\t
G1\tdonor8\t\tG2\t
H1\tdonor9\t\tG2\t
I1\tdonor10\t\tG2\t
I2\t\t\tG2\t
LOW1\tdonor5\t\tG2\ttrue
"""


def test_report(synth, groups, tmp_path):
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(SHEET)
    prefix = str(tmp_path / "cmp")
    write_outputs(prefix, *compare([synth], None, groups))
    paths = write_report(prefix, sheet)
    F = pd.read_csv(paths[0], sep="\t")
    found = {(a, b): f for a, b, f in zip(F.sample_a, F.sample_b, F.finding)}
    assert found[("A1", "A2")] == "stated different, same person"
    assert found[("A2", "A3")] == "stated different, same person"
    assert ("A1", "A3") not in found                                  # stated same, same person: no finding
    assert found[("B1", "C1")] == "stated same, different people"
    assert found[("B2", "C1")] == "stated same, different people"
    assert found[("I1", "I2")] == "unstated, same person"
    assert found[("C1", "C2")] == "same person in two groups"
    flags = pd.read_csv(paths[1], sep="\t").set_index("sample")
    assert bool(flags.loc["B2", "sex_conflict"])                      # stated M, clear female
    assert bool(flags.loc["E1", "sex_conflict"])                      # stated F, clear male
    assert bool(flags.loc["MIX1", "undeclared_mix"])
    assert "A1" not in flags.index
    G = pd.read_csv(paths[2], sep="\t").set_index("group")
    assert G.loc["G1", "stated_diff_same"] == 2 and G.loc["G1", "stated_same_diff"] == 2
    assert G.loc["G1", "cross_group"] == 1 and G.loc["G2", "cross_group"] == 1
    text = paths[3].read_text()
    assert "stated different, same person: A1 [donor1] and A2 [donor2]" in text
    assert "undeclared mixed library: MIX1" in text


def test_stated_pools(synth, groups, tmp_path):
    """Pairs with a stated pool are not evaluated, and a stated pool is not an undeclared mixed library."""
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(SHEET.replace("C2\tdonor5\tF\tG2\t", "C2\tdonor5\tF\tG2\ttrue")
                     .replace("MIX1\tdonor4\t\tG1\t", "MIX1\tdonor4\t\tG1\tyes"))
    prefix = str(tmp_path / "cmp")
    write_outputs(prefix, *compare([synth], None, groups))
    F, flags = (pd.read_csv(p, sep="\t") for p in write_report(prefix, sheet)[:2])
    assert not (F.sample_a.eq("C2") | F.sample_b.eq("C2")).any()
    assert "MIX1" not in set(flags["sample"])
