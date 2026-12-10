import numpy as np
import pandas as pd

from donorcheck.compare import compare
from oracle_06 import original_compare

PAIR_COLS = ["nuc_sites", "opposite_hom", "opp_rate", "p_same", "nuclear", "mt_compared", "mt_informative", "mt_discordant", "mt", "identity"]
SAMPLE_COLS = ["run", "info", "n_mapped", "mt_mean_depth", "mt_called", "panel_dp8", "x_reads", "y_reads", "xist", "y_frac",
               "obs_sex", "base_rate", "library"]


def _equal(a: pd.Series, b: pd.Series) -> bool:
    a, b = a.reset_index(drop=True), b.reset_index(drop=True)
    return bool(((a == b) | (a.isna() & b.isna())).all())


def test_matches_original_rules(synth, groups, claims):
    S, P, _ = compare([synth], None, groups)
    OS, OP = original_compare(synth, claims)
    assert list(P.sample_a) == list(OP.gsm_a) and list(P.sample_b) == list(OP.gsm_b)
    for c in PAIR_COLS:
        assert _equal(P[c], OP[c]), c
    assert list(S["sample"]) == list(OS.gsm)
    for c in SAMPLE_COLS:
        assert _equal(S[c], OS[c]), c


def test_known_structure(synth, groups):
    S, P, info = compare([synth], None, groups)
    call = {(a, b): i for a, b, i in zip(P.sample_a, P.sample_b, P.identity)}
    for a, b in [("A1", "A2"), ("A1", "A3"), ("B1", "B2"), ("I1", "I2"), ("C1", "C2")]:
        assert call[(a, b)] == "same", (a, b)
    assert call[("A1", "B1")] == "different"
    lib = dict(zip(S["sample"], S.library))
    assert lib["MIX1"] == "mixed" and lib["LOW1"] == "uncalibrated" and lib["A1"] == "single"
    sex = dict(zip(S["sample"], S.obs_sex))
    assert sex["A1"] == "male" and sex["B1"] == "female" and sex["LOW1"] == "low reads"
    # C1 (G1) and C2 (G2) are reported although they are in different groups: same person
    assert ("C1", "C2") in call
    assert not any((a, b) == ("A1", "E1") for a, b in call)          # different groups, different people
    assert info["pairs_screened"] == len(S) * (len(S) - 1) // 2


def test_reference_pool_reproduces_full_run(synth, groups):
    """Reporting a subset with the rest as --reference gives the same calls as comparing everything."""
    S, P, _ = compare([synth], None, groups)
    sub = [synth / f"{n}.npz" for n in ("A1", "A2", "A3", "B1", "B2", "C1", "D1", "MIX1")]       # group G1
    S2, P2, info = compare(sub, [synth], groups)
    assert info["pool_fingerprints"] == len(S) and info["input_fingerprints"] == len(sub)
    keep = P.sample_a.isin(S2["sample"]) | P.sample_b.isin(S2["sample"])
    ref = P[keep].reset_index(drop=True)
    assert list(zip(ref.sample_a, ref.sample_b)) == list(zip(P2.sample_a, P2.sample_b))
    for c in PAIR_COLS:
        assert _equal(ref[c], P2[c]), c
    assert P2.reference_pair.sum() == 1                               # C1 ~ C2, C2 given only as reference
    s = S.set_index("sample").loc[S2["sample"]]
    assert np.array_equal(s.base_rate.to_numpy(), S2.base_rate.to_numpy(), equal_nan=True)


def test_reduced_pool_changes_calibration(synth, groups):
    """With too few partners the baseline is undefined: calibration is a property of the pool."""
    sub = [synth / f"{n}.npz" for n in ("A1", "A2", "B1", "C1", "D1")]
    S, P, _ = compare(sub, None, groups)
    assert S.library.eq("uncalibrated").all()
    assert not P.nuclear.eq("same").any()


def test_group_baseline(synth, groups):
    S, _, _ = compare([synth], None, groups, baseline_pool="group")
    assert (S.partners <= 7).all()                                    # 8 libraries per group: < 10 partners
    assert S.library.eq("uncalibrated").all()
