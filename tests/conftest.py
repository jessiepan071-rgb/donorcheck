"""Synthetic fingerprints with a known donor structure.

Nine simulated people, 16 libraries in two groups:
  group G1: A1 A2 A3 (person A), B1 B2 (person B), C1, D1, MIX1 (a pool of persons E, F, G and H)
  group G2: C2 (person C again), E1, F1, G1, H1, I1 I2 (person I), LOW1 (person C at very low depth)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent))

from donorcheck import panel  # noqa: E402

N_SITES = 4000
LIBRARIES = {  # name: (people, group, sex, expressed share of sites, mean depth)
    "A1": ("A", "G1", "M", 0.8, 25), "A2": ("A", "G1", "M", 0.8, 25), "A3": ("A", "G1", "M", 0.6, 15),
    "B1": ("B", "G1", "F", 0.8, 25), "B2": ("B", "G1", "F", 0.7, 20), "C1": ("C", "G1", "F", 0.8, 25),
    "D1": ("D", "G1", "M", 0.8, 25), "MIX1": ("EFGH", "G1", "mix", 0.9, 40),
    "E1": ("E", "G2", "M", 0.8, 25), "F1": ("F", "G2", "F", 0.8, 25), "G1": ("G", "G2", "M", 0.8, 25),
    "H1": ("H", "G2", "F", 0.8, 25), "I1": ("I", "G2", "M", 0.8, 25), "I2": ("I", "G2", "M", 0.8, 25),
    "LOW1": ("C", "G2", "F", 0.05, 9), "C2": ("C", "G2", "F", 0.8, 25),
}


def simulate(out: Path, seed: int = 7) -> Path:
    rng = np.random.default_rng(seed)
    out.mkdir(parents=True, exist_ok=True)
    sites = np.sort(rng.choice(panel.panel_size(), N_SITES, replace=False)).astype(np.int32)
    freq = rng.beta(0.6, 0.6, N_SITES)
    people = "ABCDEFGHI"
    geno = {p: rng.binomial(2, freq) for p in people}
    cons = rng.integers(0, 4, 16569)
    # each person: 20 private homoplasmic mtDNA variants at the same 40 polymorphic positions pool
    mt_pos = rng.choice(np.arange(600, 16000), 120, replace=False)
    mt_hap = {}
    for p in people:
        h = cons.copy()
        own = rng.choice(mt_pos, 20, replace=False)
        h[own] = (h[own] + 1 + rng.integers(0, 3, len(own))) % 4
        mt_hap[p] = h
    loci = panel.sex_loci()
    for name, (who, _, sex, share, depth) in LIBRARIES.items():
        expressed = rng.random(N_SITES) < share
        dp = np.where(expressed, rng.poisson(depth, N_SITES), 0)
        af = np.mean([geno[p] for p in who], axis=0) / 2
        alt = rng.binomial(dp, af)
        err = rng.binomial(dp - alt, 0.002)                 # a few sequencing errors toward alt
        alt = alt + err
        keep = dp > 0
        mtd = rng.poisson(60 if name != "LOW1" else 3, 16569)
        mt = np.zeros((16569, 4), np.int32)
        for p in who:                                       # equal parts of each person's mtDNA
            share_p = rng.binomial(mtd, 1 / len(who))
            mt[np.arange(16569), mt_hap[p]] += share_p.astype(np.int32)
        sex_reads = {}
        for g, *_ in loci:
            is_y = g.endswith("Y") or g.endswith("Y1") or g in ("UTY", "ZFY", "KDM5D")
            if g == "XIST":
                lam = {"M": 0, "F": 80, "mix": 40}[sex]
            elif is_y:
                lam = {"M": 12, "F": 0, "mix": 6}[sex]
            else:
                lam = 30
            sex_reads[g] = int(rng.poisson(lam)) if name != "LOW1" else 0
        np.savez_compressed(out / f"{name}.npz", mt=mt, nuc_idx=sites[keep], nuc_ref=(dp - alt)[keep].astype(np.int32),
                            nuc_alt=alt[keep].astype(np.int32), sex_genes=np.array(list(sex_reads)),
                            sex_reads=np.array(list(sex_reads.values())), n_mapped=int(dp.sum() * 50), run=f"SIM_{name}", info="simulated")
    return out


@pytest.fixture(scope="session")
def synth(tmp_path_factory) -> Path:
    return simulate(tmp_path_factory.mktemp("fp"))


@pytest.fixture(scope="session")
def groups() -> dict:
    return {k: v[1] for k, v in LIBRARIES.items()}


@pytest.fixture(scope="session")
def claims(groups) -> pd.DataFrame:
    return pd.DataFrame(dict(gsm=list(groups), gse=list(groups.values()), claim_donor="", claim_sex="")).set_index("gsm")
