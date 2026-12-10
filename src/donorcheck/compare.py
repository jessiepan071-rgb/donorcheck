"""Fingerprints -> per-sample and per-pair tables.

This is the comparison step of the donor-identity audit (``06_compare_full.py``), with its rules unchanged
(values in ``rules.py``):

Nuclear panel. A site is compared between two samples when both have >= 8 ref + alt reads and at least one
has alt allele fraction (AF) >= 0.3. An opposite homozygote is a compared site where one sample has AF <= 0.05
and the other AF >= 0.95. The opposite-homozygote rate is their number over the compared sites.

Calibration. A sample's baseline is the median rate against every partner in the calibration pool with
>= 300 compared sites (at least 10 such partners, else the sample is uncalibrated). Most partners are other
people, so the baseline estimates the rate between this library and an unrelated person. A library that is
not one diploid person (pool, hashtag mix, contamination) has few clean homozygotes: baseline < 2% marks it
as mixed, and its pairs get no nuclear call.

Nuclear call, in this order: "same" when the pair has >= 300 sites, neither sample is mixed, the lower of
the two baselines is >= 2%, the rate is < 0.5% and the binomial lower tail P(X <= observed | sites,
0.5 x lower baseline) is below 0.05 / (number of pairs in the pool); otherwise "mixed library", "low sites"
(< 300 sites), "uncalibrated" (neither sample has a baseline), "different" (rate >= 1%) or "ambiguous".

mtDNA. A sample calls a chrM position at depth >= 10 and major-allele fraction >= 0.9. Informative positions
are those where some sample in the pool is homoplasmic (depth >= 20, AF >= 0.9) for an allele other than the
pool consensus, outside known artefact windows. A pair is "same" with 0 discordant calls at >= 8 positions
where either sample differs from the consensus, "different" with >= 2 discordant calls, else "unresolved".

Identity: "conflict" (nuclear same, mtDNA different), "same" (nuclear same), "different" (either layer
different), "same (mtDNA only)" (mtDNA same), else "unresolved".

Sex: Y fraction = Y / (X + Y) gametolog reads (XIST excluded), called when X + Y >= 20 reads:
male >= 0.15, female <= 0.03, otherwise unclear.

Calibration pool. The baseline, the mtDNA consensus and informative positions, and the number of pairs in
the multiple-testing correction are properties of the whole set of fingerprints compared together, as in
the original run. ``reference`` fingerprints join that pool without being reported (except when one is the
same person as an input sample). ``baseline_pool="group"`` instead takes baseline partners only from the
sample's own group; see README.

Numerical note: the original kept rates and P values in float32. The same dtypes are used here, so rates,
baselines and P values are bit-identical to it; all counts are exact integers.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import binom

from . import __version__, panel
from . import rules as R
from .rules import MT_LENGTH

F32 = np.float32


@dataclass
class Sample:
    """What the comparison needs from one fingerprint."""
    name: str
    is_input: bool
    cov: np.ndarray          # panel indices with ref + alt >= 8
    low: np.ndarray          # covered, alt AF < 0.3 (covered but not "variant" in this sample)
    hom_ref: np.ndarray      # covered, alt AF <= 0.05
    hom_alt: np.ndarray      # covered, alt AF >= 0.95
    mt_call: np.ndarray      # bool, chrM position called (depth >= 10, major AF >= 0.9)
    mt_homo: np.ndarray      # bool, homoplasmic at depth >= 20 (major AF >= 0.9)
    mt_major: np.ndarray     # int8, major allele (A, C, G, T = 0..3)
    meta: dict = field(default_factory=dict)


def _panel_width(idx_max: int) -> int:
    n = panel.panel_size()
    if idx_max >= n:
        raise ValueError(f"fingerprint has panel index {idx_max}, beyond the {n}-site panel")
    return n


def load_sample(path: Path, is_input: bool) -> Sample:
    with np.load(path) as f:
        d = {k: f[k] for k in f.files}
    idx = d["nuc_idx"]
    width = _panel_width(int(idx.max()) if len(idx) else 0)
    ref = np.zeros(width, np.int32)
    alt = np.zeros(width, np.int32)
    ref[idx] = d["nuc_ref"]
    alt[idx] = d["nuc_alt"]
    dp = ref + alt
    af = (alt / np.maximum(dp, 1)).astype(np.float32)
    cov = dp >= R.SITE_MIN_DEPTH
    low = cov & ~(af >= F32(R.SITE_MIN_ALT_AF))
    hom_ref = cov & (af <= F32(R.HOM_REF_MAX_AF))
    hom_alt = cov & (af >= F32(R.HOM_ALT_MIN_AF))

    mt = d["mt"].astype(np.int64)
    depth = mt.sum(1)
    major = mt.argmax(1)
    frac = mt.max(1) / np.maximum(depth, 1)
    mt_call = (depth >= R.MT_CALL_DEPTH) & (frac >= R.MT_CALL_AF)
    mt_homo = (depth >= R.MT_POLY_DEPTH) & (frac >= R.MT_POLY_AF)

    sex = dict(zip((str(g) for g in d["sex_genes"]), (np.int64(v) for v in d["sex_reads"])))
    y = sum(v for g, v in sex.items() if g.endswith("Y") or g.endswith("Y1") or g in R.Y_GENES_EXTRA)
    x = sum(v for g, v in sex.items() if g not in R.NON_GAMETOLOG) - y
    yf = np.float64(y / (x + y)) if x + y >= R.SEX_MIN_READS else np.nan
    obs = ("male" if yf >= R.MALE_MIN_YFRAC else "female" if yf <= R.FEMALE_MAX_YFRAC
           else "unclear" if yf == yf else "low reads")
    # rounding as in the original: numpy's round for numpy scalars (it can differ from Python's in the last digit)
    meta = dict(run=str(d["run"]), info=str(d["info"]), n_mapped=int(d["n_mapped"]),
                mt_mean_depth=float(np.round(depth.mean(), 1)), panel_dp8=int(cov.sum()),
                x_reads=int(x), y_reads=int(y), xist=int(sex.get("XIST", 0)), y_frac=float(np.round(yf, 3)), obs_sex=obs)
    return Sample(Path(path).stem, is_input, np.flatnonzero(cov).astype(np.int32), np.flatnonzero(low).astype(np.int32),
                  np.flatnonzero(hom_ref).astype(np.int32), np.flatnonzero(hom_alt).astype(np.int32),
                  mt_call, mt_homo, major.astype(np.int8), meta)


def find_npz(paths: list[Path]) -> list[Path]:
    out = []
    for p in map(Path, paths):
        if p.is_dir():
            out += sorted(p.glob("*.npz"))
        elif p.suffix == ".npz" and p.exists():
            out.append(p)
        else:
            raise FileNotFoundError(f"{p}: not a directory or .npz file")
    return out


# ------------------------------------------------------------------------------------------------
# nuclear counts for many pairs: dense 0/1 float32 blocks multiplied with BLAS (exact for counts < 2**24)

class _Blocks:
    """Builds dense indicator blocks (samples x compared columns) on demand."""

    def __init__(self, samples: list[Sample]):
        cols = np.unique(np.concatenate([s.cov for s in samples])) if samples else np.zeros(0, np.int32)
        self.lookup = np.full(panel.panel_size(), -1, np.int64)
        self.lookup[cols] = np.arange(len(cols))
        self.width = len(cols)

    def dense(self, samples: list[Sample], attr: str) -> np.ndarray:
        m = np.zeros((len(samples), self.width), np.float32)
        for r, s in enumerate(samples):
            m[r, self.lookup[getattr(s, attr)]] = 1
        return m


def pair_counts(rows: list[Sample], pool: list[Sample], block: int = 256) -> tuple[np.ndarray, np.ndarray]:
    """Compared sites and opposite homozygotes for every (row, pool) combination, as int32 matrices.

    sites    = |covered in both| - |covered in both with alt AF < 0.3 in both|
             (= sites covered in both where at least one sample has AF >= 0.3)
    opposite = |hom-ref in row and hom-alt in partner| + |hom-alt in row and hom-ref in partner|
    When rows and pool are the same list, only blocks on or above the diagonal are computed.
    """
    bl = _Blocks(pool)
    sym = rows is pool
    kinds = ("cov", "low", "hom_ref", "hom_alt")
    sites = np.zeros((len(rows), len(pool)), np.int32)
    opp = np.zeros_like(sites)
    for a in range(0, len(rows), block):
        cov_a, low_a, h0_a, h1_a = (bl.dense(rows[a:a + block], k) for k in kinds)
        for b in range(a if sym else 0, len(pool), block):
            cov_b, low_b, h0_b, h1_b = (bl.dense(pool[b:b + block], k) for k in kinds)
            sites[a:a + block, b:b + block] = np.rint(cov_a @ cov_b.T - low_a @ low_b.T)
            opp[a:a + block, b:b + block] = np.rint(h0_a @ h1_b.T + h1_a @ h0_b.T)
            if sym and b != a:
                sites[b:b + block, a:a + block] = sites[a:a + block, b:b + block].T
                opp[b:b + block, a:a + block] = opp[a:a + block, b:b + block].T
    return sites, opp


def opposite_rate(sites: np.ndarray, opp: np.ndarray) -> np.ndarray:
    """Opposite-homozygote rate in float32, NaN without compared sites (as in the original)."""
    n, o = sites.astype(np.float32), opp.astype(np.float32)
    return np.where(n > 0, o / np.maximum(n, F32(1)), F32(np.nan)).astype(np.float32)


def _same_group(grp: np.ndarray, rows: np.ndarray) -> np.ndarray:
    """rows x pool mask: partner in the same (non-empty) group."""
    g = grp[rows][:, None]
    return (g == grp[None, :]) & (g != None)  # noqa: E711  (element-wise test on an object array)


def baselines(sites: np.ndarray, rate: np.ndarray, row_pos: np.ndarray, partner_ok: np.ndarray | None = None) -> np.ndarray:
    """Median rate against partners with >= 300 sites (float32 median, stored as float64; NaN if < 10 partners).

    row_pos[k] is the pool position of row k (excluded from its own partners); partner_ok, if given, is a
    boolean (rows x pool) mask restricting partners further (``--baseline-pool group``).
    """
    base = np.full(len(row_pos), np.nan)
    for k, pos in enumerate(row_pos):
        m = sites[k] >= R.MIN_SITES
        m[pos] = False
        if partner_ok is not None:
            m &= partner_ok[k]
        if m.sum() >= R.MIN_PARTNERS:
            base[k] = np.median(rate[k][m])
    return base


# ------------------------------------------------------------------------------------------------

def compare(inputs: list[Path], reference: list[Path] | None = None, groups: dict[str, str] | None = None,
            baseline_pool: str = "run", block: int = 256, progress=None) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Compare fingerprints; returns (samples table, pairs table, run summary).

    inputs     npz files of the samples to report on.
    reference  npz files that only join the calibration pool (reported only in same-person pairs).
    groups     sample -> group (e.g. series). With groups, pairs are reported within a group plus any pair
               called the same person; without, every pair of input samples is reported.
    baseline_pool  "run" (default, as the original): baseline partners are every other sample in the pool.
                   "group": only samples of the same group (groups required).
    """
    say = progress or (lambda *_: None)
    if baseline_pool not in ("run", "group"):
        raise ValueError("baseline_pool must be 'run' or 'group'")
    if baseline_pool == "group" and not groups:
        raise ValueError("baseline_pool='group' needs sample groups (--sheet with a group column)")
    groups = groups or {}

    # the pool, in the original's order: fingerprints sorted by file name (inputs win over duplicates)
    paths = {p.name: (p, True) for p in find_npz(inputs)}
    for p in find_npz(reference or []):
        paths.setdefault(p.name, (p, False))
    if not any(inp for _, inp in paths.values()):
        raise ValueError("no input fingerprints")
    say(f"loading {len(paths)} fingerprints")
    pool = [load_sample(p, inp) for name, (p, inp) in sorted(paths.items())]
    n = len(pool)
    names = [s.name for s in pool]
    if len(set(names)) != n:
        raise ValueError("two fingerprints share a sample name")
    grp = np.array([groups.get(s, None) for s in names], dtype=object)
    inp = np.flatnonzero([s.is_input for s in pool])
    n_pairs = n * (n - 1) // 2                                   # pairs screened in the pool (Bonferroni)
    alpha = R.FAMILY_ALPHA / n_pairs if n_pairs else np.nan

    # mtDNA consensus and informative positions over the pool
    call = np.stack([s.mt_call for s in pool])
    major = np.stack([s.mt_major for s in pool])
    homo = np.stack([s.mt_homo for s in pool])
    votes = np.stack([(call & (major == b)).sum(0) for b in range(4)], 1)
    cons = np.where(call.any(0), votes.argmax(1), -1)
    art = np.zeros(MT_LENGTH, bool)
    for s0, e0 in R.MT_ARTEFACT_WINDOWS:
        art[s0 - 1:e0] = True
    poly = ~art & (homo & (major != cons[None])).any(0)
    del votes, homo

    # nuclear counts: input samples against the whole pool
    say(f"nuclear counts: {len(inp)} input x {n} pool fingerprints")
    rows = pool if len(inp) == n else [pool[i] for i in inp]
    sites, opp = pair_counts(rows, pool, block)
    rate = opposite_rate(sites, opp)
    partner_ok = _same_group(grp, inp) if baseline_pool == "group" else None
    base = np.full(n, np.nan)
    base[inp] = baselines(sites, rate, inp, partner_ok)

    # candidate pairs: input-input (each once, in pool order) and input-reference
    ii, jj = np.meshgrid(np.arange(len(inp)), np.arange(n), indexing="ij")
    a_pos, b_pos = inp[ii.ravel()], jj.ravel()
    keep = (a_pos < b_pos) | ~np.isin(b_pos, inp)
    keep &= a_pos != b_pos
    rk, b_pos = ii.ravel()[keep], b_pos[keep]
    a_pos = inp[rk]
    n_c = sites[rk, b_pos]
    o_c = opp[rk, b_pos]
    r_c = rate[rk, b_pos]

    # reference partners that could be the same person need their own baselines
    maybe = (~np.isin(b_pos, inp)) & (n_c >= R.MIN_SITES) & (r_c < F32(R.SAME_MAX_RATE))
    refs = np.unique(b_pos[maybe])
    if len(refs):
        say(f"baselines for {len(refs)} reference fingerprints")
        rs, ro = pair_counts([pool[j] for j in refs], pool, block)
        ok_ref = _same_group(grp, refs) if baseline_pool == "group" else None
        base[refs] = baselines(rs, opposite_rate(rs, ro), refs, ok_ref)

    # nuclear calls
    ba, bb = base[a_pos], base[b_pos]
    bmin = np.fmin(ba, bb)
    mixed = (ba < R.MIXED_BASELINE) | (bb < R.MIXED_BASELINE)
    cal = n_c >= R.MIN_SITES
    ok = cal & ~mixed & (bmin >= R.MIXED_BASELINE)
    p_same = np.ones(len(n_c), np.float32)
    p_same[ok] = binom.cdf(o_c[ok].astype(np.float32), n_c[ok].astype(np.float32), R.NULL_RATE_FRACTION * bmin[ok])
    same = ok & (r_c < F32(R.SAME_MAX_RATE)) & (p_same < F32(alpha))

    # pairs to report
    in_ref = ~np.isin(b_pos, inp)
    if groups:
        within = (grp[a_pos] == grp[b_pos]) & (grp[a_pos] != None)  # noqa: E711
        report = (~in_ref & within) | same
    else:
        report = ~in_ref | same
    sel = np.flatnonzero(report)
    lo, hi = np.minimum(a_pos[sel], b_pos[sel]), np.maximum(a_pos[sel], b_pos[sel])
    sel = sel[np.lexsort((hi, lo))]                              # the original's row order

    nuclear = np.select(
        [same[sel], mixed[sel], n_c[sel] < R.MIN_SITES, np.isnan(bmin[sel]), r_c[sel] >= F32(R.DIFFERENT_MIN_RATE)],
        ["same", "mixed library", "low sites", "uncalibrated", "different"], "ambiguous")

    # mtDNA per reported pair
    pa, pb = a_pos[sel], b_pos[sel]
    mt_cmp = np.zeros(len(sel), int)
    mt_inf = np.zeros(len(sel), int)
    mt_dis = np.zeros(len(sel), int)
    for c0 in range(0, len(sel), 2000):
        x, y = pa[c0:c0 + 2000], pb[c0:c0 + 2000]
        q = call[x] & call[y] & poly
        mt_cmp[c0:c0 + 2000] = q.sum(1)
        mt_inf[c0:c0 + 2000] = (q & ((major[x] != cons) | (major[y] != cons))).sum(1)
        mt_dis[c0:c0 + 2000] = (q & (major[x] != major[y])).sum(1)
    mt = np.where((mt_dis == 0) & (mt_inf >= R.MT_SAME_MIN_INFORMATIVE), "same",
                  np.where(mt_dis >= R.MT_DIFFERENT_MIN_DISCORDANT, "different", "unresolved"))

    # orientation: sample_a comes first in the pool order
    lo, hi = np.minimum(pa, pb), np.maximum(pa, pb)
    P = pd.DataFrame(dict(
        sample_a=[names[i] for i in lo], group_a=[grp[i] for i in lo],
        sample_b=[names[i] for i in hi], group_b=[grp[i] for i in hi],
        reference_pair=in_ref[sel],
        nuc_sites=n_c[sel].astype(int), opposite_hom=o_c[sel].astype(int),
        opp_rate=[round(float(v), 4) for v in r_c[sel]],
        p_same=[float(f"{v:.2g}") for v in p_same[sel]],
        nuclear=nuclear, mt_compared=mt_cmp, mt_informative=mt_inf, mt_discordant=mt_dis, mt=mt))
    P["identity"] = np.select(
        [(P.nuclear == "same") & (P.mt == "different"), P.nuclear == "same", (P.nuclear == "different") | (P.mt == "different"),
         P.mt == "same"], ["conflict", "same", "different", "same (mtDNA only)"], "unresolved")

    # samples table (input samples, pool order)
    srows = []
    for k, i in enumerate(inp):
        s = pool[i]
        m = sites[k] >= R.MIN_SITES
        m[i] = False
        if partner_ok is not None:
            m &= partner_ok[k]
        b = base[i]
        srows.append(dict(sample=s.name, group=grp[i], **s.meta, mt_called=int((call[i] & poly).sum()),
                          base_rate=float(np.round(b, 4)), partners=int(m.sum()),
                          library="uncalibrated" if np.isnan(b) else "mixed" if b < R.MIXED_BASELINE else "single"))
    S = pd.DataFrame(srows)
    cols = ["sample", "group", "run", "info", "n_mapped", "mt_mean_depth", "mt_called", "panel_dp8", "x_reads", "y_reads",
            "xist", "y_frac", "obs_sex", "base_rate", "partners", "library"]
    S = S[cols]
    S["mixed"] = S.library == "mixed"

    summary = dict(donorcheck=__version__, numpy=np.__version__, scipy=scipy.__version__, panel_sha256=panel.PANEL_SHA256,
                   input_fingerprints=int(len(inp)), pool_fingerprints=n, reference_fingerprints=int(n - len(inp)),
                   pairs_screened=int(n_pairs), same_person_p_threshold=float(alpha), baseline_pool=baseline_pool,
                   mt_informative_positions=int(poly.sum()), pairs_reported=int(len(P)))
    return S, P, summary


def write_outputs(prefix: str, S: pd.DataFrame, P: pd.DataFrame, summary: dict) -> list[Path]:
    out = [Path(f"{prefix}.samples.tsv"), Path(f"{prefix}.pairs.tsv"), Path(f"{prefix}.run.json")]
    out[0].parent.mkdir(parents=True, exist_ok=True)
    S.to_csv(out[0], sep="\t", index=False)
    P.to_csv(out[1], sep="\t", index=False)
    out[2].write_text(json.dumps(summary, indent=1) + "\n")
    return out
