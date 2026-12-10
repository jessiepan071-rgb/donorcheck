"""Shared pieces for the GSE123604 consequence analysis (plan notes/consequence_plan_2026-11-14.md, section A)."""
import numpy as np
from pathlib import Path
from scipy.optimize import minimize
CP = Path('/Volumes/ResearchData/Claude/cartprobe')
PANEL = CP / 'raw/audit/ccle/in/panel.tsv'
NP = sum(1 for _ in open(PANEL))
REFS = {'MCF7': CP / 'raw/audit/ccle/fpfull/MCF7_BREAST.npz', 'Hs 343.T': CP / 'raw/audit/ccle/fpfu/HS343T_FIBROBLAST.npz',
        'Namalwa': CP / 'raw/audit/ccle/fpfu/NAMALWA_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE.npz'}
LINES = ['MCF7', 'Hs 343.T', 'hTERT-HME1', 'Namalwa']


def counts(npz_paths):
    """Sum ref/alt counts at the panel over one or more npz fingerprints -> (ref, alt) arrays of length NP."""
    r = np.zeros(NP); a = np.zeros(NP)
    for p in npz_paths:
        z = np.load(p); r[z['nuc_idx']] += z['nuc_ref']; a[z['nuc_idx']] += z['nuc_alt']
    return r, a


def opp_rate(x, y, dp=8):
    """Opposite-homozygote rate between two count profiles, as in the audit (sites with >= dp reads in both, a variant in either)."""
    (r1, a1), (r2, a2) = x, y; d1, d2 = r1 + a1, r2 + a2; both = (d1 >= dp) & (d2 >= dp)
    f1, f2 = a1 / np.maximum(d1, 1), a2 / np.maximum(d2, 1)
    s = (both & ((f1 >= .3) | (f2 >= .3))).sum(); o = (both & (((f1 <= .05) & (f2 >= .95)) | ((f1 >= .95) & (f2 <= .05)))).sum()
    return (o / s if s else np.nan), int(s)


def het_frac(x, dp=8):
    r, a = x; d = r + a; c = d >= dp; f = a / np.maximum(d, 1)
    return float((c & (f > .1) & (f < .9)).sum() / max((c & (f >= .05)).sum(), 1))


def fit_mixture(lib, F, E, min_dp=8, min_refdp=20, refdp=None):
    """Maximum binomial likelihood mixture weights.
    lib: (ref, alt) counts of the library; F: K x NP alt fraction of each component; E: K x NP relative expression weight of each
    component at each site (ones = unweighted); refdp: K x NP depth of the component profiles (sites need >= min_refdp in all).
    Expected alt fraction at s: sum_k w_k E_ks F_ks / sum_k w_k E_ks. Sites: library depth >= min_dp, components not all equal
    (range of F >= 0.5), all components defined. Returns weights (K,), sites used."""
    r, a = lib; d = r + a
    ok = (d >= min_dp) & np.all(np.isfinite(F), 0) & np.all(np.isfinite(E), 0) & (np.ptp(F, 0) >= 0.5)
    if refdp is not None: ok &= np.all(refdp >= min_refdp, 0)
    A, D, Fs, Es = a[ok], d[ok], F[:, ok], np.maximum(E[:, ok], 1e-6)
    def nll(z):
        w = np.exp(z - z.max()); w /= w.sum()
        num = (w[:, None] * Es * Fs).sum(0); den = (w[:, None] * Es).sum(0); p = np.clip(num / den, 1e-4, 1 - 1e-4)
        return -(A * np.log(p) + (D - A) * np.log(1 - p)).sum()
    best = None
    for s in range(F.shape[0] + 1):
        z0 = np.zeros(F.shape[0]); z0[s % F.shape[0]] = 2.0 if s < F.shape[0] else 0
        o = minimize(nll, z0, method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-5, fatol=1e-6))
        if best is None or o.fun < best.fun: best = o
    w = np.exp(best.x - best.x.max()); w /= w.sum()
    return w, int(ok.sum())
