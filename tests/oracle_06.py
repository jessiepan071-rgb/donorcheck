"""Test oracle: the computations of the audit's 06_compare_full.py, transcribed with its operations and dtypes.

Only the file handling is changed (a function instead of a script; claims as a DataFrame). The tests check that
donorcheck.compare gives exactly these tables, on synthetic fingerprints that can be shipped with the package.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom


def original_compare(D: Path, C: pd.DataFrame):
    """C: index gsm, columns gse, claim_donor, claim_sex. Returns (samples, pairs) as the original wrote them."""
    F = {p.stem: dict(np.load(p)) for p in sorted(Path(D).glob("*.npz"))}
    G = list(F)
    NP = max(int(f["nuc_idx"].max()) for f in F.values() if len(f["nuc_idx"])) + 1
    ref = np.zeros((len(G), NP), np.int32)
    alt = np.zeros_like(ref)
    for k, g in enumerate(G):
        ref[k, F[g]["nuc_idx"]] = F[g]["nuc_ref"]
        alt[k, F[g]["nuc_idx"]] = F[g]["nuc_alt"]
    dp = ref + alt
    af = (alt / np.maximum(dp, 1)).astype(np.float32)
    mt = np.stack([F[g]["mt"] for g in G]).astype(float)
    md = mt.sum(2)
    maj = mt.argmax(2)
    mf = mt.max(2) / np.maximum(md, 1)
    ART = np.zeros(16569, bool)
    for s, e in [(300, 320), (513, 525), (2610, 2625), (3105, 3110), (8465, 8475), (4925, 4935), (15440, 15450), (16180, 16195)]:
        ART[s - 1:e] = True
    call = (md >= 10) & (mf >= 0.9)
    cons = np.array([np.bincount(maj[call[:, p], p], minlength=4).argmax() if call[:, p].any() else -1 for p in range(16569)])
    poly = ~ART & (((md >= 20) & (mf >= 0.9) & (maj != cons[None])).any(0))
    rows = []
    for k, g in enumerate(G):
        sx = dict(zip(F[g]["sex_genes"], F[g]["sex_reads"]))
        y = sum(v for s, v in sx.items() if s.endswith("Y") or s.endswith("Y1") or s in ("UTY", "ZFY", "KDM5D"))
        x = sum(v for s, v in sx.items() if s not in ("XIST",)) - y
        yf = y / (x + y) if x + y >= 20 else np.nan
        rows.append(dict(gsm=g, gse=C.gse.get(g), run=str(F[g]["run"]), info=str(F[g]["info"]),
                         n_mapped=int(F[g]["n_mapped"]), mt_mean_depth=round(md[k].mean(), 1), mt_called=int((call[k] & poly).sum()),
                         panel_dp8=int((dp[k] >= 8).sum()), x_reads=x, y_reads=y, xist=int(sx.get("XIST", 0)), y_frac=round(yf, 3),
                         obs_sex="male" if yf >= 0.15 else "female" if yf <= 0.03 else "unclear" if yf == yf else "low reads"))
    S = pd.DataFrame(rows)
    cv = dp >= 8
    V = (cv & (af >= 0.3)).astype(np.float32)
    Cf = cv.astype(np.float32)
    H0 = (cv & (af <= 0.05)).astype(np.float32)
    H1 = (cv & (af >= 0.95)).astype(np.float32)
    OPP = H0 @ H1.T
    OPP = OPP + OPP.T
    SITES = Cf @ V.T
    SITES = SITES + SITES.T - V @ V.T
    gse = np.array([C.gse.get(g) for g in G])
    iu = np.triu_indices(len(G), 1)
    n_all, o_all = SITES[iu], OPP[iu]
    r_all = np.where(n_all > 0, o_all / np.maximum(n_all, 1), np.nan)
    cal = n_all >= 300
    base = np.full(len(G), np.nan)
    for k in range(len(G)):
        m = cal & ((iu[0] == k) | (iu[1] == k))
        if m.sum() >= 10:
            base[k] = np.median(r_all[m])
    bmin = np.fmin(base[iu[0]], base[iu[1]])
    mixed = (base[iu[0]] < 0.02) | (base[iu[1]] < 0.02)
    p_same = np.ones_like(r_all)
    ok = cal & ~mixed & (bmin >= 0.02)
    p_same[ok] = binom.cdf(o_all[ok], n_all[ok], 0.5 * bmin[ok])
    same_all = ok & (r_all < 0.005) & (p_same < 0.05 / len(n_all))
    keep = (gse[iu[0]] == gse[iu[1]]) | same_all
    S["base_rate"] = np.round(base, 4)
    S["library"] = np.where(np.isnan(base), "uncalibrated", np.where(base < 0.02, "mixed", "single"))
    pairs = []
    for i, j, n, opp, rate, sm, mx, bm, ps in zip(iu[0][keep], iu[1][keep], n_all[keep].astype(int), o_all[keep].astype(int), r_all[keep],
                                                  same_all[keep], mixed[keep], bmin[keep], p_same[keep]):
        a, b = G[i], G[j]
        nuc = ("same" if sm else "mixed library" if mx else "low sites" if n < 300 else "uncalibrated" if np.isnan(bm)
               else "different" if rate >= 0.01 else "ambiguous")
        q = call[i] & call[j] & poly
        inf = q & ((maj[i] != cons) | (maj[j] != cons))
        disc = int((q & (maj[i] != maj[j])).sum())
        mtc = "same" if disc == 0 and inf.sum() >= 8 else "different" if disc >= 2 else "unresolved"
        pairs.append(dict(gse_a=gse[i], gsm_a=a, gse_b=gse[j], gsm_b=b, nuc_sites=n, opposite_hom=opp, opp_rate=round(float(rate), 4),
                          p_same=float(f"{ps:.2g}"), nuclear=nuc, mt_compared=int(q.sum()), mt_informative=int(inf.sum()),
                          mt_discordant=disc, mt=mtc))
    P = pd.DataFrame(pairs)
    P["identity"] = np.select([(P.nuclear == "same") & (P.mt == "different"), P.nuclear == "same",
                               (P.nuclear == "different") | (P.mt == "different"), P.mt == "same"],
                              ["conflict", "same", "different", "same (mtDNA only)"], "unresolved")
    return S, P
