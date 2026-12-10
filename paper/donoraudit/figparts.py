"""Shared pieces of the round-2 figures: colours by meaning, identity matrices of a series (thumbnail image and full-size cells),
the testable and discrepant series of both sets. Data: cartprobe audit tables (read-only) via figdata."""
import json
import numpy as np, pandas as pd
import figkit as fk
from matplotlib.colors import to_rgb
from matplotlib.patches import Rectangle
import figdata as F

e = fk.enc('donoraudit')
GRN, BLU, VER = e.color('genetic', 'same'), e.color('genetic', 'different'), e.color('finding', 'discrepancy')
GD, GR, GL, GF, WH = fk.c.grey_dark, fk.c.grey, fk.c.grey_light, fk.c.grey_faint, fk.c.white
NOTE = fk.c['grey@s0.2']
VV = json.loads((F.ROOT / 'manuscript/values.json').read_text())
val = lambda k: str(VV[k]['value'] if isinstance(VV[k], dict) else VV[k])
ival = lambda k: int(val(k).replace(',', ''))
QC_MSK = {'GSE160097'}


def geo_testable():
    """Testable series of the random sample (layer C) with year, type and the final-layer discrepancy (E)."""
    L = F.q(f"select * from {F.GEO}_series_by_layer").set_index('gse_a')
    cC = [c for c in L.columns if c.startswith('C')][0]; cD = [c for c in L.columns if c.startswith('D')][0]
    cE = [c for c in L.columns if c.startswith('E')][0]
    S = F.q(f"select gse, year, stratum, samples, w from {F.GEO}_series").set_index('gse')
    T = L[L[cC].notna()].join(S)
    T['confirmed'] = T[cD].fillna(False).astype(bool); T['disc'] = T[cE].fillna(False).astype(bool)
    return T


def msk_testable():
    S = F.q(f"select * from {F.MSK}_series where evaluable").set_index('gse')
    S = S[~S.index.isin(QC_MSK)].copy(); S['disc'] = S.identity_discrepancy.astype(bool)
    return S


def confirmed_pairs(gses):
    P = F.q(f"select gse, gsm_a, gsm_b, finding from {F.GEO}_confirm_pairs where role = 'flagged' and grade like 'confirmed%'")
    P = P[P.gse.isin(gses)]
    return {tuple(sorted((a, b))) for a, b in zip(P.gsm_a, P.gsm_b)}


_CACHE = {}


def _load(prefix):
    if prefix not in _CACHE:
        cols = 'gsm, gse, claim_donor' + (', excluded' if prefix == F.GEO else '')
        S = F.q(f"select {cols} from {prefix}_samples")
        if 'excluded' in S: S = S[S.excluded.isna()]
        P = F.q(f"select gse_a gse, gsm_a, gsm_b, claimed, identity, finding from {prefix}_pairs where gse_a = gse_b")
        _CACHE[prefix] = (S, {g: d for g, d in P.groupby('gse')})
    return _CACHE[prefix]


def series_pairs(prefix, gse):
    P = _load(prefix)[1].get(gse)
    if P is None: return {}
    return {tuple(sorted((a, b))): (c, i, f) for a, b, c, i, f in zip(P.gsm_a, P.gsm_b, P.claimed, P.identity, P.finding)}


def series_libs(prefix, gse):
    S = _load(prefix)[0]; S = S[S.gse == gse]
    size = S.groupby('claim_donor').gsm.transform('size')
    S = S.assign(size=size).sort_values(['size', 'claim_donor', 'gsm'], ascending=[False, True, True])
    return list(S.gsm)


def thumb(prefix, gse, mark=frozenset()):
    """RGB image of a series: upper triangle the record (dark = same donor), lower the reads (green, blue, pale), confirmed
    discrepant pairs in the accent; libraries ordered by stated donor."""
    libs = series_libs(prefix, gse); n = len(libs); P = series_pairs(prefix, gse)
    img = np.ones((n, n, 3))
    c_same, c_diff, c_un, c_st, c_ns, c_v = map(to_rgb, (GRN, BLU, GL, GD, GF, VER))
    for i in range(n):
        for j in range(n):
            if i == j: continue
            k = tuple(sorted((libs[i], libs[j]))); claimed, ident, _ = P.get(k, ('different', 'unresolved', None))
            if j > i: img[i, j] = c_st if claimed == 'same' else c_ns
            else:
                img[i, j] = c_v if k in mark else (c_same if ident == 'same' else c_diff if ident == 'different' else c_un)
    return img


def matrix(ax, libs, stated, C, labels=True, fs=None, lw=0.6, outline=None):
    """Full-size split-diagonal matrix. libs: [(gsm, label)]; stated: gsm -> donor key; C: pair -> identity."""
    fs = fs or fk.pt('tick'); n = len(libs)
    for a in range(n):
        for b in range(n):
            if a == b: continue
            ga, gb = libs[a][0], libs[b][0]; same_st = stated[ga] == stated[gb]
            call = C.get(tuple(sorted((ga, gb))), 'unresolved')
            gen = 'same' if call == 'same' else ('different' if call == 'different' else 'unresolved')
            disc = (same_st and gen == 'different') or (not same_st and gen == 'same')
            fc = (GD if same_st else GF) if b > a else (GRN if gen == 'same' else BLU if gen == 'different' else GL)
            ax.add_patch(Rectangle((b, n - 1 - a), 1, 1, fc=fc, ec=WH, lw=lw))
            if disc and b < a: ax.add_patch(Rectangle((b + 0.09, n - 1 - a + 0.09), 0.82, 0.82, fc='none', ec=VER, lw=outline or 1.1))
            if disc and b > a: ax.add_patch(Rectangle((b + 0.09, n - 1 - a + 0.09), 0.82, 0.82, fc='none', ec=VER, lw=outline or 1.1))
    ax.plot([0, n], [n, 0], color=WH, lw=1.0)
    ax.set_xlim(0, n); ax.set_ylim(0, n); ax.set_aspect('equal'); ax.set_xticks([])
    ax.set_yticks(np.arange(n) + 0.5); ax.set_yticklabels([l for _, l in libs][::-1] if labels else [], fontsize=fs, color=GD)
    ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]


def calls(prefix, gse):
    P = F.q(f"select gsm_a, gsm_b, identity from {prefix}_pairs where gse_a = '{gse}' and gse_b = '{gse}'")
    return {tuple(sorted((a, b))): c for a, b, c in zip(P.gsm_a, P.gsm_b, P.identity)}


def msk_marks(gses):
    P = F.q(f"select gse_a, gsm_a, gsm_b from {F.MSK}_pairs where gse_a = gse_b and grade = 'confirmed' "
            "and finding in ('stated different, same person', 'stated same, different people')")
    P = P[P.gse_a.isin(gses)]
    return {tuple(sorted((a, b))) for a, b in zip(P.gsm_a, P.gsm_b)}
