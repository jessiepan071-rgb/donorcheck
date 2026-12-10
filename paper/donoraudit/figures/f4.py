"""Figure 4, v6 (2026-11-16): the cases, in the paper palette (kit6): record mauve, reads lavender, contradiction orange.
Round 2 after a blind review (figures/v6/reviews/fig4_round1.md).
a  every confirmed contradicted pair of the 13 counted series (pick 4a, raincloud, GIN Fig. 1D, here unfolded as sorted dumbbells):
   one band per series, its height growing with its pairs; each pair is one line from its rate at the first million reads (open) to
   its rate on five million disjoint reads (filled); a narrow zero strip, an axis break, then the log scale from 0.3%. Tags b-e mark
   the series shown below.
b-e two-row flows, stated donor (top, mauve) -> person in the reads (bottom, lavender) (pick 4b-e, GBM-CARE Fig. 3a): one ribbon per
   library, ribbons that contradict the record in orange; unchanged libraries run straight down."""
import numpy as np, pandas as pd
from matplotlib.patches import PathPatch, Rectangle, FancyBboxPatch
from matplotlib.path import Path as MPath
from kit6 import *

FORM = {'GSE275070': 0, 'GSE130888': 0, 'GSE191041': 0, 'GSE310542': 0, 'GSE174609': 1, 'GSE301351': 1, 'GSE116141': 1, 'GSE242526': 1,
        'GSE132672': 2, 'GSE235866': 2, 'GSE331527': 2, 'GSE182694': 2, 'GSE249058': 2}
NAME = {'GSE275070': 'two healthy subjects', 'GSE130888': 'two patients', 'GSE191041': 'two donors', 'GSE310542': 'two participants',
        'GSE174609': 'before and after treatment', 'GSE301351': 'tumour and blood', 'GSE116141': 'mucosa and blood', 'GSE242526': 'one donor',
        'GSE132672': 'one line', 'GSE235866': 'corrected controls', 'GSE331527': 'edited clones', 'GSE182694': 'MDA-MB-361', 'GSE249058': 'a replicate'}
GROUP = ['two stated donors, one person', 'one stated donor, two people', 'line or clone is another person', 'across two studies']
TAG = {'GSE275070': 'b', 'GSE235866': 'c', 'GSE331527': 'd', 'cross': 'e'}
LINE = '#EBA978'

# ------------------------------------------------------------------ a  every confirmed pair
R = pd.read_csv(D / 'd4a_ruler.csv'); XC = pd.read_csv(D / 'd4e_cross.csv')
assert set(R.gse) == set(FORM) and len(FORM) == int(val('geo_E_n')) and len(XC) == 2 and (XC.rate == 0).all()
nz = R[['first_rate', 'deep_rate']].replace(0, np.nan).min().min(); assert nz > 0.003
fig, W, Hh = panel('f4a'); ax = canvas(fig, W, Hh)
ZX, LX0, LX1, L0, L1 = 49.0, 55.0, W - 16.0, np.log10(0.003), np.log10(0.3)
xm = lambda v: np.where(np.asarray(v) <= 0, ZX, LX0 + (np.log10(np.maximum(np.asarray(v), 1e-9)) - L0) / (L1 - L0) * (LX1 - LX0))
TOPa, AXY = 6.0, Hh - 8.6
order = sorted(FORM, key=lambda g: (FORM[g], -(R.gse == g).sum(), g))
rows_ = [(g, R[R.gse == g]) for g in order] + [('cross', XC)]
hts = {g: 2.5 + 0.235 * len(d) for g, d in rows_}
GH = 3.4; scale_ = (AXY - TOPa - 4 * GH - 0.6) / sum(hts.values()); hts = {g: h * scale_ for g, h in hts.items()}
x5, x10 = float(xm(0.005)), float(xm(0.01))
ax.add_patch(Rectangle((x5, TOPa), x10 - x5, AXY - TOPa, fc=GRF, ec='none', zorder=0))
for x in (x5, x10): ax.plot([x, x], [TOPa, AXY], color=GRY, lw=0.4, ls=(0, (2, 1.4)), zorder=0)
ax.add_patch(Rectangle((ZX - 2.6, TOPa), 5.2, AXY - TOPa, fc=RDS['faint'], ec='none', zorder=0))
y = TOPa; last_form = None; k_ = 0
for g, d in rows_:
    form = FORM.get(g, 3)
    if form != last_form:
        y += GH; ax.text(0.6, y - 1.0, GROUP[form], fontsize=5.4, fontweight='bold', va='bottom', color=INK); last_form = form
    h = hts[g]; n = len(d)
    if k_ % 2 == 0: ax.add_patch(Rectangle((0.2, y), W - 0.4, h, fc=GRF, ec='none', zorder=0, alpha=0.6))
    k_ += 1
    if g == 'cross':
        ys_ = y + h / 2 + (np.arange(n) - (n - 1) / 2) * 0.9
        ax.scatter([ZX] * n, ys_, s=5, facecolor='white', edgecolor=ACC_D, lw=0.5, zorder=4)
        lab = 'GSE184118 × GSE209948, one fetus'
    else:
        d = d.sort_values('deep_rate'); pitch = (h - 1.0) / max(n, 1)
        ys_ = y + 0.5 + pitch * (np.arange(n) + 0.5)
        a1, a2 = xm(d.first_rate.values), xm(d.deep_rate.values)
        for xa, xb, yy in zip(a1, a2, ys_): ax.plot([xa, xb], [yy, yy], color=LINE, lw=0.45, zorder=2, solid_capstyle='round')
        ax.scatter(a2, ys_, s=4.5, color=ACC, lw=0, zorder=4)
        ax.scatter(a1, ys_, s=4.5, facecolor='white', edgecolor=ACC_D, lw=0.45, zorder=5)
        lab = f'{g}  {NAME[g]}'
    ax.text(1.6, y + h / 2, lab, fontsize=5.2, va='center', color=INK)
    ax.text(W - 9.0, y + h / 2, f'{n}', fontsize=5.2, va='center', ha='right', color=MUT)
    if g in TAG:
        ax.add_patch(FancyBboxPatch((W - 6.2, y + h / 2 - 1.3), 2.8, 2.6, boxstyle='round,pad=0,rounding_size=0.5', fc='white', ec=FRM, lw=0.4))
        ax.text(W - 4.8, y + h / 2, TAG[g], fontsize=5.6, fontweight='bold', ha='center', va='center', color=INK)
    y += h
ax.plot([ZX - 2.6, ZX + 2.6], [AXY, AXY], color='#3A3A3A', lw=0.45); ax.plot([LX0 - 1.0, LX1], [AXY, AXY], color='#3A3A3A', lw=0.45)
for bx in (ZX + 3.4, ZX + 4.4): ax.plot([bx - 0.4, bx + 0.4], [AXY + 0.7, AXY - 0.7], color='#3A3A3A', lw=0.45)
for v, lab in [(0, '0'), (0.005, '0.5%'), (0.01, '1%'), (0.1, '10%')]:
    xx = float(xm(v)); ax.plot([xx, xx], [AXY, AXY + 0.9], color='#3A3A3A', lw=0.45); ax.text(xx, AXY + 1.3, lab, fontsize=5.2, ha='center', va='top')
ax.text((LX0 + LX1) / 2, AXY + 4.4, 'Opposite-homozygote rate of each pair', fontsize=5.6, ha='center', va='top')
for x, lab, col, ha in [(ZX, 'same\nperson', RDS['ink'], 'center'), ((x5 + x10) / 2, 'not\ncalled', MUT, 'center'), (LX1, 'different people', RDS['deep'], 'right'),
                        (W - 9.0, 'pairs', MUT, 'right')]:
    ax.text(x, TOPa - 0.6, lab, fontsize=5.2, ha=ha, va='bottom', color=col, linespacing=1.0)
kx, ky = 0.6, Hh - 1.4
ax.scatter([kx + 0.8], [ky], s=4.5, facecolor='white', edgecolor=ACC_D, lw=0.45); ax.text(kx + 2.0, ky, 'first million reads', fontsize=5.0, va='center')
ax.scatter([kx + 21.8], [ky], s=4.5, color=ACC, lw=0); ax.text(kx + 23.0, ky, 'five million disjoint reads; a line joins each pair', fontsize=5.0, va='center')
save(fig, 'f4a')

# ------------------------------------------------------------------ b-e  record -> reads flows
C = pd.read_csv(D / 'd1c4_cases.csv')


def flows(name, d, top_lab, bot_lab, short=lambda s: s, plab=None, xl=13.0, umax=4.6, groups=None, tags=None, note=None):
    fig, W, Hh = panel(name); ax = canvas(fig, W, Hh)
    d = d.reset_index(drop=True)
    st_order = list(dict.fromkeys(d.stated)); first_person = {s: d[d.stated == s].person.iloc[0] for s in st_order}
    pc = d.groupby('person').stated.nunique()
    d['con'] = [(pc[p] > 1) or (p != first_person[s]) for s, p in zip(d.stated, d.person)]
    d['so'] = d.stated.map({s: i for i, s in enumerate(st_order)})
    p_order = list(dict.fromkeys(d.sort_values('so', kind='stable').person)); d['po'] = d.person.map({p: i for i, p in enumerate(p_order)})
    n = len(d); gap = 1.0
    u = min(umax, (W - xl - 1.0 - gap * (len(st_order) - 1)) / n)
    x0 = xl + max(0.0, ((W - xl - 1.0) - (n * u + gap * (len(st_order) - 1))) / 2)
    yt, yb, nh = (7.6 if groups else 5.0), Hh - (8.0 if note else 5.4), 1.6
    tpos, x = {}, x0
    for s in st_order: tpos[s] = x; x += (d.stated == s).sum() * u + gap
    tslot = {}
    for s in st_order:
        for k, i in enumerate(d[d.stated == s].sort_values('po', kind='stable').index): tslot[i] = tpos[s] + k * u
    want = {p: np.mean([tslot[i] for i in d[d.person == p].index]) - ((d.person == p).sum() - 1) * u / 2 for p in p_order}
    bpos, last = {}, -1e9
    for p in sorted(p_order, key=lambda p: want[p]):
        bpos[p] = max(want[p], last + gap); last = bpos[p] + (d.person == p).sum() * u
    bslot = {}
    for p in p_order:
        for k, i in enumerate(d[d.person == p].sort_values('so', kind='stable').index): bslot[i] = bpos[p] + k * u
    for i, r in d.sort_values('con').iterrows():
        xa, xb = tslot[i], bslot[i]; y0_, y1_ = yt + nh, yb; cy = (y0_ + y1_) / 2
        verts = [(xa, y0_), (xa, cy), (xb, cy), (xb, y1_), (xb + u, y1_), (xb + u, cy), (xa + u, cy), (xa + u, y0_), (xa, y0_)]
        codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
        ax.add_patch(PathPatch(MPath(verts, codes), fc=ACC if r.con else '#E2E3E8', alpha=0.85 if r.con else 0.9, ec='white', lw=0.35, zorder=3 if r.con else 2))
    for s in st_order:
        w = (d.stated == s).sum() * u
        ax.add_patch(Rectangle((tpos[s], yt), w - 0.15, nh, fc=REC['mid'], ec='none', zorder=4))
        ax.text(tpos[s] + w / 2, yt - 0.6, short(s), fontsize=5.0, ha='center', va='bottom', color=INK)
    if tags is not None:
        for i, r in d.iterrows():
            t = tags(r)
            if t: ax.text(tslot[i] + u / 2, yt + nh + 0.4, t, fontsize=5.0, ha='center', va='top', color=ACC_D if r.con else MUT, zorder=6)
    for p in p_order:
        m = d[d.person == p]; w = len(m) * u; hot = bool(m.con.any())
        ax.add_patch(Rectangle((bpos[p], yb), w - 0.15, nh, fc=RDS['deep'], ec='none', zorder=4))
        if plab is not None and plab(p, m) is not None:
            ax.text(bpos[p] + w / 2, yb + nh + 0.6, plab(p, m), fontsize=5.2 if hot else 5.0, ha='center', va='top', color=ACC_D if hot else MUT,
                    fontweight='bold' if hot else 'normal', linespacing=1.0)
    if groups:
        for lab, members in groups:
            idx = [s for s in st_order if s in members]; xa_ = tpos[idx[0]]; xb_ = tpos[idx[-1]] + (d.stated == idx[-1]).sum() * u
            ax.plot([xa_, xa_, xb_, xb_], [2.6, 2.0, 2.0, 2.6], color=FRM, lw=0.4)
            ax.text((xa_ + xb_) / 2, 1.6, lab, fontsize=5.0, ha='center', va='bottom', color=INK)
    ax.text(0.4, yt + nh / 2, top_lab, fontsize=5.2, va='center', color=REC['deep'], linespacing=1.1)
    ax.text(0.4, yb + nh / 2, bot_lab, fontsize=5.2, va='center', color=RDS['ink'], linespacing=1.1)
    if note: ax.text(xl, Hh - 0.6, note, fontsize=5.0, va='bottom', color=MUT)
    return fig


fig = flows('f4b', C[C.gse == 'GSE275070'], 'stated', 'in the\nreads', short=lambda s: s.replace('Healthy ', 'H').replace('PCD ', 'PCD'),
            plab=lambda p, m: 'one person' if len(m) > 1 else None)
ax = fig.axes[0]; W_, H_ = fig.get_size_inches() / MM
ax.add_patch(Rectangle((0.4, 8.6), 2.0, 1.4, fc=ACC, ec='none')); ax.text(3.0, 9.3, 'contradicts\nthe record', fontsize=5.0, va='center', linespacing=1.0)
ax.add_patch(Rectangle((0.4, 13.2), 2.0, 1.4, fc='#E2E3E8', ec='none')); ax.text(3.0, 13.9, 'agrees', fontsize=5.0, va='center')
save(fig, 'f4b')
C2 = C[C.gse == 'GSE235866']
fig = flows('f4c', C2, 'stated\npatient', 'in the\nreads', short=lambda s: s.replace('patient ', ''),
            tags=lambda r: ('C' if r.library.startswith('Corrected') else ('P' if r.library.startswith('Patient') else '')),
            note='P patient line, C its corrected control: each corrected control is another person')
save(fig, 'f4c')
fig = flows('f4d', C[C.gse == 'GSE331527'], 'stated', 'in the\nreads', short=lambda s: 'one isogenic line (15 libraries)', umax=3.6,
            plab=lambda p, m: ('parental and mock-edited (6)' if 'person A' in p else 'edited clones (9): another person'))
save(fig, 'f4d')
C4 = C[C.gse.isin(['GSE184118', 'GSE209948'])].copy()
C4['stated'] = [('A ' if g == 'GSE184118' else 'B ') + s.split(':')[1] for g, s in zip(C4.gse, C4.stated)]
C4['o'] = [(0.9 if p == 'one fetus' else 0) if g == 'GSE184118' else (1.1 if p == 'one fetus' else 2) for g, p in zip(C4.gse, C4.person)]
C4 = C4.sort_values(['o', 'library'], kind='stable')
fig = flows('f4e', C4, 'stated', 'in the\nreads', short=lambda s: s[2:].replace('W', 'w'), umax=4.2,
            plab=lambda p, m: 'one fetus' if p == 'one fetus' else None,
            groups=[('GSE184118 (11 libraries)', [s for s in C4.stated if s.startswith('A ')]), ('GSE209948 (5)', [s for s in C4.stated if s.startswith('B ')])])
save(fig, 'f4e')
