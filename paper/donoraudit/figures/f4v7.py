"""Fig. 4 v7 (2026-11-17, drawn in one pass after the user's "一次性全做完"): the cases.
v6 scored at the 0th percentile of the user's liked figures; its b-e were flat record -> reads slabs that carried almost no data.
a  every confirmed contradicted pair of the 13 counted series, at one and at five million reads (the v6 ruler, kept: a dumbbell per
   pair on a zero strip + log axis), now with each series' identity tile from Fig. 1b beside its name (the same tile, so a reader can
   find it in Fig. 1b), the final type sizes, square tags for the series opened in b-e.
b-e the four cases as the full-size version of those tiles, the field's own picture of a relatedness check: one row and column per
   library, above the diagonal the record (same stated donor / different), below it the reads (same person / different people /
   not called), contradicted pairs outlined in orange; a verdict under each matrix; one key, beside b.
Calls: the audit's pair calls (mtDNA-only same calls count as same), overridden by the five-million-read call for confirmed pairs;
e's two cross-study pairs come from the cross-study comparison (both 0 opposite homozygotes over 1,527 and 1,161 sites).
Colour stage 2026-11-17: tiles on kit6's shared rate ramp (clipped at 5%), not called = nc, connectors acc; with FK_OUT set, output in
$FK_OUT/panels and $FK_OUT/pilots (kit6)."""
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from kit6 import *
import figdata as F, figparts as X

from layout import audit


def out(fig, name, anchors=None):
    p = PAN7 / f'{name}.svg'; audit.sidecar(fig, p, anchors); fig.savefig(p, transparent=True, dpi=600)
    fig.savefig(PILOTS / f'{name}_v7.png', dpi=600, facecolor='white'); plt.close(fig); print(name)


FORM = {'GSE275070': 0, 'GSE130888': 0, 'GSE191041': 0, 'GSE310542': 0, 'GSE174609': 1, 'GSE301351': 1, 'GSE116141': 1, 'GSE242526': 1,
        'GSE132672': 2, 'GSE235866': 2, 'GSE331527': 2, 'GSE182694': 2, 'GSE249058': 2}
NAME = {'GSE275070': 'two healthy subjects', 'GSE130888': 'two patients', 'GSE191041': 'two donors', 'GSE310542': 'two participants',
        'GSE174609': 'before and after treatment', 'GSE301351': 'tumour and blood', 'GSE116141': 'mucosa and blood', 'GSE242526': 'one donor',
        'GSE132672': 'one line', 'GSE235866': 'corrected controls', 'GSE331527': 'edited clones', 'GSE182694': 'MDA-MB-361', 'GSE249058': 'a replicate'}
GROUP = ['two stated donors, one person', 'one stated donor, two people', 'line or clone is another person', 'across two studies']
TAG = {'GSE130888': 'b', 'GSE331527': 'c', 'GSE235866': 'd', 'cross': 'e'}   # v8: b-e follow a's row order; b no longer repeats Fig. 1a
LINE = ACC                                                  # dumbbell connectors: the contradiction
# Fig. 1b tile encoding (p1.py B1): record above the diagonal, the opposite-homozygote rate below, contradicted pairs orange
c_rec_s, c_rec_d, c_acc, c_un = map(to_rgb, (REC['deep'], REC['light'], ACC, NC))
T = X.geo_testable(); DISC = set(T.index[T.disc]); CONF = X.confirmed_pairs(DISC)
S0, ii, jj, nn, oo = F.allpairs(); GI = {g: k for k, g in enumerate(S0.gsm)}
PAIR = {(min(a, b), max(a, b)): (n_, o_) for a, b, n_, o_ in zip(ii, jj, nn, oo)}


def tile(gse):
    libs = X.series_libs(F.GEO, gse); Pp = X.series_pairs(F.GEO, gse); nl = len(libs)
    M = np.ones((nl, nl, 3))
    for a in range(nl):
        for b in range(a + 1, nl):
            k = tuple(sorted((libs[a], libs[b]))); cl, idn, _ = Pp.get(k, ('different', 'unresolved', None))
            if k in CONF: M[a, b] = M[b, a] = c_acc; continue
            M[a, b] = c_rec_s if cl == 'same' else c_rec_d
            ia, ib = GI.get(libs[a]), GI.get(libs[b]); v = PAIR.get((min(ia, ib), max(ia, ib))) if ia is not None and ib is not None else None
            if v is None or v[0] < 300: M[b, a] = c_un
            else:
                r = v[1] / v[0]; M[b, a] = rate_rgb(r, cap=0.05)
    return M


# ================================================================== a  every confirmed pair, with each series' Fig. 1b tile
R = pd.read_csv(D / 'd4a_ruler.csv'); XC = pd.read_csv(D / 'd4e_cross.csv')
assert set(R.gse) == set(FORM) and len(FORM) == int(val('geo_E_n')) and len(XC) == 2 and (XC.rate == 0).all()
fig, W, Hh = panel('f4a'); ax = canvas(fig, W, Hh)
ZX, LX0, LX1, L0, L1 = 58.0, 64.0, W - 15.0, np.log10(0.003), np.log10(0.3)
xm = lambda v: np.where(np.asarray(v) <= 0, ZX, LX0 + (np.log10(np.maximum(np.asarray(v), 1e-9)) - L0) / (L1 - L0) * (LX1 - LX0))
TOPa, AXY = 6.2, Hh - 9.2
order = sorted(FORM, key=lambda g: (FORM[g], -(R.gse == g).sum(), g))
rows_ = [(g, R[R.gse == g]) for g in order] + [('cross', XC)]
hts = {g: 2.6 + 0.2 * len(d) for g, d in rows_}
GH = 3.6; scale_ = (AXY - TOPa - 4 * GH - 0.4) / sum(hts.values()); hts = {g: h * scale_ for g, h in hts.items()}
x5, x10 = float(xm(0.005)), float(xm(0.01))
ax.add_patch(Rectangle((x5, TOPa), x10 - x5, AXY - TOPa, fc=PAL.tint(NC, 0.5), ec='none', zorder=0))   # zone: nc lightened, as the 2e band   # not called (nc, as the 2e band)
for x in (x5, x10): ax.plot([x, x], [TOPa, AXY], color=GRY, lw=0.4, ls=(0, (2, 1.4)), zorder=0)
ax.add_patch(Rectangle((ZX - 2.6, TOPa), 5.2, AXY - TOPa, fc=READS_ZONE, ec='none', zorder=0))   # same person
TX = 41.0                                                   # tile column
y = TOPa; last_form = None; k_ = 0
for g, d in rows_:
    form = FORM.get(g, 3)
    if form != last_form:
        y += GH; ax.text(0.6, y - 0.6, GROUP[form], fontsize=FF, fontweight='bold', va='bottom'); last_form = form
    h = hts[g]; n = len(d)
    if k_ % 2 == 0: ax.add_patch(Rectangle((0.2, y), W - 0.4, h, fc=GRF, ec='none', zorder=0, alpha=0.6))
    k_ += 1
    if g == 'cross':
        ys_ = y + h / 2 + (np.arange(n) - (n - 1) / 2) * 0.9
        ax.scatter([ZX] * n, ys_, s=5, facecolor='white', edgecolor=ACC_D, lw=0.5, zorder=4)
        lab = 'GSE184118 × GSE209948, one fetus'
    else:
        d = d.sort_values('deep_rate'); pitch = (h - 0.8) / max(n, 1)
        ys_ = y + 0.4 + pitch * (np.arange(n) + 0.5)
        a1, a2 = xm(d.first_rate.values), xm(d.deep_rate.values)
        for xa, xb, yy in zip(a1, a2, ys_): ax.plot([xa, xb], [yy, yy], color=LINE, lw=0.45, zorder=2, solid_capstyle='round')
        ax.scatter(a2, ys_, s=4.5, color=ACC, lw=0, zorder=4)
        ax.scatter(a1, ys_, s=4.5, facecolor='white', edgecolor=ACC_D, lw=0.45, zorder=5)
        lab = f'{g}  {NAME[g]}'
        ts = min(h - 0.5, 7.0)                              # the series' tile from Fig. 1b
        ax.imshow(tile(g), extent=(TX, TX + ts, y + h / 2 + ts / 2, y + h / 2 - ts / 2), interpolation='nearest', zorder=3)
        ax.add_patch(Rectangle((TX, y + h / 2 - ts / 2), ts, ts, fc='none', ec=ACC, lw=0.5, zorder=4))
    ax.text(1.6, y + h / 2, lab, fontsize=FF, va='center')
    ax.text(W - 8.6, y + h / 2, f'{n}', fontsize=FF, va='center', ha='right', color=MUT)
    if g in TAG:
        ax.text(W - 4.7, y + h / 2, f'→ {TAG[g]}', fontsize=FF + 0.6, fontweight='bold', ha='center', va='center', zorder=5)   # plain text, no badge
    y += h
ax.plot([ZX - 2.6, ZX + 2.6], [AXY, AXY], color='#3A3A3A', lw=0.45); ax.plot([LX0 - 1.0, LX1], [AXY, AXY], color='#3A3A3A', lw=0.45)
for bx in (ZX + 3.4, ZX + 4.4): ax.plot([bx - 0.4, bx + 0.4], [AXY + 0.7, AXY - 0.7], color='#3A3A3A', lw=0.45)
for v, lab in [(0, '0'), (0.005, '0.5%'), (0.01, '1%'), (0.1, '10%')]:
    xx = float(xm(v)); ax.plot([xx, xx], [AXY, AXY + 0.9], color='#3A3A3A', lw=0.45); ax.text(xx, AXY + 1.3, lab, fontsize=FF, ha='center', va='top')
ax.text((LX0 + LX1) / 2, AXY + 4.2, 'Opposite-homozygote rate of each pair', fontsize=FA, ha='center', va='top')
for x, lab, col, ha in [(ZX, 'same\nperson', ctext(READS), 'center'), ((x5 + x10) / 2, 'not\ncalled', ctext(NC), 'center'), ((x10 + LX1) / 2, 'different people', ctext(READS_DIFF), 'center'),
                        (W - 8.6, 'pairs', MUT, 'right'), (TX + 3.5, 'tile\n(Fig. 1b)', MUT, 'center')]:
    ax.text(x, TOPa - 0.5, lab, fontsize=FF, ha=ha, va='bottom', color=col, linespacing=1.0)
kx, ky = 24.0, AXY + 5.1   # the key on the axis title's line, under the plot it explains
ax.scatter([kx + 0.8], [ky], s=4.5, facecolor='white', edgecolor=ACC_D, lw=0.45); ax.text(kx + 2.0, ky, 'first million reads', fontsize=FF, va='center')
ax.scatter([kx + 20.8], [ky], s=4.5, color=ACC, lw=0); ax.text(kx + 22.0, ky, 'five million disjoint reads', fontsize=FF, va='center')
out(fig, 'f4a')

# ================================================================== b-e  the four cases as full-size identity matrices
C = pd.read_csv(D / 'd1c4_cases.csv')


def calls_for(prefix, gse):
    P = F.q(f"select gsm_a, gsm_b, identity from {prefix}_pairs where gse_a = '{gse}' and gse_b = '{gse}'")
    out_ = {}
    for a, b, i_ in zip(P.gsm_a, P.gsm_b, P.identity):
        out_[tuple(sorted((a, b)))] = 'same' if str(i_).startswith('same') else ('different' if i_ == 'different' else 'unresolved')
    if prefix == F.GEO:
        Q = F.q(f"select gsm_a, gsm_b, deep_identity from {F.GEO}_confirm_pairs where gse = '{gse}'")
        for a, b, i_ in zip(Q.gsm_a, Q.gsm_b, Q.deep_identity):
            out_[tuple(sorted((a, b)))] = 'same' if str(i_).startswith('same') else ('different' if i_ == 'different' else 'unresolved')
    return out_


LOW = {'same': READS, 'different': READS_LIGHT, 'unresolved': NC}


CAPY = 37.4   # one caption baseline for b-e


def case(name, libs, labels, stated, call, contra, gse_txt, verdict, key=False):
    fig, W, Hh = panel(name); ax = canvas(fig, W, Hh)
    n = len(libs); KX = 16.0 if key else 0.0
    lw_ = 9.6 if max(len(l) for l in labels) > 5 else 7.2
    side = min(W - KX - lw_ - 0.8, Hh - 4.0 - 6.6); cs = side / n
    x0, y0 = KX + lw_, 4.0
    ax.text(x0, 1.6, gse_txt, fontsize=FF, va='center', color=MUT)
    for a in range(n):
        for b in range(n):
            if a == b: continue
            k = tuple(sorted((libs[a], libs[b])))
            fc = (REC['deep'] if stated[libs[a]] == stated[libs[b]] else REC['light']) if b > a else LOW[call.get(k, 'unresolved')]
            ax.add_patch(Rectangle((x0 + b * cs, y0 + a * cs), cs, cs, fc=fc, ec='white', lw=0.35, zorder=2))
            if k in contra: ax.add_patch(Rectangle((x0 + b * cs + 0.18, y0 + a * cs + 0.18), cs - 0.36, cs - 0.36, fc='none', ec=ACC, lw=0.7, zorder=3))
    ax.plot([x0, x0 + side], [y0, y0 + side], color='white', lw=0.9, zorder=4)
    for a, lab in enumerate(labels):
        ax.text(x0 - 0.6, y0 + (a + 0.5) * cs, lab, fontsize=FF, ha='right', va='center')
    ax.text(x0 + side / 2, max(CAPY, y0 + side + 1.2), verdict, fontsize=FF, ha='center', va='top', color=ACC_D, fontweight='bold', linespacing=1.15)
    if key:
        KEY = [('record', None), ('same donor', REC['deep']), ('different', REC['light']), ('reads', None), ('same person', READS),
               ('different', READS_LIGHT), ('not called', NC), ('', None), ('contradicted', 'outline')]
        yk = y0 + 0.4
        for lab, col in KEY:
            if col is None:
                if lab: ax.text(0.4, yk + 0.6, lab, fontsize=FF, fontweight='bold', va='center')
                yk += 2.6 if lab else 0.8; continue
            if col == 'outline': ax.add_patch(Rectangle((0.6, yk), 1.8, 1.8, fc=READS_LIGHT, ec=ACC, lw=0.7))
            else: ax.add_patch(Rectangle((0.6, yk), 1.8, 1.8, fc=col, ec='none'))
            ax.text(3.0, yk + 0.9, lab, fontsize=FF, va='center'); yk += 2.6
        ax.text(0.4, yk + 0.8, 'above the\ndiagonal: record,\nbelow: reads', fontsize=FF, va='top', color=MUT, linespacing=1.15)
    out(fig, name)


SM = X._load(F.GEO)[0]
# b  GSE130888 (v8: Fig. 1a already walks through GSE275070)
g_ = 'GSE130888'; libs = sorted(X.series_libs(F.GEO, g_))
cd_ = SM[SM.gsm.isin(libs)].set_index('gsm').claim_donor.str.replace(g_ + ':', '')
ab_ = lambda t: ('ST' if t.startswith('Short') else 'LT' if t.startswith('Long') else 'HC') + t.split('rep')[-1]
case('f4b', libs, [ab_(cd_[g]) for g in libs], cd_.to_dict(), calls_for(F.GEO, g_), X.confirmed_pairs({g_}),
     'GSE130888, 13 stated individuals', 'ST2 and ST3: one person', key=True)
# c  GSE331527
d = C[C.gse == 'GSE331527']; libs = list(d.gsm)
def short(l):
    l = l.replace('Parental line, rep ', 'Par ').replace('Mock-edited line, rep ', 'Mock ').replace('Edited clone ', '')
    return l.replace(', rep ', '-')
case('f4c', libs, [short(l) for l in d.library], dict(zip(d.gsm, d.stated)), calls_for(F.GEO, 'GSE331527'), X.confirmed_pairs({'GSE331527'}),
     'GSE331527, one stated line', '3 edited clones: another person')
# d  GSE235866
d = C[C.gse == 'GSE235866']; libs = list(d.gsm)
lab = {g: (('P' if l.startswith('Patient') else 'C' if l.startswith('Corrected') else 'Ctrl') + l.split(' ')[-1] if 'line' not in l else 'Ctrl') for g, l in zip(d.gsm, d.library)}
case('f4d', libs, [lab[g] for g in libs], dict(zip(d.gsm, d.stated)), calls_for(F.GEO, 'GSE235866'), X.confirmed_pairs({'GSE235866'}),
     'GSE235866, 8 libraries', 'C1A, C1C: not\ntheir patient')
# e  GSE184118 x GSE209948
d = C[C.gse.isin(['GSE184118', 'GSE209948'])].copy()
o_ = {'GSM5578188': 10.5, 'GSM6410961': 11.1, 'GSM6410962': 11.2}
d['o'] = [o_.get(g, (0 if s == 'GSE184118' else 12) + i) for i, (g, s) in enumerate(zip(d.gsm, d.gse))]
d = d.sort_values('o'); libs = list(d.gsm)
labs = [('18W a' if g == 'GSM6410961' else '18W b' if g == 'GSM6410962' else l) for g, l in zip(d.gsm, d.library)]
ce = {**calls_for(F.MSK, 'GSE184118'), **calls_for(F.MSK, 'GSE209948')}
for a, b in zip(XC.gsm_a, XC.gsm_b): ce[tuple(sorted((a, b)))] = 'same'
case('f4e', libs, labs, dict(zip(d.gsm, d.stated)), ce, {tuple(sorted((a, b))) for a, b in zip(XC.gsm_a, XC.gsm_b)},
     'GSE184118 (L) + GSE209948 (W)', 'L75 = 18W: one fetus')
