"""Fig. 1 pilots (2026-11-16, user: recommend the form, offer only references I can reproduce, show reference beside pilot).
Each pilot is the panel drawn on our real data at its Fig. 1 slot size, in the visual grammar of one shortlisted reference:
A1  SCENIC+ workflow (PMC10482700 Fig. 1a): dashed rounded frames with pill titles, grey rounded inner boxes, data glyphs, one accent.
B1  Neuropixels mosaic (PMC12229894 Fig. 2i): every tile a continuous map (here the opposite-homozygote rate of each pair).
C1  COPD alluvial (PMC12900648 Fig. 7b,c): coloured node bars, grey flows, labels beside the nodes, no boxes.
D1  MGMT paired plot (PMC12081298 Fig. 4a): dashed paired lines over translucent boxes per group, brackets with P values.
Output: figures/v6/pilots/<name>.png (600 dpi); with FK_OUT set, $FK_OUT/pilots and $FK_OUT/panels (kit6).
Colour stage 2026-11-17: every data colour from the kit6 roles (palettes8.json)."""
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrowPatch, PathPatch
from matplotlib.path import Path as MPath
from kit6 import *
import figdata as F, figparts as X

OUTP = PILOTS
CP = '/Volumes/ResearchData/Claude/cartprobe/raw/audit/geo'
T = X.geo_testable(); DISC = set(T.index[T.disc]); CONF = X.confirmed_pairs(DISC)
SM, _ = X._load(F.GEO)
S0, ii, jj, nn, oo = F.allpairs(); GI = {g: k for k, g in enumerate(S0.gsm)}
PAIR = {}
for a, b, n_, o_ in zip(ii, jj, nn, oo): PAIR[(min(a, b), max(a, b))] = (n_, o_)


V7P = PAN7
from layout import audit


def out(fig, name, slot_name=None):
    """Pilot PNG; with slot_name also the composer's panel SVG + sidecar for figures/v7 (the user picked this pilot)."""
    if slot_name:
        p = V7P / f'{slot_name}.svg'; audit.sidecar(fig, p, None); fig.savefig(p, transparent=True, dpi=600)
    fig.savefig(OUTP / f'{name}.png', dpi=600, facecolor='white'); plt.close(fig); print(name, slot_name or '')


def arrow(ax, x0, x1, y, lw=0.7):
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle='-|>,head_length=1.8,head_width=1.0', mutation_scale=1, lw=lw, color='#3A3A3A', shrinkA=0, shrinkB=0))


def frame(ax, x, y, w, h, title):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.6', fc='none', ec='#8A8F98', lw=0.6, ls=(0, (3, 2))))
    tw = 1.12 * len(title) + 2.0                     # plain text breaking the dashed frame (user 2026-11-17: no capsules behind text)
    ax.add_patch(Rectangle((x + w / 2 - tw / 2, y - 1.3), tw, 2.6, fc='white', ec='none', zorder=4))
    ax.text(x + w / 2, y, title, fontsize=6.4, ha='center', va='center', color=INK, zorder=5)


def grey(ax, x, y, w, h, fc='#E9EAEE'):
    return None                                      # no filled grounds under text (user 2026-11-17)


# ================================================================== A1  SCENIC+ grammar
fig, W, Hh = panel('f1a'); ax = canvas(fig, W, Hh)
GSE = 'GSE275070'; LIBS = X.series_libs(F.GEO, GSE)
ST = SM.set_index('gsm').claim_donor.str.split(':').str[1]; NAMES = [ST[g].replace(' Subject', '') for g in LIBS]
y0, rh = 12.6, 4.1; ymid = lambda r: y0 + r * rh + rh / 2; ya = ymid(3.5)
FY, FH = 2.2, Hh - 2.6
frame(ax, 0.5, FY, 31.5, FH, 'The record')
grey(ax, 2.0, y0 - 1.2, 28.5, 8 * rh + 2.4)
ax.text(16.2, 7.6, f'{GSE}: eight stated subjects', fontsize=5.6, ha='center', va='center', color=INK)
for r, (g, nm) in enumerate(zip(LIBS, NAMES)):
    ax.text(3.4, ymid(r), g, fontsize=5.2, color='#4A505C', va='center', zorder=3)
    ax.add_patch(Rectangle((16.4, ymid(r) - 0.9), 1.8, 1.8, fc=REC['deep'], ec=ACC if r in (3, 4) else 'none', lw=0.8, zorder=2))   # a swatch beside plain text (the record)
    ax.text(19.0, ymid(r), nm, fontsize=5.8, color=ACC_D if r in (3, 4) else INK, va='center', ha='left', zorder=3, fontweight='bold' if r in (3, 4) else 'normal')
arrow(ax, 32.4, 36.2, ya)
frame(ax, 36.6, FY, 83.0, FH, 'Genotypes from the reads')
ax.text(51.0, 7.6, 'Reads at known SNPs', fontsize=5.6, ha='center', va='center', color=INK)
ax.text(96.0, 7.6, 'Genotype barcodes, 48 sites', fontsize=5.6, ha='center', va='center', color=INK)
gx0, gy = 38.6, y0 + 21.0; snp = [gx0 + 5.0, gx0 + 13.0, gx0 + 21.0]; geno = [0, 1, 2]
for sx in snp: ax.plot([sx, sx], [y0 + 0.6, gy + 0.6], color=GRY, lw=0.3, ls=(0, (1.2, 1)), zorder=0)
for k, st in enumerate([0.0, 8.5, 3.0, 12.0, 6.0, 1.5, 10.5, 4.5]):
    yy = gy - 1.6 - k * 2.05; s_, e_ = gx0 + st, gx0 + st + 14.0
    ax.add_patch(Rectangle((s_, yy - 0.55), e_ - s_, 1.1, fc=tint(READS, 0.8), ec=READS, lw=0.35, zorder=2))   # a read: the reads hue, light
    for sx, gg in zip(snp, geno):
        if s_ + 0.6 < sx < e_ - 0.6:
            alt = gg == 2 or (gg == 1 and k % 2 == 0)
            ax.add_patch(Rectangle((sx - 0.6, yy - 0.55), 1.2, 1.1, fc=READS if alt else 'white', ec=READS_DIFF, lw=0.3, zorder=3))
ax.plot([gx0 - 0.6, gx0 + 26.0], [gy, gy], color='#3A3A3A', lw=0.7)
for sx, gg, lab in zip(snp, geno, ['both\nreference', 'one of\neach', 'both\nalternative']):
    ax.add_patch(Rectangle((sx - 0.5, gy + 1.2), 0.9, rh - 0.9, fc=GT[gg], ec='none'))
    ax.text(sx, gy + 5.0, lab, fontsize=5.0, color=MUT, ha='center', va='top', linespacing=1.0)
arrow(ax, gx0 + 27.4, gx0 + 31.4, ya, lw=0.6)
x3 = 74.0; bw = 43.0 / 48
cov = {}
for g in LIBS:
    z = np.load(f'{CP}/fp/{g}.npz'); dp = z['nuc_ref'] + z['nuc_alt']; m = dp >= 20
    cov[g] = dict(zip(z['nuc_idx'][m], z['nuc_alt'][m] / dp[m]))
common = sorted(set.intersection(*[set(c) for c in cov.values()]))
G = np.array([[cov[g][s] for s in common] for g in LIBS]); GEN = np.where(G < 0.1, 0, np.where(G > 0.9, 2, 1))
var = np.where((GEN != GEN[0]).any(0))[0]; B = GEN[:, np.sort(np.random.default_rng(7).choice(var, 48, replace=False))]
grey(ax, x3 - 1.2, y0 - 1.2, 43.0 + 2.4, 8 * rh + 2.4, fc='#F1F2F5')
for r in range(8):
    for c_ in range(48):
        ax.add_patch(Rectangle((x3 + c_ * bw, y0 + r * rh + 0.45), bw - 0.12, rh - 0.9, fc=GT[B[r, c_]], ec='none', zorder=2))
ax.plot([x3 + 43.8, x3 + 44.6, x3 + 44.6, x3 + 43.8], [y0 + 3 * rh + 0.5, y0 + 3 * rh + 0.5, y0 + 5 * rh - 0.5, y0 + 5 * rh - 0.5], color=ACC, lw=0.9, zorder=3)
arrow(ax, 120.0, 123.8, ya)
frame(ax, 124.2, FY, W - 124.7, FH, 'Every pair compared')
x4, cs = 129.6, rh * 0.96
SHORTN = ['H1', 'H2', 'H3', 'H4', 'H5', 'H6', 'P2', 'P3']
P = X.series_pairs(F.GEO, GSE)
for a in range(8):
    ax.text(x4 - 0.8, y0 + a * cs + cs / 2, SHORTN[a], fontsize=5.0, ha='right', va='center', color=ACC_D if a in (3, 4) else INK, fontweight='bold' if a in (3, 4) else 'normal')
    ax.text(x4 + a * cs + cs / 2, y0 - 0.8, SHORTN[a], fontsize=5.0, ha='center', va='bottom', color=ACC_D if a in (3, 4) else INK, fontweight='bold' if a in (3, 4) else 'normal')
    for b in range(8):
        if a == b: fc = 'white'
        else:
            k = tuple(sorted((LIBS[a], LIBS[b]))); cl, idn, _ = P.get(k, ('different', 'unresolved', None))
            if b > a: fc = REC['deep'] if cl == 'same' else REC['light']
            else:
                ia, ib = GI[LIBS[a]], GI[LIBS[b]]; n_, o_ = PAIR[(min(ia, ib), max(ia, ib))]
                fc = NC if n_ < 300 else rate_rgb(o_ / n_, cap=0.05)
        ax.add_patch(Rectangle((x4 + b * cs, y0 + a * cs), cs, cs, fc=fc, ec='white', lw=0.5, zorder=2))
for (ra, rb) in [(4, 3), (3, 4)]:
    ax.add_patch(Rectangle((x4 + rb * cs + 0.25, y0 + ra * cs + 0.25), cs - 0.5, cs - 0.5, fc='none', ec=ACC, lw=1.1, zorder=3))
ax.text(x4 + 4 * cs, 7.6, 'Record above, reads below', fontsize=5.6, ha='center', va='center', color=INK)
a_, b_ = GI[LIBS[3]], GI[LIBS[4]]; nsh, nop = PAIR[(min(a_, b_), max(a_, b_))]
cx = x4 + 8 * cs + 2.4; cyc = y0 + 4.5 * cs
ax.plot([x4 + 3 * cs + cs, cx - 0.6], [cyc, cyc], color=ACC, lw=0.5, zorder=4)
ax.text(cx, cyc - cs - 2.6, 'H4 and H5', fontsize=5.8, fontweight='bold', color=INK, va='bottom')
ax.plot([x4 + 5 * cs, cx - 0.6], [y0 + 3.5 * cs, y0 + 3.5 * cs], color=REC['deep'], lw=0.5, zorder=4)   # v8: the record cell gets its own call-out
ax.text(cx, y0 + 3.5 * cs, 'record: 2 subjects', fontsize=5.0, color=ctext(REC['deep']), va='center')
ax.text(cx, cyc - 0.2, 'one person', fontsize=6.2, fontweight='bold', color=ACC_D, va='bottom')
ax.text(cx, cyc + 1.0, f'{int(nop)} opposite\nhomozygotes at\n{int(nsh):,} shared\nsites', fontsize=5.0, color=INK, va='top', linespacing=1.18)
out(fig, 'A1_scenic', 'f1a')

# ================================================================== B1  continuous-rate mosaic
c_rec_s, c_rec_d, c_acc, c_un = map(to_rgb, (REC['deep'], REC['light'], ACC, NC))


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


fig, W, Hh = panel('f1b'); ax = canvas(fig, W, Hh)
SO = {'primary_tissue': 0, 'primary_culture': 1, 'organoid': 2, 'cell_line': 3}
T['so'] = T.stratum.map(SO).fillna(4); T['nl'] = SM[SM.gse.isin(T.index)].groupby('gse').size()
yrs = sorted(T.year.unique()); maxn = T.groupby('year').size().max()
xl, xr, ytop = 8.0, W - 13.0, 0.6
pitch = (xr - xl) / maxn; ts = pitch - 0.25; rp = (Hh - ytop - 0.6) / len(yrs)
ends = {}
for r, y_ in enumerate(yrs):
    d = T[T.year == y_].sort_values(['so', 'nl'], ascending=[True, False]); yy = ytop + r * rp
    ax.text(xl - 1.6, yy + ts / 2, str(int(y_)), fontsize=5.4, ha='right', va='center')
    for k, gse in enumerate(d.index):
        xx = xl + k * pitch
        ax.imshow(tile(gse), extent=(xx, xx + ts, yy + ts, yy), interpolation='nearest', zorder=2)
        if gse in DISC: ax.add_patch(Rectangle((xx, yy), ts, ts, fc='none', ec=ACC, lw=1.1, zorder=3))   # on the tile's exact extent
    nd = int(d.index.isin(list(DISC)).sum())
    ax.text(xl + len(d) * pitch + 1.0, yy + ts / 2, f'{nd} of {len(d)}', fontsize=5.3, ha='left', va='center', color=ACC_D if nd else MUT, fontweight='bold' if nd else 'normal')   # v8: right after its row
    ends[y_] = xl + len(d) * pitch
ax.set_xlim(0, W); ax.set_ylim(Hh, 0)
kx = max(ends[yrs[0]], ends[yrs[1]]) + 11.0; ky = ytop + 2.0   # key captions sit inside the panel (were clipped above its top edge)
cb = ax_mm(fig, kx + 14.0, ky + 0.6, 24, 1.6); rate_key(cb, 0.05, [0, 0.01, 0.05], ['0', '1%', '≥5%'])   # ticks at the rates the tiles map them to
cb.tick_params(length=1, pad=0.5, labelsize=5.0)
for sp in cb.spines.values(): sp.set_linewidth(0.3)
ax.text(kx, ky + 1.4, 'reads (below\nthe diagonal)', fontsize=5.0, va='center', linespacing=1.0)
ax.text(kx + 14.0, ky - 0.2, 'same person', fontsize=5.0, va='bottom', ha='left', color=ctext(READS)); ax.text(kx + 38.0, ky - 0.2, 'different people', fontsize=5.0, va='bottom', ha='right', color=ctext(READS_DIFF))
for i_, (lab, col, ec) in enumerate([('record: same donor', REC['deep'], 'none'), ('record: different donors', REC['light'], 'none'),
                                     ('pair not compared (<300 sites)', NC, 'none'), ('contradicted pair', ACC, 'none')]):
    x_ = kx + (i_ % 2) * 30.0; y_ = ky + 5.6 + (i_ // 2) * 2.9
    ax.add_patch(Rectangle((x_, y_ - 1.0), 2.0, 2.0, fc=col, ec=ec)); ax.text(x_ + 2.8, y_, lab, fontsize=5.0, va='center')
ax.text(W - 0.6, ytop - 0.2, '', fontsize=5.0)
out(fig, 'B1_neuropixels', 'f1b')

# ================================================================== C1  COPD alluvial
fig, W, Hh = panel('f1c'); ax = canvas(fig, W, Hh)
DR = F.q('select gse, year from audit_geo_drawn'); SS = F.q(f'select gse, stratum from {F.GEO}_series').set_index('gse')
DR['type'] = DR.gse.map(SS.stratum).fillna('no reads').replace({'excluded': 'other'})
DR['out'] = np.where(DR.gse.isin(list(DISC)), 'contradicted', np.where(DR.gse.isin(T.index), 'consistent', np.where(DR.type == 'no reads', 'no reads', 'no testable pair')))
TYPES = ['primary_tissue', 'primary_culture', 'organoid', 'cell_line', 'other', 'no reads']
TLAB = {'primary_tissue': 'Primary tissue', 'primary_culture': 'Primary culture', 'organoid': 'Organoid', 'cell_line': 'Cell line', 'other': 'Other', 'no reads': 'No reads'}
OUTS = ['consistent', 'contradicted', 'no testable pair', 'no reads']; ONAME = ['contradicted', 'consistent', 'no testable pair', 'no reads']
OLAB = {'consistent': 'agree with\nthe record', 'contradicted': 'contradict\nthe record', 'no testable pair': 'no testable\npair', 'no reads': 'no reads\nin the SRA'}
OCOL = {'consistent': READS, 'contradicted': ACC, 'no testable pair': NC, 'no reads': '#FFFFFF'}   # no reads: an empty node, apart from 'no testable pair'
YRS = sorted(DR.year.unique()); YC = lambda v: G3
RIB = G4                                                    # every thread that does not contradict: light warm grey
xs = [12.0, 44.0, 84.0]; bw_ = 2.4; LANE = 13.6; top, bot, gy_ = 6.0, Hh - 1.0, 1.4   # v8: type labels in a ribbon-free lane right of their nodes
scale = (bot - top - gy_ * (len(YRS) - 1)) / len(DR)
ny = DR.groupby('year').size(); nt = DR.groupby('type').size(); no = DR.groupby('out').size()


def stack(cats, counts, g):
    tot = sum(counts[c] for c in cats) * scale + g * (len(cats) - 1); o_, y = {}, top + ((bot - top) - tot) / 2
    for c in cats: o_[c] = y; y += counts[c] * scale + g
    return o_


Y0, T0, O0 = stack(YRS, ny, gy_), stack(TYPES, nt, 2.2), stack(OUTS, no, 2.2)


def ribbon(xa, ya_, xb, yb, h, col, alpha, z):
    c = (xa + xb) / 2
    verts = [(xa, ya_), (c, ya_), (c, yb), (xb, yb), (xb, yb + h), (c, yb + h), (c, ya_ + h), (xa, ya_ + h), (xa, ya_)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MPath(verts, codes), fc=col, ec='none', alpha=alpha, lw=0, zorder=z))


DR['to'] = DR.type.map({t: i for i, t in enumerate(TYPES)}); DR['oo'] = DR.out.map({k: i for i, k in enumerate(ONAME)})
cy = dict(Y0); tin = {}
for t in TYPES:
    d = DR[DR.type == t].groupby(['oo', 'year']).size().reset_index(name='n'); y = T0[t]
    for oo_, yr, n_ in d.itertuples(index=False): tin[(t, oo_, yr)] = y; y += n_ * scale
for yr, to, oo_, n_ in DR.groupby(['year', 'to', 'oo']).size().reset_index(name='n').itertuples(index=False):
    t = TYPES[to]; h = n_ * scale; hot = ONAME[oo_] == 'contradicted'
    ribbon(xs[0] + bw_ / 2, cy[yr], xs[1] - bw_ / 2, tin[(t, oo_, yr)], h, ACC if hot else RIB, 0.95 if hot else 0.36, 3 if hot else 1); cy[yr] += h
co = dict(O0)
for t in TYPES:
    y = T0[t]
    for oo_, n_ in DR[DR.type == t].groupby('oo').size().items():
        o = ONAME[oo_]; h = n_ * scale; hot = o == 'contradicted'
        ax.add_patch(Rectangle((xs[1] + bw_ / 2, y), LANE, h, fc=ACC if hot else RIB, alpha=0.35 if hot else 0.16, lw=0, zorder=1))   # the flow carried, faded, under the label
        ribbon(xs[1] + bw_ / 2 + LANE, y, xs[2] - bw_ / 2, co[o], h, ACC if hot else RIB, 0.95 if hot else 0.42, 3 if hot else 1); co[o] += h
        y += h
for k, yr in enumerate(YRS):
    ax.add_patch(Rectangle((xs[0] - bw_ / 2, Y0[yr]), bw_, ny[yr] * scale, fc=YC(k / (len(YRS) - 1)), ec='#3A3A3A', lw=0.4, zorder=5))
    ax.text(xs[0] - bw_ / 2 - 0.9, Y0[yr] + ny[yr] * scale / 2, f'{int(yr)}', fontsize=5.8, ha='right', va='center')
for t in TYPES:
    h = nt[t] * scale
    ax.add_patch(Rectangle((xs[1] - bw_ / 2, T0[t]), bw_, h, fc=TCOL[t], ec='#3A3A3A', lw=0.4, zorder=5))
    lab_ = TLAB[t].replace('Primary ', 'Primary\n') + f' {nt[t]}'          # two short lines end before the contradicted threads bend down
    ax.text(xs[1] + bw_ / 2 + 0.8, T0[t] + h / 2, lab_, fontsize=6.0, ha='left', va='center', zorder=6, linespacing=1.15)
for o in OUTS:
    h = no[o] * scale
    ax.add_patch(Rectangle((xs[2] - bw_ / 2, O0[o]), bw_, h, fc=OCOL[o], ec='#3A3A3A', lw=0.4, zorder=5))
    ax.text(xs[2] + bw_ / 2 + 1.0, O0[o] + h / 2, f'{OLAB[o]}\n{no[o]}', fontsize=6.0, ha='left', va='center', linespacing=1.1,
            color=ACC_D if o == 'contradicted' else INK, fontweight='bold' if o == 'contradicted' else 'normal')
for x, lab in zip(xs, ['Year (45 each)', 'Sample type', 'Outcome']): ax.text(x, 2.4, lab, fontsize=5.6, ha='center', va='center')
out(fig, 'C1_copd', 'f1c')

# ================================================================== D1  MGMT paired groups
fig, W, Hh = panel('f1d')
E = pd.read_csv(D / 'd6bd_estimates.csv'); E['se'] = ((E.estimate - E.fraction) * 100) ** 2
R = E.groupby(['scoring', 'method', 'lib']).se.mean().pow(0.5).rename('rmse').reset_index()
Pw = R.pivot_table(index=['method', 'lib'], columns='scoring', values='rmse').dropna(subset=['deposited', 'reads']).reset_index()
SHORT = {'Constrained least squares': 'CLS', 'nu-SVR (CIBERSORT)': 'ν-SVR', 'FARDEEP': 'FARDEEP', 'NNLS': 'NNLS', 'EPIC': 'EPIC'}
order = ['nu-SVR (CIBERSORT)', 'FARDEEP', 'NNLS', 'Constrained least squares', 'EPIC']
ax = ax_mm(fig, 9.0, 10.0, W - 10.0, Hh - 22.0)
ax.set_yscale('log'); ax.set_ylim(0.4, 200)
for g, m in enumerate(order):
    d = Pw[Pw.method == m]; x1, x2 = 2 * g, 2 * g + 0.9
    for v1, v2 in zip(d.deposited, d.reads): ax.plot([x1, x2], [v1, v2], color='#808080', lw=0.35, ls=(0, (2, 1.4)), alpha=0.8, zorder=2)
    for x_, v, col in [(x1, d.deposited, REC['deep']), (x2, d.reads, READS)]:
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.add_patch(Rectangle((x_ - 0.4, q1), 0.8, q3 - q1, fc='none', ec=col, lw=0.8, zorder=3))
        ax.plot([x_ - 0.4, x_ + 0.4], [med, med], color=col, lw=1.0, zorder=3)
    p = wilcoxon(d.deposited, d.reads).pvalue
    yb = 75.0
    ax.plot([x1, x1, x2, x2], [yb * 0.9, yb, yb, yb * 0.9], color=INK, lw=0.4)
    ax.text((x1 + x2) / 2, yb * 1.06, f'P = {p:.0e}'.replace('e-0', '×10$^{-').replace('e-', '×10$^{-') + ('}$' if 'e' in f'{p:.0e}' else ''), fontsize=5.0, ha='center', va='bottom')
    ax.text((x1 + x2) / 2, 260, SHORT[m], fontsize=5.6, ha='center', va='bottom')
ax.set_xlim(-0.6, 2 * len(order) - 0.5); ax.set_xticks(sum([[2 * g, 2 * g + 0.9] for g in range(len(order))], []))
ax.set_xticklabels(['L', 'R'] * len(order)); ax.set_yticks([1, 3, 10, 30]); ax.set_yticklabels(['1', '3', '10', '30']); ax.minorticks_off()
for t_, c_ in zip(ax.get_xticklabels(), [ctext(REC['deep']), ctext(READS)] * len(order)): t_.set_color(c_)
ax.set_ylabel('Error per mixture (RMSE, pp)', labelpad=1)
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
fig.text(9.0 / W, 1 - (Hh - 2.4) / Hh, f'L: against the deposited labels; R: against the reads;\n{len(Pw) // 5} mixtures per method; P, paired Wilcoxon', fontsize=5.0, va='center', color=MUT)
out(fig, 'D1_mgmt')

# ================================================================== B3  the 13 contradicted series as split matrices (PMC12983708 Fig. 3C)
fig, W, Hh = panel('f1b'); ax = canvas(fig, W, Hh)
NAME = {'GSE275070': 'two healthy subjects', 'GSE130888': 'two patients', 'GSE191041': 'two donors', 'GSE310542': 'two participants',
        'GSE174609': 'before/after treatment', 'GSE301351': 'tumour and blood', 'GSE116141': 'mucosa and blood', 'GSE242526': 'one donor',
        'GSE132672': 'one line', 'GSE235866': 'corrected controls', 'GSE331527': 'edited clones', 'GSE182694': 'MDA-MB-361', 'GSE249058': 'a replicate'}
order = sorted(DISC, key=lambda g: (T.loc[g, 'nl'], g))
n = len(order); cols = 7; size = min((W - 2.0) / cols - 2.4, (Hh - 2 * 5.2) / 2 - 1.0)
for k, gse in enumerate(order):
    r, c = divmod(k, cols); x = 1.0 + c * (size + 2.4) + (0 if r == 0 else (size + 2.4) / 2); y = 4.6 + r * (size + 5.4)
    M = tile(gse); ax.imshow(M, extent=(x, x + size, y + size, y), interpolation='nearest', zorder=2)
    ax.add_patch(Rectangle((x, y), size, size, fc='none', ec=FRM, lw=0.4, zorder=3))
    ax.add_patch(Rectangle((x, y - 3.4), size, 3.0, fc=REC['faint'], ec='none', zorder=1))
    ax.text(x + 0.6, y - 1.9, f"{gse}", fontsize=5.0, va='center', color=INK, zorder=3)
    ax.text(x + size - 0.6, y - 1.9, f"{int(T.loc[gse, 'nl'])} libs", fontsize=5.0, va='center', ha='right', color=MUT, zorder=3)
    ax.text(x + size / 2, y + size + 1.0, NAME[gse], fontsize=5.0, ha='center', va='top', color=ACC_D)
ax.set_xlim(0, W); ax.set_ylim(Hh, 0)
out(fig, 'B3_triangles')
