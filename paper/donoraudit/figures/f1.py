"""Figure 1, v6 (2026-11-16). One palette for the whole figure (kit6: record mauve, reads lavender, contradiction orange).
a  Prov-GigaPath-style overview strip (user pick 1a): one real series, GSE275070, walked through the audit. Its record card, a drawn
   read pileup that shows how a genotype is called, the real genotype barcodes of its eight libraries (48 variable sites read >= 20
   times in all eight), the pair matrix (record above the diagonal, reads below) and the call. Card rows, barcode rows and matrix
   rows share one y.
b  Neuropixels-style mosaic (user pick 1b, PMC12229894 Fig. 2i: one small map per unit filling the panel): all 189 testable series,
   one pair matrix each, one row per public year; contradicted series framed; the key sits in the empty corner of the short rows.
c  AQUA-FAANG-style alluvial (user pick 1c): all 405 sampled series, public year -> sample type -> outcome, every thread coloured
   by its outcome, the 13 contradicted series drawn on top.
d  DSAD-style paired lines (user pick 1d): GSE123604, a mixture benchmark whose deposited labels do not match its reads; every
   method x mixture error scored against the deposited labels and against the reads (thin), each method overall (bold).
Round 2 after two blind reviews (figures/v6/reviews): only confirmed contradicted pairs are orange (pairs flagged at first pass but
not confirmed are sand), tile key with triangle glyphs, nothing on the canvas edge, c fits its slot, d widened.
Colour stage 2026-11-17: every data colour from the kit6 roles (palettes8.json); 'flagged, not confirmed' is the light contradiction."""
import numpy as np, pandas as pd
import matplotlib.patheffects as pe
from matplotlib.colors import to_rgb
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrowPatch, PathPatch, Polygon
from matplotlib.path import Path as MPath
from kit6 import *
import figdata as F, figparts as X

CP = '/Volumes/ResearchData/Claude/cartprobe/raw/audit/geo'
T = X.geo_testable(); DISC = set(T.index[T.disc]); CONF = X.confirmed_pairs(DISC)
F.check(len(T) == int(val('geo_eval_n')) and len(DISC) == int(val('geo_E_n')), 'testable 189, contradicted 13')
SAND, GRU = ACC_L, NC                                       # flagged but not confirmed; reads unresolved (GT, genotype colours: kit6)
COL = {k: to_rgb(v) for k, v in dict(rs=REC['deep'], rd=REC['light'], ds=READS, dd=READS_LIGHT, un=GRU, acc=ACC, sand=SAND, wh='#FFFFFF').items()}


def arrow(ax, x0, x1, y):
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle='-|>,head_length=1.6,head_width=0.9', mutation_scale=1, lw=0.6,
                                 color='#3A3A3A', shrinkA=0, shrinkB=0))


def step(ax, x, n, title, sub):
    ax.text(x, 2.2, str(n), fontsize=7, fontweight='bold', va='center', ha='left', color=INK)
    ax.text(x + 2.6, 2.2, title, fontsize=6.2, va='center', ha='left', color=INK)
    ax.text(x, 5.6, sub, fontsize=5.0, va='center', ha='left', color=MUT)


def pair_image(gse, libs=None):
    """RGB pair matrix of a series. Upper triangle the record (mauve = same stated donor, faint mauve = different), lower triangle the
    reads (lavender = same person, faint lavender = different people, grey = unresolved). Confirmed contradicted pairs orange in both
    halves; pairs flagged at first pass but not confirmed, sand. Diagonal white."""
    libs = libs or X.series_libs(F.GEO, gse); P = X.series_pairs(F.GEO, gse); nl = len(libs)
    M = np.ones((nl, nl, 3)); ncon = 0
    for a in range(nl):
        for b in range(a + 1, nl):
            k = tuple(sorted((libs[a], libs[b])))
            cl, idn, _ = P.get(k, ('different', 'unresolved', None))
            dis = (cl == 'same' and idn == 'different') or (cl == 'different' and idn == 'same')
            if k in CONF: M[a, b] = M[b, a] = COL['acc']; ncon += 1; continue
            if dis: M[a, b] = M[b, a] = COL['sand']; continue
            M[a, b] = COL['rs'] if cl == 'same' else COL['rd']
            M[b, a] = COL['ds'] if idn == 'same' else COL['un'] if idn == 'unresolved' else COL['dd']
    return M, ncon


# ================================================================== a  one series through the audit
fig, W, Hh = panel('f1a'); ax = canvas(fig, W, Hh)
GSE = 'GSE275070'; LIBS = X.series_libs(F.GEO, GSE)
SM, _ = X._load(F.GEO); ST = SM.set_index('gsm').claim_donor.str.split(':').str[1]
NAMES = [ST[g].replace(' Subject', '') for g in LIBS]
F.check(len(LIBS) == 8 and NAMES[3] == 'Healthy 4' and NAMES[4] == 'Healthy 5', 'a: GSE275070 eight libraries in record order')
y0, rh = 11.4, 4.25                                        # first row top, row pitch (shared by card, barcodes, matrix)
ymid = lambda r: y0 + r * rh + rh / 2
ya = ymid(3.5)                                             # arrows run between the Healthy 4 and Healthy 5 rows
# 1 the record card
x1 = 1.0
step(ax, x1, 1, 'The record', f'{GSE}: eight stated subjects')
ax.add_patch(FancyBboxPatch((x1, y0 - 1.0), 29.5, 8 * rh + 2.0, boxstyle='round,pad=0,rounding_size=0.8', fc='white', ec=FRM, lw=0.45, zorder=2))
ax.add_patch(Rectangle((x1 + 0.5, y0 - 0.5), 1.1, 8 * rh + 1.0, fc=REC['deep'], ec='none', zorder=3))
for r, (g, nm) in enumerate(zip(LIBS, NAMES)):
    ax.text(x1 + 2.8, ymid(r), g, fontsize=5.0, color=MUT, va='center', zorder=3)
    ax.text(x1 + 15.4, ymid(r), nm, fontsize=5.6, color=INK, va='center', zorder=3)
    if r: ax.plot([x1 + 2.4, x1 + 28.9], [y0 + r * rh, y0 + r * rh], color=GRL, lw=0.35, zorder=3)
arrow(ax, x1 + 30.4, x1 + 34.4, ya)
# 2 reads at known SNPs: drawn pileup, the call at each site
x2 = 36.6
step(ax, x2, 2, 'Reads at known SNPs', f"first million reads; {val('panel_n')} sites")
gx0, gx1, gy = x2 + 0.3, x2 + 27.6, y0 + 22.6
snp = [gx0 + 5.0, gx0 + 13.5, gx0 + 22.0]; geno = [0, 1, 2]
for sx in snp: ax.plot([sx, sx], [y0 + 2.4, gy + 0.6], color=GRY, lw=0.3, ls=(0, (1.2, 1)), zorder=0)
for k, st in enumerate([0.0, 9.0, 3.5, 12.5, 6.5, 1.5, 11.0, 4.5, 8.0]):
    yy = gy - 1.5 - k * 1.95; s_, e_ = gx0 + st, gx0 + st + 15.0
    ax.add_patch(FancyBboxPatch((s_, yy - 0.55), e_ - s_, 1.1, boxstyle='round,pad=0,rounding_size=0.3', fc=tint(READS, 0.8), ec=READS, lw=0.3))
    for sx, gg in zip(snp, geno):
        if s_ + 0.6 < sx < e_ - 0.6:
            alt = gg == 2 or (gg == 1 and k % 2 == 0)
            ax.add_patch(Rectangle((sx - 0.6, yy - 0.55), 1.2, 1.1, fc=READS if alt else 'white', ec=READS_DIFF, lw=0.3, zorder=3))
ax.plot([gx0, gx1], [gy, gy], color='#3A3A3A', lw=0.7)
ax.add_patch(Rectangle((gx0, y0 + 0.1), 1.2, 1.1, fc=READS, ec=READS_DIFF, lw=0.3)); ax.text(gx0 + 1.8, y0 + 0.65, 'alternative', fontsize=5.0, color=MUT, va='center')
ax.add_patch(Rectangle((gx0 + 13.6, y0 + 0.1), 1.2, 1.1, fc='white', ec=READS_DIFF, lw=0.3)); ax.text(gx0 + 15.4, y0 + 0.65, 'reference allele', fontsize=5.0, color=MUT, va='center')
bw = 44.0 / 48
for sx, gg, lab in zip(snp, geno, ['both\nreference', 'one of\neach', 'both\nalternative']):
    ax.add_patch(Rectangle((sx - bw / 2, gy + 1.3), bw - 0.12, rh - 0.9, fc=GT[gg], ec='none'))
    ax.text(sx, gy + 5.2, lab, fontsize=5.0, color=MUT, ha='center', va='top', linespacing=1.05)
arrow(ax, x2 + 29.0, x2 + 33.0, ya)
# 3 genotype barcodes (real)
x3 = 70.6
cov = {}
for g in LIBS:
    z = np.load(f'{CP}/fp/{g}.npz'); dp = z['nuc_ref'] + z['nuc_alt']; m = dp >= 20
    cov[g] = dict(zip(z['nuc_idx'][m], z['nuc_alt'][m] / dp[m]))
common = sorted(set.intersection(*[set(c) for c in cov.values()]))
G = np.array([[cov[g][s] for s in common] for g in LIBS]); GEN = np.where(G < 0.1, 0, np.where(G > 0.9, 2, 1))
var = np.where((GEN != GEN[0]).any(0))[0]
pick = np.sort(np.random.default_rng(7).choice(var, 48, replace=False)); B = GEN[:, pick]
F.check(not (((B[3] == 0) & (B[4] == 2)) | ((B[3] == 2) & (B[4] == 0))).any() and len(common) > 1500, 'a: no opposite homozygote between Healthy 4 and 5')
step(ax, x3, 3, 'Genotype barcodes', '48 variable sites, each read ≥20 times in all eight')
for r in range(8):
    for c_ in range(48):
        ax.add_patch(Rectangle((x3 + c_ * bw, y0 + r * rh + 0.45), bw - 0.12, rh - 0.9, fc=GT[B[r, c_]], ec='none'))
ax.plot([x3 + 44.5, x3 + 45.3, x3 + 45.3, x3 + 44.5], [y0 + 3 * rh + 0.5, y0 + 3 * rh + 0.5, y0 + 5 * rh - 0.5, y0 + 5 * rh - 0.5], color=ACC, lw=0.8)
arrow(ax, x3 + 47.2, x3 + 51.2, ya)
# 4 the pair matrix
x4 = 122.8; cs = rh
M, ncon = pair_image(GSE, LIBS)
F.check(ncon == 1, 'a: one contradicted pair')
step(ax, x4, 4, 'Every pair compared', 'opposite homozygotes per shared site')
for a in range(8):
    for b in range(8):
        ax.add_patch(Rectangle((x4 + b * cs, y0 + a * cs), cs, cs, fc=M[a, b], ec='white', lw=0.5))
ax.plot([x4, x4 + 8 * cs], [y0, y0 + 8 * cs], color='white', lw=0.8)
ax.add_patch(Rectangle((x4, y0), 8 * cs, 8 * cs, fc='none', ec=FRM, lw=0.45))
ax.text(x4 + 8 * cs, y0 - 0.8, 'above the diagonal: the record', fontsize=5.0, color=ctext(REC['deep']), ha='right', va='bottom')
ax.text(x4, y0 + 8 * cs + 0.8, 'below the diagonal: the reads', fontsize=5.0, color=ctext(READS), ha='left', va='top')
arrow(ax, x4 + 8 * cs + 1.0, x4 + 8 * cs + 5.0, ya)
# 5 the call
x5 = x4 + 8 * cs + 6.2
step(ax, x5, 5, 'The call', '')
S0, ii, jj, nn, oo = F.allpairs(); gi = {g: k for k, g in enumerate(S0.gsm)}
a_, b_ = gi[LIBS[3]], gi[LIBS[4]]; mm = ((ii == a_) & (jj == b_)) | ((ii == b_) & (jj == a_))
nsh, nop = int(nn[mm][0]), int(oo[mm][0])
ax.text(x5, y0 + 3.4, 'Healthy 4 and 5', fontsize=5.8, fontweight='bold', color=INK, va='top')
ax.text(x5, y0 + 6.8, f'{nop} opposite\nhomozygotes at\n{nsh:,} shared sites', fontsize=5.2, color=MUT, va='top', linespacing=1.05)
ax.text(x5, ya, 'one person', fontsize=6.4, fontweight='bold', color=ACC_D, va='center')
ax.plot([x5, W - 1.0], [y0 + 20.6, y0 + 20.6], color=GRL, lw=0.4)
ax.text(x5, y0 + 22.0, f"{val('geo_E_n')} of {val('geo_eval_n')}", fontsize=8.5, fontweight='bold', color=ACC_D, va='top')
ax.text(x5, y0 + 26.2, 'testable series\ncontradict their\nrecords (b)', fontsize=5.2, color=MUT, va='top', linespacing=1.05)
save(fig, 'f1a')

# ================================================================== b  all 189 testable series
fig, W, Hh = panel('f1b'); ax = canvas(fig, W, Hh)
SO = {'primary_tissue': 0, 'primary_culture': 1, 'organoid': 2, 'cell_line': 3}
T['so'] = T.stratum.map(SO).fillna(4)
NL = SM[SM.gse.isin(T.index)].groupby('gse').size(); T['nl'] = NL
yrs = sorted(T.year.unique()); maxn = T.groupby('year').size().max()
xl, xr, ytop = 8.0, W - 13.0, 0.6
pitch = (xr - xl) / maxn; ts = pitch - 0.7; rp = (Hh - ytop - 0.6) / len(yrs)
F.check(ts <= rp - 0.5, 'b: tiles fit their rows')
ends = {}
for r, y_ in enumerate(yrs):
    d = T[T.year == y_].sort_values(['so', 'nl'], ascending=[True, False]); yy = ytop + r * rp
    ax.text(xl - 1.6, yy + ts / 2, str(int(y_)), fontsize=5.4, ha='right', va='center', color=INK)
    for k, gse in enumerate(d.index):
        M, _ = pair_image(gse); xx = xl + k * pitch
        ax.imshow(M, extent=(xx, xx + ts, yy + ts, yy), interpolation='nearest', zorder=2)
        on = gse in DISC
        ax.add_patch(Rectangle((xx, yy), ts, ts, fc='none', ec=GRY, lw=0.3, zorder=3))
        if on: ax.add_patch(Rectangle((xx - 0.28, yy - 0.28), ts + 0.56, ts + 0.56, fc='none', ec=ACC_D, lw=0.7, zorder=3))
    nd = int(d.index.isin(list(DISC)).sum()); xe = xl + len(d) * pitch + 0.6; ends[y_] = xe
    ax.text(xe, yy + ts / 2, f'{nd} of {len(d)}', fontsize=5.3, ha='left', va='center', color=ACC_D if nd else MUT, fontweight='bold' if nd else 'normal')
ax.set_xlim(0, W); ax.set_ylim(Hh, 0)
# key in the empty corner right of the two shortest rows: triangles teach which half is which
kx = max(ends[yrs[0]], ends[yrs[1]]) + 9.0; ky = ytop + 0.6; kp = (2 * rp - 1.6) / 4


def tri(x, y, col, upper, s=2.2):
    pts = [(x, y), (x + s, y), (x + s, y + s)] if upper else [(x, y), (x, y + s), (x + s, y + s)]
    ax.add_patch(Polygon(pts, closed=True, fc=col, ec=GRY, lw=0.25))


ENT = [[('tri', REC['deep'], True, 'record: same stated donor'), ('tri', REC['light'], True, 'record: different donors'),
        ('tri', READS, False, 'reads: same person'), ('tri', READS_LIGHT, False, 'reads: different people')],
       [('tri', GRU, False, 'reads: unresolved'), ('sq', ACC, None, 'contradicted pair'), ('sq', SAND, None, 'flagged, not confirmed'),
        ('frame', ACC_D, None, 'contradicted series (n of N)')]]
for c_, col_ in enumerate(ENT):
    for r_, (kind, colr, up, lab) in enumerate(col_):
        x = kx + c_ * 31.0; y = ky + r_ * kp
        if kind == 'tri': tri(x, y, colr, up)
        elif kind == 'sq': ax.add_patch(Rectangle((x, y), 2.2, 2.2, fc=colr, ec='none'))
        else: ax.add_patch(Rectangle((x + 0.2, y + 0.2), 1.8, 1.8, fc='white', ec=colr, lw=0.7))
        ax.text(x + 3.0, y + 1.1, lab, fontsize=5.0, va='center', color=INK)
F.check(kx + 31.0 + 30 < W, 'b: key fits')
save(fig, 'f1b')

# ================================================================== c  all 405 sampled series
fig, W, Hh = panel('f1c'); ax = canvas(fig, W, Hh)
DR = F.q('select gse, year from audit_geo_drawn'); SS = F.q(f'select gse, stratum from {F.GEO}_series').set_index('gse')
F.check(len(DR) == int(val('drawn_n')), 'c: 405 drawn')
DR['type'] = DR.gse.map(SS.stratum).fillna('no reads').replace({'excluded': 'other', 'other': 'other'})
DR['out'] = np.where(DR.gse.isin(list(DISC)), 'contradicted', np.where(DR.gse.isin(T.index), 'consistent', np.where(DR.type == 'no reads', 'no reads', 'no testable pair')))
TYPES = ['primary_tissue', 'primary_culture', 'organoid', 'cell_line', 'other', 'no reads']
TLAB = {'primary_tissue': 'Primary tissue', 'primary_culture': 'Primary culture', 'organoid': 'Organoid', 'cell_line': 'Cell line', 'other': 'Other', 'no reads': 'No reads'}
OUTS = ['consistent', 'contradicted', 'no testable pair']
OLAB = {'consistent': 'reads agree\nwith the record', 'contradicted': 'reads contradict\nthe record', 'no testable pair': 'no pair the\nrecord relates'}
OCOL = {'consistent': READS, 'contradicted': ACC, 'no testable pair': NC}
FCOL = {'consistent': READS, 'contradicted': ACC, 'no testable pair': NC, 'no reads': G4}
FA = {'consistent': 0.32, 'contradicted': 1.0, 'no testable pair': 0.3, 'no reads': 0.5}
ONAME = OUTS + ['no reads']
YRS = sorted(DR.year.unique())
xs = [9.0, 42.0, 74.0]; bw_ = [2.0, 16.0, 2.4]; top, bot, gy_, gt_ = 6.4, Hh - 1.4, 1.0, 1.5
scale = (bot - top - gy_ * (len(YRS) - 1)) / len(DR)
ny = DR.groupby('year').size(); nt = DR.groupby('type').size(); no = DR[DR.out != 'no reads'].groupby('out').size()


def stack(cats, counts, g):
    tot = sum(counts[c] for c in cats) * scale + g * (len(cats) - 1); out = {}; y = top + ((bot - top) - tot) / 2
    for c in cats: out[c] = y; y += counts[c] * scale + g
    return out


Y0 = stack(YRS, ny, gy_); T0 = stack(TYPES, nt, gt_); O0 = stack(OUTS, no, gt_)


def ribbon(xa, ya_, xb, yb, h, col, alpha, z=1):
    c = (xa + xb) / 2
    verts = [(xa, ya_), (c, ya_), (c, yb), (xb, yb), (xb, yb + h), (c, yb + h), (c, ya_ + h), (xa, ya_ + h), (xa, ya_)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MPath(verts, codes), fc=col, ec='white' if z > 1 else 'none', alpha=alpha, lw=0.35 if z > 1 else 0, zorder=z))


DR['to'] = DR.type.map({t: i for i, t in enumerate(TYPES)}); DR['oo'] = DR.out.map({k: i for i, k in enumerate(ONAME)})
cy = dict(Y0); tin = {}
for t in TYPES:
    d = DR[DR.type == t].groupby(['oo', 'year']).size().reset_index(name='n'); y = T0[t]
    for oo_, yr, n_ in d.itertuples(index=False): tin[(t, oo_, yr)] = y; y += n_ * scale
for yr, to, oo_, n_ in DR.groupby(['year', 'to', 'oo']).size().reset_index(name='n').itertuples(index=False):
    t = TYPES[to]; h = n_ * scale; o = ONAME[oo_]
    ribbon(xs[0] + bw_[0] / 2, cy[yr], xs[1] - bw_[1] / 2, tin[(t, oo_, yr)], h, FCOL[o], FA[o], z=4 if o == 'contradicted' else 1)
    cy[yr] += h
co = dict(O0)
for t in TYPES:
    y = T0[t]
    for oo_, n_ in DR[DR.type == t].groupby('oo').size().items():
        o = ONAME[oo_]; h = n_ * scale
        if o != 'no reads':
            ribbon(xs[1] + bw_[1] / 2, y, xs[2] - bw_[2] / 2, co[o], h, FCOL[o], FA[o], z=4 if o == 'contradicted' else 1); co[o] += h
        y += h
for yr in YRS:
    ax.add_patch(Rectangle((xs[0] - bw_[0] / 2, Y0[yr]), bw_[0], ny[yr] * scale, fc=G3, ec='none', zorder=5))
    ax.text(xs[0] - bw_[0] / 2 - 0.9, Y0[yr] + ny[yr] * scale / 2, f'{int(yr)}', fontsize=5.3, ha='right', va='center')
for t in TYPES:
    h = nt[t] * scale
    ax.add_patch(FancyBboxPatch((xs[1] - bw_[1] / 2, T0[t]), bw_[1], h, boxstyle='round,pad=0,rounding_size=0.5', fc=GRF if t != 'no reads' else 'white', ec=FRM, lw=0.4, zorder=5))
    if h >= 5.0: ax.text(xs[1], T0[t] + h / 2, f'{TLAB[t]}\n{nt[t]}', fontsize=5.2, ha='center', va='center', color=INK, linespacing=1.1, zorder=6)
    elif h >= 2.6: ax.text(xs[1], T0[t] + h / 2, f'{TLAB[t]} {nt[t]}', fontsize=5.2, ha='center', va='center', color=INK, zorder=6)
    else: ax.text(xs[1] - bw_[1] / 2 - 0.8, T0[t] + h / 2, f'{TLAB[t]} {nt[t]}', fontsize=5.0, ha='right', va='center', color=MUT, zorder=6,
                  bbox=dict(boxstyle='square,pad=0.15', fc='white', ec='none'))
for o in OUTS:
    h = no[o] * scale
    ax.add_patch(Rectangle((xs[2] - bw_[2] / 2, O0[o]), bw_[2], h, fc=OCOL[o], ec='none', zorder=5))
    ax.text(xs[2] + bw_[2] / 2 + 1.0, O0[o] + h / 2, f'{OLAB[o]}\n{no[o]}', fontsize=5.3 if o != 'contradicted' else 5.6, ha='left', va='center', linespacing=1.15,
            color=ACC_D if o == 'contradicted' else INK, fontweight='bold' if o == 'contradicted' else 'normal')
for x, lab in zip(xs, ['Year (45 each)', 'Sample type', 'Outcome']):
    ax.text(x, 2.6, lab, fontsize=5.6, ha='center', va='center', color=INK)
save(fig, 'f1c')

# ================================================================== d  the mislabelled benchmark
fig, W, Hh = panel('f1d')
E = pd.read_csv(D / 'd6bd_estimates.csv'); SC = pd.read_csv(D / 'd6_scores.csv')
E['se'] = ((E.estimate - E.fraction) * 100) ** 2
R = E.groupby(['scoring', 'method', 'lib']).se.mean().pow(0.5).rename('rmse').reset_index()
Pw = R.pivot_table(index=['method', 'lib'], columns='scoring', values='rmse').dropna(subset=['deposited', 'reads'])
AX, AY, AW, AH = 11.0, 2.0, 37.0, Hh - 10.5   # v8: wider and lower, closer to c's baseline
ax = ax_mm(fig, AX, AY, AW, AH); YL = (0.4, 70.0)
for (m, lib), r in Pw.iterrows():
    ax.plot([0, 1], [r.deposited, r.reads], color=G4, lw=0.25, alpha=0.55, zorder=1)   # each mixture: context
SHORT = {'Constrained least squares': 'Constrained LS', 'nu-SVR (CIBERSORT)': 'ν-SVR (CIBERSORT)'}
ends, starts = [], []
for m, d in SC[SC.scoring.isin(['deposited', 'reads'])].groupby('method'):
    a = d[d.scoring == 'deposited'].rmse.iloc[0]; b = d[d.scoring == 'reads'].rmse.iloc[0]
    ax.plot([0, 1], [a, b], color=INK, lw=0.8, zorder=3, path_effects=[pe.Stroke(linewidth=1.6, foreground='white'), pe.Normal()])
    ax.scatter([0], [a], s=10, color=REC['deep'], zorder=4, lw=0.3, edgecolors='white'); ax.scatter([1], [b], s=10, color=READS, zorder=4, lw=0.3, edgecolors='white')
    ends.append((b, f'{SHORT.get(m, m)}  {b:.1f}', a / b)); starts.append(a)
ax.set_yscale('log'); ax.set_ylim(*YL); ax.set_xlim(-0.42, 1.08)
ax.set_yticks([1, 3, 10, 30]); ax.set_yticklabels(['1', '3', '10', '30']); ax.minorticks_off()
ax.set_xticks([0, 1]); ax.set_xticklabels(['deposited labels', 'the reads'])
for t, c in zip(ax.get_xticklabels(), [ctext(REC['deep']), ctext(READS)]): t.set_color(c)
ax.set_xlabel('scored against', labelpad=2.2, color=MUT, fontsize=6.0)
ax.set_ylabel('Error per mixture (RMSE, percentage points)')
ax.text(-0.07, np.mean(starts), f'{min(starts):.1f}–{max(starts):.1f}', fontsize=5.2, ha='right', va='center', color=ctext(REC['deep']))
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
fold = sorted(f for _, _, f in ends)
ax.text(1.04, 45, f'{fold[0]:.1f}- to {fold[-1]:.0f}-fold\nlower against\nthe reads', fontsize=5.2, ha='right', va='top', color=ctext(READS), linespacing=1.05)
y_of = lambda v: AY + AH * (1 - (np.log10(v) - np.log10(YL[0])) / (np.log10(YL[1]) - np.log10(YL[0])))
want = np.array([y_of(v) for v, _, _ in ends]); labs = [l for _, l, _ in ends]
order = np.argsort(want); ys = []
for k in order: ys.append(want[k] if not ys else max(want[k], ys[-1] + 3.0))
shift = max(0, ys[-1] - (AY + AH - 1.0)); ys = [y - shift for y in ys]
x0 = AX + AW * (1 + 0.42) / 1.50 + 0.6
for y, k in zip(ys, order):
    fig.lines.append(plt.Line2D([x0 / W, (x0 + 2.6) / W], [1 - want[k] / Hh, 1 - y / Hh], transform=fig.transFigure, color=FRM, lw=0.35))
    fig.text((x0 + 3.0) / W, 1 - y / Hh, labs[k], fontsize=5.2, va='center', color=INK)
ax.text(0.02, 0.02, f'thin: {len(Pw) // 5} mixtures × 5 methods\nbold: each method overall', transform=ax.transAxes, fontsize=5.0, color=MUT, va='bottom', linespacing=1.05)
for yv in (1, 3, 10, 30): ax.axhline(yv, color=GRF, lw=0.5, zorder=0)
save(fig, 'f1d')
print('fold range', round(fold[0], 1), round(fold[-1], 1))
