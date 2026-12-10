"""Fig. 3 pilots (2026-11-17, same process as p1.py / p2.py, now under the finished figure system: figkit WORKFLOW.md, type sizes
FA 6 / FF 5, open L-axes, facet text inside the plot).
Stage 1 gave Fig. 3 the HLCA figure (PMC10287567_F2) as its main reference; two of its panels fit panel a:
  A1  ranking table (HLCA d): one row per flagged series on alternating bands, one glyph column per check, the exit glyph coloured
      by why the series was set aside; the step-down estimate on the same columns above.
  A2  alluvial (HLCA b): the 29 flagged series as threads through the six checks, exits dropping to a lane coloured by reason, the
      kept series split by what the linked paper says at the last level; the step-down estimate on the same columns above.
  B1  dodged forest with facet header strips (PMC13004675_F6): sample types along x, the two series-level endpoints dodged, sex once.
  C2  bars over stacked composition (PMC10752370_F3 C,D): share per year on top, every testable series as one block in its year's
      stack below, coloured by sample type, contradicted series orange.
The v6 panels (figures/v6/panels) stand as the alternatives. Output: figures/v6/pilots/<name>.png; with a slot name, the v7 panel SVG."""
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle, PathPatch
from matplotlib.path import Path as MPath
from statsmodels.stats.proportion import proportion_confint
from kit6 import *
import figparts as X

OUTP = V6 / 'pilots'; OUTP.mkdir(exist_ok=True)
V7P = ROOT / 'figures' / 'v7' / 'panels'; V7P.mkdir(parents=True, exist_ok=True)


def out(fig, name, slot_name=None):
    if slot_name:
        p = V7P / f'{slot_name}.svg'; audit.sidecar(fig, p, None); fig.savefig(p, transparent=True, dpi=600)
    fig.savefig(OUTP / f'{name}.png', dpi=600, facecolor='white'); plt.close(fig); print(name, slot_name or '')


L = pd.read_csv(D / 'd3a_layers.csv').set_index('gse_a'); LC = list(L.columns)
SR = pd.read_csv(D / 'd3_series.csv').set_index('gse'); SE = pd.read_csv(D / 'd3_sensitivity.csv'); EP = pd.read_csv(D / 'd3c_endpoints.csv')
PA = pd.read_csv(D / 'd3d_papers.csv').set_index('gse')
L = L.astype(object).where(L.notna(), False).astype(bool); fl = L[L[LC[0]]].join(SR)
fl['last'] = fl[LC].apply(lambda r: max(k for k, c in enumerate(LC) if r[c]), axis=1)
fl['paper_ok'] = [bool(PA.loc[g, 'counted_F']) if g in PA.index else False for g in fl.index]
if not (len(fl) == int(val('geo_prespec_n')) and int((fl['last'] >= 4).sum()) == int(val('geo_E_n'))): raise SystemExit('a: 29 flagged, 13 at E')
REASON = {'GSE197036': 'donors of both sexes share one genotype', 'GSE151878': 'co-culture stated in the record', 'GSE220468': 'cells from matching cords',
          'GSE121477': 'fibroblasts sorted from a co-culture', 'GSE135202': 'two separate collections', 'GSE173252': 'record ambiguous',
          'GSE214607': 'fetal villi beside maternal decidua', 'GSE237070': 'spatial library', 'GSE338025': 'DNA methylation libraries',
          'GSE242790': 'T-cell receptor libraries', 'GSE163018': 'chromatin accessibility', 'GSE107073': 'chromatin accessibility',
          'GSE146981': 'call did not recur', 'GSE269521': 'call did not recur', 'GSE118127': 'intransitive calls at depth',
          'GSE267108': 'partner holds few human reads', 'GSE191041': 'duplicate libraries of two passages'}
# why a series left, by the check it left at (1 = record read ... 5 = paper read); colours carry the paper's meanings:
# the record explains it (mauve), the library is not expression data (grey), the reads do not hold up (lavender), the paper explains it
EXIT = {1: ('record explains it', REC['mid']), 2: ('not expression data', '#A9ADB5'), 3: ('call did not recur', RDS['mid']),
        4: ('calls not consistent', RDS['deep']), 5: ('paper explains it', REC['deep'])}
VERD = {'contradicts paper': 'the paper says otherwise too', 'contradicts record': 'the paper is silent',
        'contradicts record (paper not accessible)': 'the paper is not accessible',
        'contradicts record (record internally inconsistent)': 'the record contradicts itself'}
TYPES = ['primary_tissue', 'primary_culture', 'organoid', 'cell_line']
TLAB = {'primary_tissue': 'Primary tissue', 'cell_line': 'Cell line', 'organoid': 'Organoid', 'primary_culture': 'Primary culture'}
TCOL = {'primary_tissue': '#5E9F9A', 'primary_culture': '#D8B66A', 'organoid': '#B07A8C', 'cell_line': '#7484BC'}   # as in Fig. 1c
HEAD6 = ['Flagged', 'Record\nread', 'Expression\nonly', 'Deeper\nreads', 'Calls\nconsistent', 'Paper\nread']
SH = [SE[(SE.layer == lc) & (SE.stratum == 'all')].iloc[0] for lc in LC]
NK = [int(s.with_discrepancy) for s in SH]
fl['exit'] = [0 if (r['last'] >= 4 and r['paper_ok']) else (5 if r['last'] >= 4 else r['last'] + 1) for _, r in fl.iterrows()]
e5 = SH[4]


def stepdown(fig, x0, y0, w, h, xs_mm, hot=4, labels=True):
    """Weighted share at each check (dot + 95% CI) on the panel's check columns (xs_mm: column centres in panel mm)."""
    sx = ax_mm(fig, x0, y0, w, h); sx.patch.set_alpha(0)
    for c, s in enumerate(SH):
        xc = xs_mm[c] - x0; h_ = c == hot; col = ACC_D if h_ else INK
        sx.plot([xc, xc], [100 * s.lo, 100 * s.hi], color=col, lw=1.0 if h_ else 0.6, solid_capstyle='butt')
        sx.scatter([xc], [100 * s.share], s=22 if h_ else 10, color=ACC if h_ else 'white', edgecolor=col, lw=0.7, zorder=3)
        if labels and not h_: sx.text(xc + 1.0, 100 * s.share, f'{100 * s.share:.1f}', fontsize=FF, va='center', ha='left')
    sx.set_xlim(0, w); sx.set_ylim(0, 22); sx.set_yticks([0, 10, 20]); sx.set_yticklabels(['0', '10%', '20%']); sx.set_xticks([])
    for sp in ('top', 'right', 'bottom'): sx.spines[sp].set_visible(False)
    sx.set_ylabel('Share of\nseries', fontsize=FA, labelpad=1, linespacing=1.0)
    return sx


def thread(ax, xa, ya_, xb, yb, h, col, alpha, z, ec='white'):
    c = (xa + xb) / 2
    verts = [(xa, ya_), (c, ya_), (c, yb), (xb, yb), (xb, yb + h), (c, yb + h), (c, ya_ + h), (xa, ya_ + h), (xa, ya_)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MPath(verts, codes), fc=col, ec=ec, alpha=alpha, lw=0.15, zorder=z))


# ------------------------------------------------------------------ A1  ranking table (HLCA d)
fig, W, Hh = panel('f3a'); ax = canvas(fig, W, Hh)
GX, CW, GY = 23.0, 8.5, 31.0
XS = [GX + (c + 0.5) * CW for c in range(6)]
rows = fl.assign(st=fl['exit'].replace(0, 99), so=fl.stratum.map({t: i for i, t in enumerate(TYPES)}).fillna(9)).sort_values(['st', 'so'], ascending=[False, True])
rp = (Hh - GY - 0.6) / len(rows); g_ = 0.72 * rp
RX = GX + 6 * CW + 1.6
ax.add_patch(Rectangle((XS[4] - CW / 2, 1.0), CW, Hh - 1.4, fc=ACC_L, alpha=0.25, ec='none', zorder=0))
stepdown(fig, GX, 2.0, 6 * CW, 16.0, XS)
ax.text(RX, 5.0, f"{val('geo_E_n')} of {val('geo_eval_n')} series", fontsize=FT, fontweight='bold', color=ACC_D, va='center')
ax.text(RX, 9.4, f"{100 * e5.share:.1f}% ({100 * e5.lo:.1f}–{100 * e5.hi:.1f}%)", fontsize=8.0, fontweight='bold', color=ACC_D, va='center')
ax.text(RX, 13.2, 'still counted after the fifth\ncheck: the estimate (95% CI)', fontsize=FF, va='top', linespacing=1.1)
for c, h in enumerate(HEAD6): ax.text(XS[c], GY - 1.0, h, fontsize=FF, ha='center', va='bottom', linespacing=1.0)
ax.text(GX - 3.4 + g_ / 2, GY - 1.0, 'type', fontsize=FF, ha='center', va='bottom', color=MUT)
ax.text(0.6, GY - 1.0, 'flagged series', fontsize=FF, ha='left', va='bottom', color=MUT)
for i_, t in enumerate(TYPES):
    kx = 0.6; ky = 20.0 + i_ * 2.1
    ax.add_patch(Rectangle((kx, ky - 0.7), 1.4, 1.4, fc=TCOL[t], ec='none')); ax.text(kx + 2.0, ky, TLAB[t], fontsize=FF, va='center')
ax.text(RX, GY - 1.0, 'why set aside / what the paper says', fontsize=FF, ha='left', va='bottom', color=MUT)
for r, (g, row) in enumerate(rows.iterrows()):
    y = GY + r * rp; yc = y + rp / 2; ex = int(row['exit'])
    if r % 2 == 0: ax.add_patch(Rectangle((0.2, y), W - 0.4, rp, fc='#E9EAED', ec='none', zorder=0))
    kept = ex in (0, 5)
    ax.text(0.6, yc, g, fontsize=FF, va='center', fontweight='bold' if kept else 'normal')
    ax.add_patch(Rectangle((GX - 3.4, yc - g_ / 2), g_, g_, fc=TCOL.get(row.stratum, GRY), ec='none'))
    last_in = 5 if ex == 0 else ex - 1
    for c in range(last_in + 1):
        ax.add_patch(Rectangle((XS[c] - g_ / 2, yc - g_ / 2), g_, g_, fc=ACC, ec=ACC_D, lw=0.3, zorder=2))
    if ex:
        lab, col = EXIT[ex]
        ax.add_patch(Rectangle((XS[ex] - g_ / 2, yc - g_ / 2), g_, g_, fc=col, ec='#5D6470', lw=0.3, zorder=2))
        ax.text(RX, yc, REASON.get(g, ''), fontsize=FF, va='center', color='#3A3A3A')
    else:
        ax.text(RX, yc, VERD[PA.loc[g, 'class']], fontsize=FF, va='center', color=ACC_D if PA.loc[g, 'class'] == 'contradicts paper' else INK)
# key, inside the free strip under the estimate
KEY = [('still counted', ACC)] + [(lab, col) for lab, col in EXIT.values()]
for i_, (lab, col) in enumerate(KEY):
    kx = RX + (i_ // 3) * 20.0; ky = 19.2 + (i_ % 3) * 2.5
    ax.add_patch(Rectangle((kx, ky - g_ / 2), g_, g_, fc=col, ec=ACC_D if i_ == 0 else '#5D6470', lw=0.3))
    ax.text(kx + g_ + 0.8, ky, lab, fontsize=FF, va='center')
out(fig, 'A1_table')

# ------------------------------------------------------------------ A2  alluvial through the checks (HLCA b)
fig, W, Hh = panel('f3a'); ax = canvas(fig, W, Hh)
XS = [15.0 + c * 13.4 for c in range(6)]; bw = 2.2
u = 1.2; TOPF = 33.0
LANE = TOPF + 29 * u + 3.0
ax.add_patch(Rectangle((XS[4] - 6.0, 1.0), 12.0, LANE - 1.4, fc=ACC_L, alpha=0.25, ec='none', zorder=0))
stepdown(fig, XS[0] - 5.0, 3.0, XS[5] - XS[0] + 10.0, 21.0, XS)
for c, h in enumerate(HEAD6): ax.text(XS[c], TOPF - 3.6, h, fontsize=FF, ha='center', va='bottom', linespacing=1.0)
# order: series that stay longest on top; within a level by sample type
order = fl.assign(st=fl['exit'].replace(0, 99), so=fl.stratum.map({t: i for i, t in enumerate(TYPES)}).fillna(9)).sort_values(['st', 'so'], ascending=[False, True])
ids = list(order.index)
alive = {c: [g for g in ids if (order.loc[g, 'exit'] == 0 or order.loc[g, 'exit'] > c)] for c in range(6)}
ypos = {c: {g: TOPF + i * u for i, g in enumerate(alive[c])} for c in range(6)}
# exit nodes in the lane below, one per check
lane_y = {}
for ex in range(1, 6):
    gs = [g for g in ids if order.loc[g, 'exit'] == ex]
    lane_y[ex] = {g: LANE + i * u for i, g in enumerate(gs)}
for c in range(5):
    for g in alive[c]:
        if g in alive[c + 1]:
            thread(ax, XS[c] + bw / 2, ypos[c][g], XS[c + 1] - bw / 2, ypos[c + 1][g], u, ACC, 0.85, 2)
        else:
            col = EXIT[c + 1][1]
            thread(ax, XS[c] + bw / 2, ypos[c][g], XS[c + 1] - bw / 2, lane_y[c + 1][g], u, col, 0.75, 1)
for c in range(6):
    n = len(alive[c]); ax.add_patch(Rectangle((XS[c] - bw / 2, TOPF), bw, n * u, fc=ACC_D if c == 4 else ACC, ec='#3A3A3A', lw=0.4, zorder=5))
    ax.text(XS[c], TOPF - 0.5, f'{n}', fontsize=FF, ha='center', va='bottom', fontweight='bold' if c == 4 else 'normal', color=ACC_D if c == 4 else INK, zorder=6)
for ex in range(1, 6):
    n = len(lane_y[ex]); lab, col = EXIT[ex]
    ax.add_patch(Rectangle((XS[ex] - bw / 2, LANE), bw, n * u, fc=col, ec='#3A3A3A', lw=0.4, zorder=5))
    lt = {1: 'record\nexplains it', 2: 'other\nassays', 3: 'did not\nrecur', 4: 'not\nconsistent', 5: 'paper\nexplains it'}[ex]
    a_, b_ = lt.split('\n')
    ax.text(XS[ex], LANE + n * u + 0.7, f'{n} {a_}\n{b_}', fontsize=FF, ha='center', va='top', linespacing=1.0, color='#3A3A3A')
ax.text(XS[0], LANE + 0.6, 'set\naside', fontsize=FF, ha='center', va='top', color=MUT, linespacing=1.0)
# the kept series at the paper level, split by what the paper says (HLCA level 3 with labels on the right)
from layout.labels import spread
keptF = [g for g in alive[5]]; yv = TOPF; vx = XS[5] + bw / 2 + 3.2
vc = pd.Series([PA.loc[g, 'class'] for g in keptF]).value_counts(); segs = []
for cls in ['contradicts paper', 'contradicts record', 'contradicts record (paper not accessible)', 'contradicts record (record internally inconsistent)']:
    n = int(vc.get(cls, 0))
    if not n: continue
    segs.append((cls, n, yv + n * u / 2))
    if yv > TOPF: ax.plot([XS[5] - bw / 2, XS[5] + bw / 2], [yv, yv], color='white', lw=0.7, zorder=6)
    yv += n * u
ty = spread(np.array([s_[2] for s_ in segs]), np.full(len(segs), 2.0), 0.25, TOPF - 1.0, TOPF + 22.0)
for (cls, n, y0), y1 in zip(segs, ty):
    ax.plot([XS[5] + bw / 2 + 0.2, vx - 2.2, vx - 0.5], [y0, y1, y1], color='#5D6470', lw=0.35, zorder=6, gid='leader_v')
    ax.text(vx, y1, f'{n}  {VERD[cls]}', fontsize=FF, ha='left', va='center', color=ACC_D if cls == 'contradicts paper' else INK,
            fontweight='bold' if cls == 'contradicts paper' else 'normal')
ax.text(XS[5] + 8.0, 4.0, f"{val('geo_E_n')} of {val('geo_eval_n')} series", fontsize=FT, fontweight='bold', color=ACC_D, va='center')
ax.text(XS[5] + 8.0, 8.6, f"{100 * e5.share:.1f}%", fontsize=8.0, fontweight='bold', color=ACC_D, va='center')
ax.text(XS[5] + 8.0, 12.6, f"95% CI {100 * e5.lo:.1f}–{100 * e5.hi:.1f}%\nafter the fifth check", fontsize=FF, va='top', linespacing=1.1)
out(fig, 'A2_alluvial')

# ------------------------------------------------------------------ B1  dodged forest with facet header strips (PMC13004675_F6)
fig, W, Hh = panel('f3b')
ax = ax_mm(fig, 9.0, 10.5, W - 10.0, Hh - 23.0)
cats = ['all'] + TYPES; CL = {'all': 'All', **{t: TLAB[t].replace(' ', '\n') for t in TYPES}}
dn = SE[SE.layer == LC[4]].set_index('stratum'); mx = EP[EP.endpoint.str.startswith('undeclared mixed')].set_index('stratum')
sx_ = EP[EP.endpoint.str.startswith('sex conflict')].set_index('stratum')
ax.axhline(100 * e5.share, color=ACC_D, lw=0.5, ls=(0, (2.2, 1.6)), zorder=0)
for i, c in enumerate(cats):
    if i % 2 == 1: ax.axvspan(i - 0.5, i + 0.5, color=GRF, lw=0, zorder=0)
    s = dn.loc[c]; ax.plot([i - 0.17] * 2, [100 * s.lo, 100 * s.hi], color=ACC_D, lw=0.9, solid_capstyle='butt', zorder=2)
    ax.scatter([i - 0.17], [100 * s.share], s=18 if c == 'all' else 12, color=ACC, edgecolor=ACC_D, lw=0.5, zorder=3)
    m = mx.loc[c]; yd, ym = 100 * s.hi + 1.0, 100 * m.hi + 1.0
    if abs(yd - ym) < 2.8: yd, ym = (yd, max(ym, yd + 2.8)) if yd >= ym else (max(yd, ym + 2.8), ym)
    ax.text(i - 0.17, yd, f'{int(s.with_discrepancy)}/{int(s.series)}', fontsize=FF, ha='center', va='bottom', color=ACC_D)
    m = mx.loc[c]; ax.plot([i + 0.17] * 2, [100 * m.lo, 100 * m.hi], color='#5D6470', lw=0.9, solid_capstyle='butt', zorder=2)
    ax.scatter([i + 0.17], [100 * m.p], s=18 if c == 'all' else 12, color='#9EA2AB', edgecolor='#4A4F58', lw=0.5, zorder=3)
    ax.text(i + 0.17, ym, f'{int(m.events)}/{int(m.n)}', fontsize=FF, ha='center', va='bottom', color='#4A4F58')
s = sx_.loc['all']; ax.plot([0.0] * 2, [100 * s.lo, 100 * s.hi], color='#4A4F58', lw=0.6, zorder=2)
ax.scatter([0.0], [100 * s.p], s=14, marker='D', color='white', edgecolor='#4A4F58', lw=0.6, zorder=3)
ax.set_xlim(-0.5, len(cats) - 0.5); ax.set_ylim(0, 53); ax.set_yticks([0, 10, 20, 30, 40, 50]); ax.set_yticklabels(['0', '', '20%', '', '40%', ''])
ax.set_xticks(range(len(cats))); ax.set_xticklabels([CL[c] for c in cats], linespacing=1.0); ax.tick_params(axis='x', length=0, pad=2)
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
ax.set_ylabel('Share of series (95% CI)', labelpad=1)
# facet header strips (the reference's grey boxes)
for (a, b, lab) in [(-0.5, 0.5, 'All types'), (0.5, len(cats) - 0.5, 'By sample type')]:
    x0 = 9.0 + (a + 0.5) / len(cats) * (W - 10.0); x1 = 9.0 + (b + 0.5) / len(cats) * (W - 10.0)
    fig.patches.append(Rectangle((x0 / W, 1 - 10.0 / Hh), (x1 - x0 - 0.4) / W, 3.0 / Hh, transform=fig.transFigure, fc='#DADCE0', ec='#8A8F98', lw=0.3))
    fig.text((x0 + x1) / 2 / W, 1 - 8.5 / Hh, lab, fontsize=FF, ha='center', va='center')
for i_, (lab, fc, ec, mk) in enumerate([('contradicted donor', ACC, ACC_D, 'o'), ('undeclared mixed library', '#9EA2AB', '#4A4F58', 'o'), ('contradicted sex', 'white', '#4A4F58', 'D')]):
    xk, yk = [(9.0, 1.6), (33.0, 1.6), (9.0, 4.2)][i_]
    fig.lines.append(plt.Line2D([(xk + 0.8) / W], [1 - yk / Hh], marker=mk, ms=2.6, mfc=fc, mec=ec, mew=0.5, ls='none', transform=fig.transFigure))
    fig.text((xk + 2.2) / W, 1 - yk / Hh, lab + (' (all types only)' if mk == 'D' else ''), fontsize=FF, va='center')
out(fig, 'B1_dodged')

# ------------------------------------------------------------------ C2  share per year over the stacked series (PMC10752370_F3 C,D)
T = X.geo_testable()
fig, W, Hh = panel('f3c')
YRS = sorted(T.year.unique()); n_ = len(YRS)
LX = 14.0; AW = W - LX - 30.0
top = ax_mm(fig, LX, 2.0, AW, 14.0); bot = ax_mm(fig, LX, 18.5, AW, Hh - 26.5)
g = T.groupby('year').agg(n=('disc', 'size'), k=('disc', 'sum')); lo_, hi_ = proportion_confint(g.k, g.n, method='wilson')
xs = np.arange(n_)
top.axhspan(100 * e5.lo, 100 * e5.hi, color=ACC_L, alpha=0.35, lw=0, zorder=0); top.axhline(100 * e5.share, color=ACC_D, lw=0.5, ls=(0, (2, 1.5)), zorder=1)
top.vlines(xs, 100 * lo_, 100 * hi_, color='#5D6470', lw=0.6, zorder=2)
top.scatter(xs, 100 * g.k / g.n, s=14, color=[ACC if k_ else 'white' for k_ in g.k], edgecolor=ACC_D, lw=0.6, zorder=3, clip_on=False)
top.set_xlim(-0.6, n_ - 0.4); top.set_ylim(0, 45); top.set_yticks([0, 20, 40]); top.set_yticklabels(['0', '20%', '40%']); top.set_xticks([])
for sp in ('top', 'right', 'bottom'): top.spines[sp].set_visible(False)
top.set_ylabel('Share\nper year', labelpad=1, linespacing=1.0)
mxn = int(g.n.max())
for x_, y_ in zip(xs, YRS):
    d = T[T.year == y_].assign(so=lambda d: d.stratum.map({t: i for i, t in enumerate(TYPES)}).fillna(9)).sort_values(['so', 'disc'], ascending=[True, True])
    for k, (gse, r) in enumerate(d.iterrows()):
        bot.add_patch(Rectangle((x_ - 0.31, k + 0.06), 0.62, 0.88, fc=ACC if r.disc else TCOL.get(r.stratum, GRY), ec=ACC_D if r.disc else 'white', lw=0.45 if r.disc else 0.25, zorder=3 if r.disc else 2))
bot.set_xlim(-0.6, n_ - 0.4); bot.set_ylim(0, mxn + 0.5); bot.set_yticks([0, 10, 20]); bot.set_xticks(xs); bot.set_xticklabels([f'{int(y)}\n{int(r.k)}/{int(r.n)}' for y, (_, r) in zip(YRS, g.iterrows())], linespacing=1.15)
bot.tick_params(axis='x', length=0, pad=1.5)
for sp in ('top', 'right'): bot.spines[sp].set_visible(False)
bot.set_ylabel('Series', labelpad=1)
kx = LX + AW + 2.0
for i_, t in enumerate(TYPES + ['contradicted']):
    yk = 21.0 + i_ * 3.4; fc = ACC if t == 'contradicted' else TCOL[t]
    fig.patches.append(Rectangle((kx / W, 1 - (yk + 0.9) / Hh), 1.8 / W, 1.8 / Hh, transform=fig.transFigure, fc=fc, ec='none'))
    nd = int(T.disc.sum()) if t == 'contradicted' else int((T.stratum == t).sum())
    fig.text((kx + 2.6) / W, 1 - yk / Hh, (f'contradicted {nd}' if t == 'contradicted' else f'{TLAB[t]} {nd}'), fontsize=FF, va='center',
             color=ACC_D if t == 'contradicted' else INK, fontweight='bold' if t == 'contradicted' else 'normal')
fig.text(kx / W, 1 - 5.0 / Hh, f"all years {val('geo_E_share')}", fontsize=FF, va='center', color=ACC_D)
fig.text(kx / W, 1 - 9.0 / Hh, f"OR per year {val('geo_year_or')}", fontsize=FF, va='center')
out(fig, 'C2_stackyear')
