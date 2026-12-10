"""Fig. 3 v7 panels (2026-11-17) from the user's picks on the pilot page (a A2 alluvial, b B1 dodged forest, c C2 share per year over
stacked series), redrawn after the user's note "你现在三张图都没有达到参考图的水平，还要好好做优化". What each reference has that the pilots
lacked, and what this script does about it:
a  HLCA Fig. 2b (PMC10287567_F2): wide un-outlined slabs, flows in the colour of their source category, several hue families, gaps
   between categories, labels beside the nodes, the panel filled by the flows. Here the flagged series enter as four sample-type
   slabs (the Fig. 1c type colours, which b and c reuse) and flow through the five checks in their type colour; the series that
   leave at the next check sit at the bottom of each column and drop straight to a grey block hanging under that check; the 13
   still counted after the fifth check (the estimate) pass as one orange band to a column that says what their linked papers say.
b  PMC13004675_F6: one facet per category with a header, dodged points with capped intervals, light gridlines, legend on top.
   Open L-axis kept (house rule: no closed boxes on plots); headers carry the sample-type colours of a and c.
c  PMC10752370_F3 C,D: a summary strip above, stacked composition below on the same columns, columns in groups with a header.
   Every testable series is one tile; contradicted series cap each column, with a strip of their sample-type colour.
Review rounds (blind art editor, figtaste prompts/art_editor.md, 6/10 twice; geometry check; blind re-judge against the references):
leaving flows drop from the bottom of each column (no flow runs under another), the paper column describes the 13 instead of
reading as a sixth check, one grey for every reason a series was set aside, the highlight clipped to the estimate column, the
call-out beside its marker, axis titles say weighted where the estimate is weighted, square-root axis in b, waffle tiles in c with
a gap under the strip and orange whiskers as in b.
Type sizes from the finished figure system (kit6: FA 6, FF 5). Output: figures/v7/panels/f3a-f3c.svg (+ sidecars) and PNGs
figures/v6/pilots/A2b_alluvial.png, B1b_dodged.png, C2b_stackyear.png (with FK_OUT set: $FK_OUT/panels and $FK_OUT/pilots, kit6).
Colour stage 2026-11-17: sample types TCOL (kit6), set-aside g3, contradiction acc / acc_dark / acc_light (estimate band and CI)."""
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle, PathPatch
from matplotlib.path import Path as MPath
from matplotlib.colors import to_rgb
from statsmodels.stats.proportion import proportion_confint
from kit6 import *
import figparts as X
from layout.labels import spread

OUTP = PILOTS
V7P = PAN7


def out(fig, name, slot_name, anchors=None):
    p = V7P / f'{slot_name}.svg'; audit.sidecar(fig, p, anchors); fig.savefig(p, transparent=True, dpi=600)
    fig.savefig(OUTP / f'{name}.png', dpi=600, facecolor='white'); plt.close(fig); print(name, slot_name)


L = pd.read_csv(D / 'd3a_layers.csv').set_index('gse_a'); LC = list(L.columns)
SR = pd.read_csv(D / 'd3_series.csv').set_index('gse'); SE = pd.read_csv(D / 'd3_sensitivity.csv'); EP = pd.read_csv(D / 'd3c_endpoints.csv')
PA = pd.read_csv(D / 'd3d_papers.csv').set_index('gse')
L = L.astype(object).where(L.notna(), False).astype(bool); fl = L[L[LC[0]]].join(SR)
fl['last'] = fl[LC].apply(lambda r: max(k for k, c in enumerate(LC) if r[c]), axis=1)
fl['exit'] = [0 if r['last'] >= 4 else r['last'] + 1 for _, r in fl.iterrows()]      # check at which a series is set aside (0: counted)
if not (len(fl) == int(val('geo_prespec_n')) and int((fl['exit'] == 0).sum()) == int(val('geo_E_n'))): raise SystemExit('a: 29 flagged, 13 at E')
TYPES = ['primary_tissue', 'primary_culture', 'organoid', 'cell_line']
TLAB = {'primary_tissue': 'Primary tissue', 'cell_line': 'Cell line', 'organoid': 'Organoid', 'primary_culture': 'Primary culture'}
# TCOL (sample types, as in Fig. 1c) and tint (opaque mix with white, so crossing flows never blend into muddy patches) come from kit6
GREY = G3                                               # every reason a series was set aside (hues belong to the sample types)
EXIT = {1: ('record review', 'or genotype QC'), 2: ('other', 'assays'), 3: ('did not', 'recur'), 4: ('calls not', 'consistent')}
VERD = [('contradicts paper', 'also contradict\nthe paper', ACC), ('contradicts record', 'paper labels differ', ACC_L),
        ('contradicts record (paper not accessible)', 'paper not accessible', ACC_L),
        ('contradicts record (record internally inconsistent)', 'record self-contradictory', ACC_L),
        ('explained or ambiguous in paper', 'explained or ambiguous\nin the paper', GREY)]
HEAD = ['Flagged', 'Record\nread', 'Expression\nonly', 'Deeper\nreads', 'Calls\nconsistent']
SH = [SE[(SE.layer == lc) & (SE.stratum == 'all')].iloc[0] for lc in LC]
e5 = SH[4]


def ribbon(ax, xa, ya0, ya1, xb, yb0, yb1, col, z=1):
    c = (xa + xb) / 2
    verts = [(xa, ya0), (c, ya0), (c, yb0), (xb, yb0), (xb, yb1), (c, yb1), (c, ya1), (xa, ya1), (xa, ya0)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MPath(verts, codes), fc=col, ec='white', lw=0.25, zorder=z))


# ================================================================== a  alluvial through the five checks (HLCA Fig. 2b)
fig, W, Hh = panel('f3a'); ax = canvas(fig, W, Hh)
XS = [26.0 + c * 12.6 for c in range(5)]; XP = XS[4] + 13.0; NW = 3.6; TOP = 26.5; GT = 0.4; GL = 1.0; GE = 2.2
alive = {c: [g for g in fl.index if fl.loc[g, 'exit'] == 0 or fl.loc[g, 'exit'] > c] for c in range(5)}
u = (Hh - TOP - 6 * GT - GL - GE - 4.6) / 29         # deepest stack: the record exit hanging under check 1
# columns: series that stay (by type) on top, series that leave at the next check (by type) at the bottom
part = {}                                   # (c, t, 'stay'|'leave') -> [y0, y1, out_cursor, in_cursor]
for c in range(5):
    y = TOP
    groups = ['stay', 'leave'] if c < 4 else ['stay']
    for gi, grp in enumerate(groups):
        if gi: y += GL - GT
        for t in TYPES:
            gs = [g for g in alive[c] if fl.loc[g, 'stratum'] == t and ((g in alive[c + 1]) == (grp == 'stay') if c < 4 else True)]
            if not gs: continue
            part[(c, t, grp)] = [y, y + len(gs) * u, y, y, gs]; y += len(gs) * u + GT
        y -= GT
    part[(c, 'bottom')] = y
EX = {}
for ex in range(1, 5):
    n = int((fl['exit'] == ex).sum()); y = part[(ex, 'bottom')] + GE; EX[ex] = [y, y + n * u, y]
b4 = part[(4, 'bottom')]
# no filled band behind the fifth check (no text on filled boxes): the orange frame on its slabs and the orange text mark it
YE_LAB = True   # strip and header only; the frame marks the column
# flows: leaving series drop from the bottom group to the grey block under the next check; staying series go on in type tints
for c in range(4):
    for t in TYPES:
        if (c, t, 'leave') in part:
            s = part[(c, t, 'leave')]; h = s[1] - s[0]; d = EX[c + 1]
            ribbon(ax, XS[c] + NW / 2, s[0], s[1], XS[c + 1] - NW / 2, d[2], d[2] + h, tint(GREY, 0.55), 1); d[2] += h
        if (c, t, 'stay') in part:
            s = part[(c, t, 'stay')]
            for grp in (['stay', 'leave'] if c + 1 < 4 else ['stay']):
                if (c + 1, t, grp) not in part: continue
                d = part[(c + 1, t, grp)]; h = d[1] - d[0]; xe = XS[c + 1] - NW / 2 - (0.55 if c + 1 == 4 else 0)
                ribbon(ax, XS[c] + NW / 2, s[2], s[2] + h, xe, d[3], d[3] + h, tint(TCOL[t], 0.62 if grp == 'leave' else 0.45), 3 if grp == 'leave' else 2); s[2] += h; d[3] += h   # series that leave next: lighter, on top (behind, they show as chips in the gaps)
# the estimate passes as one orange band to the column that says what the linked papers say
pv = {}; y = TOP
for cls, lab, col in VERD:
    n = int(sum(PA.loc[g, 'class'] == cls for g in alive[4] if g in PA.index))
    if n: pv[cls] = (y, y + n * u); y += n * u + 3 * GT / 4          # 4 gaps in the height of the frame's 3
bP = y - 3 * GT / 4
ribbon(ax, XS[4] + NW / 2 + 0.65, TOP, b4, XP - NW / 2, TOP, bP, ACC_L, 2)
for k_, v in part.items():
    if k_[1] == 'bottom': continue
    c, t, grp = k_; ax.add_patch(Rectangle((XS[c] - NW / 2, v[0]), NW, v[1] - v[0], fc=TCOL[t], ec='none', zorder=4))
for c in range(5):
    hot = c == 4
    ax.text(XS[c], TOP - 1.0, f'{len(alive[c])}', fontsize=FT if hot else FF, ha='center', va='baseline', fontweight='bold', color=ACC_D if hot else INK)
    ax.text(XS[c], TOP - 3.6, HEAD[c], fontsize=FF, ha='center', va='bottom', linespacing=1.0, color=ACC_D if hot else INK)
ax.add_patch(Rectangle((XS[4] - NW / 2 - 0.35, TOP - 0.35), NW + 0.7, b4 - TOP + 0.7, fc='none', ec=ACC_D, lw=0.9, zorder=5))
for ex in range(1, 5):
    y0, y1, _ = EX[ex]; a_, b_ = EXIT[ex]; n = int((fl['exit'] == ex).sum())
    ax.add_patch(Rectangle((XS[ex] - NW / 2, y0), NW, y1 - y0, fc=GREY, ec='none', zorder=4))
    ax.text(XS[ex], y1 + 0.5, f'{n} {a_}\n{b_}', fontsize=FF, ha='center', va='top', linespacing=1.0, color='#3A3A3A')
# paper column: a description of the 13, apart from the checks
xr = (XS[4] + NW / 2 + XP - NW / 2) / 2
ax.text(XP, TOP - 3.6, 'What the linked\npaper says', fontsize=FF, ha='center', va='bottom', linespacing=1.0)
ax.text(XP, TOP - 1.0, f'{len(alive[4])}', fontsize=FF, ha='center', va='baseline', fontweight='bold')
for cls, lab, col in VERD:
    if cls in pv: ax.add_patch(Rectangle((XP - NW / 2, pv[cls][0]), NW, pv[cls][1] - pv[cls][0], fc=col, ec='none', zorder=4))
vx = XP + NW / 2 + 2.6; keys = [v for v in VERD if v[0] in pv]
mids = [(pv[c_][0] + pv[c_][1]) / 2 for c_, _, _ in keys]
hs = np.array([4.0 if '\n' in lab else 2.1 for _, lab, _ in keys]); ty = spread(np.array(mids), hs, 0.3, TOP, Hh - 2)
for (cls, lab, col), m, y1 in zip(keys, mids, ty):
    n = round((pv[cls][1] - pv[cls][0]) / u)
    ax.plot([XP + NW / 2 + 0.2, vx - 0.4], [m, y1], color='#5D6470', lw=0.35, zorder=6, gid='leader_v')
    ax.text(vx, y1, f'{n} {lab}', fontsize=FF, ha='left', va='center', linespacing=1.0, color=ACC_D if cls == 'contradicts paper' else INK)
# sample-type key at the left, in the order of the slabs
for i_, t in enumerate(TYPES):
    yk = TOP + 1.2 + i_ * 2.75; n = int((fl.stratum == t).sum())   # v8: beside the first column at slab height, not isolated bottom-left
    ax.add_patch(Rectangle((1.0, yk - 0.9), 1.8, 1.8, fc=TCOL[t], ec='none')); ax.text(3.4, yk, f'{TLAB[t]} {n}', fontsize=FF, va='center')
# weighted share still counted after each check, on the same columns; the estimate labelled at its point with its call-out
SX0 = XS[0] - NW / 2 - 3.0   # v8: the strip's axis 3 mm left of the first column
sx = ax_mm(fig, SX0, 2.6, XS[4] - SX0 + 2.0, 13.6); sx.patch.set_alpha(0)
for c in range(5):
    s = SH[c]; xc = XS[c] - SX0; h_ = c == 4; col = ACC_D if h_ else INK
    sx.plot([xc, xc], [100 * s.lo, 100 * s.hi], color=col, lw=1.0 if h_ else 0.6, solid_capstyle='butt')
    sx.scatter([xc], [100 * s.share], s=22 if h_ else 10, color=ACC if h_ else 'white', edgecolor=col, lw=0.7, zorder=3, clip_on=False)
    if not h_: sx.text(xc + 1.0, 100 * s.share, f'{100 * s.share:.1f}%', fontsize=FF, va='center', ha='left')
for yg in (10, 20): sx.axhline(yg, color='#ECEDF0', lw=0.5, zorder=0)
sx.set_xlim(0, XS[4] - SX0 + 2.0); sx.set_ylim(0, 22); sx.set_yticks([0, 10, 20]); sx.set_yticklabels(['0', '10%', '20%']); sx.set_xticks([])
for sp in ('top', 'right', 'bottom'): sx.spines[sp].set_visible(False)
sx.set_ylabel('Weighted\nshare', fontsize=FA, labelpad=1, linespacing=1.0)
ye = 2.6 + 13.6 * (1 - 100 * e5.share / 22)            # the estimate's height in panel mm
ax.text(XS[4], 2.6 + 13.6 * (1 - 100 * e5.hi / 22) - 0.6, f'{100 * e5.share:.1f}%', fontsize=7.0, fontweight='bold', color=ACC_D, ha='center', va='bottom')   # above its interval, inside the band
ax.text(XS[4] + 11.4, ye - 1.7, f"{val('geo_E_n')} of {val('geo_eval_n')} series", fontsize=FT, fontweight='bold', color=ACC_D, va='center')
ax.text(XS[4] + 11.4, ye + 1.6, f"95% CI {val('geo_E_ci')}", fontsize=FF, va='center', color=ACC_D)
out(fig, 'A2b_alluvial', 'f3a', anchors={'estimate': [(XS[4] - NW / 2, TOP), (XS[4] + NW / 2, b4)]})

# ================================================================== b  dodged forest with facet headers (PMC13004675_F6)
fig, W, Hh = panel('f3b')
cats = ['all'] + TYPES; HL = {'all': 'All\ntypes', 'primary_tissue': 'Primary\ntissue', 'primary_culture': 'Primary\nculture', 'organoid': 'Organoid', 'cell_line': 'Cell\nline'}
HC = {'all': MUT, **TCOL}                               # 'All types': neutral
dn = SE[SE.layer == LC[4]].set_index('stratum'); mx = EP[EP.endpoint.str.startswith('undeclared mixed')].set_index('stratum')
sxe = EP[EP.endpoint.str.startswith('sex conflict')].set_index('stratum')
AX0, AY = 9.0, 12.6; AW = W - AX0 - 7.0; AH = Hh - AY - 8.6
ax = ax_mm(fig, AX0, AY, AW, AH)
ax.set_yscale('function', functions=(lambda v: np.sqrt(np.clip(v, 0, None)), lambda v: v ** 2))
FW, GAP = 1.0, 0.08; XT = len(cats) * (FW + GAP) - GAP
for yg in (5, 10, 20, 30, 40, 50): ax.axhline(yg, color='#E6E7EA', lw=0.5, zorder=0)
ax.axhspan(100 * e5.lo, 100 * e5.hi, color=ACC_L, alpha=0.25, lw=0, zorder=0)
ax.axhline(100 * e5.share, color=ACC_D, lw=0.5, ls=(0, (2.2, 1.6)), zorder=1, clip_on=False)
ax.text(XT + 0.08, 100 * e5.share, f'{100 * e5.share:.1f}%', fontsize=FF, ha='left', va='center', color=ACC_D)
mm_x = lambda x: AX0 + (x + 0.04) / (XT + 0.08) * AW
for i, c in enumerate(cats):
    x0 = i * (FW + GAP)
    if i: ax.axvline(x0 - GAP / 2, color='#D3D5DB', lw=0.4, zorder=0)
    pts = [('donor', dn.loc[c].share, dn.loc[c].lo, dn.loc[c].hi, int(dn.loc[c].with_discrepancy), int(dn.loc[c].series), ACC, ACC_D, 'o'),
           ('mixed', mx.loc[c].p, mx.loc[c].lo, mx.loc[c].hi, int(mx.loc[c].events), int(mx.loc[c].n), INK, INK, 's')]
    if c == 'all': pts.append(('sex', sxe.loc[c].p, sxe.loc[c].lo, sxe.loc[c].hi, int(sxe.loc[c].events), int(sxe.loc[c].n), 'white', INK, 'D'))
    for j, (lab, p, lo, hi, k, n, fc, ec, mk) in enumerate(pts):
        x = x0 + (j + 1) * FW / (len(pts) + 1)
        eb = ax.errorbar([x], [100 * p], yerr=[[100 * (p - lo)], [100 * (hi - p)]], fmt='none', ecolor=ec, elinewidth=0.8, capsize=1.6, capthick=0.6, zorder=2)
        for cap_ in eb[1]: cap_.set_markerfacecolor(ec)            # caps in their own colour (no matplotlib default fill in the SVG)
        ax.scatter([x], [100 * p], s=14 if mk == 's' else 16, marker=mk, color=fc, edgecolor=ec, lw=0.6, zorder=3)
        fig.text(mm_x(x0 + FW / 2) / W, 1 - (AY + AH + 1.6 + 2.0 * j) / Hh, f'{k}/{n}', fontsize=FF, ha='center', va='center', color=ACC_D if lab == 'donor' else INK)
    fx0, fx1 = mm_x(x0) + 0.3, mm_x(x0 + FW) - 0.3
    if c == 'all': fig.patches.append(Rectangle((fx0 / W, 1 - (AY - 0.4) / Hh), (fx1 - fx0) / W, 1.2 / Hh, transform=fig.transFigure, fc=HC['all'], ec='none'))   # solid like the type bars
    else: fig.lines.append(plt.Line2D([fx0 / W, fx1 / W], [1 - (AY - 1.0) / Hh] * 2, color=HC[c], lw=2.4, solid_capstyle='butt', transform=fig.transFigure))
    fig.text((fx0 + fx1) / 2 / W, 1 - (AY - 3.6) / Hh, HL[c], fontsize=FF, ha='center', va='center', linespacing=1.0)
ax.set_xlim(-0.04, XT + 0.04); ax.set_ylim(0, 52); ax.set_xticks([])
ax.set_yticks([0, 5, 10, 20, 30, 40, 50]); ax.set_yticklabels(['0', '5', '10', '20', '30', '40', '50%'])
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
ax.set_ylabel('Weighted share of series (√ scale)', labelpad=1)
for j, (fc, ec, mk) in enumerate([(ACC, ACC_D, 'o'), (INK, INK, 's'), ('white', INK, 'D')]):
    fig.lines.append(plt.Line2D([5.6 / W], [1 - (AY + AH + 1.6 + 2.0 * j) / Hh], marker=mk, ms=2.4, mfc=fc, mec=ec, mew=0.5, ls='none', transform=fig.transFigure))
for lab, fc, ec, mk, xk in [('contradicted donor', ACC, ACC_D, 'o', 9.0), ('mixed library', INK, INK, 's', 29.4), ('sex, all types', 'white', INK, 'D', 45.2)]:
    fig.lines.append(plt.Line2D([(xk + 0.8) / W], [1 - 1.8 / Hh], marker=mk, ms=2.6, mfc=fc, mec=ec, mew=0.5, ls='none', transform=fig.transFigure))
    fig.text((xk + 2.0) / W, 1 - 1.8 / Hh, lab, fontsize=FF, va='center')
out(fig, 'B1b_dodged', 'f3b')

# ================================================================== c  every testable series at its public date (v8b, user 2026-11-17)
# User: "fig3c得好好优化一下，不必强行占满，你信息量不大占少一些空间反而会有纵深感，而且全是格子的形式也不好看".
# The tile grid is gone. One date axis: the 13 contradicted series as orange dots above, the share per year with its 95% CI against
# the overall weighted band in the middle, the 176 that agree with their records as small dots in their sample-type colours below.
T = X.geo_testable()
T = T.join(X.F.q("select gse, pdat from audit_geo_frame").set_index('gse'))
T['d'] = pd.to_datetime(T.pdat, format='%Y/%m/%d'); assert T.d.notna().all() and (T.d.dt.year == T.year).all()
fig, W, Hh = panel('f3c'); ax = canvas(fig, W, Hh)
YRS = sorted(T.year.unique()); D0, D1 = pd.Timestamp(f'{YRS[0]}-01-01'), pd.Timestamp(f'{YRS[-1] + 1}-01-01')
LX, RX = XS[0] - NW / 2 - 3.0, 129.0          # y axis under a's strip axis; the date axis ends under b's y axis (art editor, v8b)
xd = lambda d: LX + (pd.to_datetime(d) - D0) / (D1 - D0) * (RX - LX)
SY0, SH_, BY, AXY, PIT = 2.2, 14.0, 22.4, 27.6, 0.95      # rate strip top/height, dot lane centre, date axis, dot pitch
# rate strip: share contradicting per year (k/n, 95% Wilson CI) at mid-year against the overall weighted estimate; no joining line
g = T.groupby('year').agg(n=('disc', 'size'), k=('disc', 'sum')); lo_, hi_ = proportion_confint(g.k, g.n, method='wilson')
sa = ax_mm(fig, LX, SY0, RX - LX, SH_); sa.patch.set_alpha(0)
xm = np.array([xd(pd.Timestamp(f'{y_}-07-01')) for y_ in YRS]) - LX
sa.axhspan(100 * e5.lo, 100 * e5.hi, color=ACC_L, alpha=0.30, lw=0, zorder=0); sa.axhline(100 * e5.share, color=ACC_D, lw=0.5, ls=(0, (2, 1.5)), zorder=1)
for yg in (20, 40): sa.axhline(yg, color='#ECEDF0', lw=0.5, zorder=0)
sa.vlines(xm, 100 * lo_, 100 * hi_, color=ACC_D, lw=0.7, zorder=2)
sa.scatter(xm, 100 * g.k / g.n, s=13, color=[ACC if k_ else 'white' for k_ in g.k], edgecolor=ACC_D, lw=0.6, zorder=3, clip_on=False)
sa.set_xlim(0, RX - LX); sa.set_ylim(0, 45); sa.set_yticks([0, 20, 40]); sa.set_yticklabels(['0', '20', '40']); sa.set_xticks([])
for sp in ('top', 'right', 'bottom'): sa.spines[sp].set_visible(False)
sa.set_ylabel('Contradicting\n(%)', labelpad=1, linespacing=1.0)
ax.text(RX + 1.6, SY0 + 2.4, f"OR per year, screen\n{val('geo_year_or')} ({val('geo_year_ci')})\ncounted series\n{val('geo_E_year_or')} ({val('geo_E_year_ci')})", fontsize=FF, ha='left', va='center', linespacing=1.1)
ax.text(RX + 1.6, SY0 + 8.0, 'each year: k/n, 95% CI', fontsize=FF, ha='left', va='center', color=MUT, linespacing=1.1)
ax.text(RX + 1.6, SY0 + SH_ * (1 - 100 * e5.share / 45), f"all years {val('geo_E_share')}\n(weighted)", fontsize=FF, ha='left', va='center', color=ACC_D, linespacing=1.1)
# one dot lane: every series in its month of release, stacked symmetrically; contradicted series larger, orange, in the middle
T['m'] = T.d.dt.to_period('M'); TO = {t: i for i, t in enumerate(TYPES)}
for mth, d in T.groupby('m'):
    d = d.assign(o=[(0 if r.disc else 1, TO.get(r.stratum, 9)) for r in d.itertuples()]).sort_values('o')
    n = len(d); ctr = (pd.Timestamp(mth.start_time) + pd.Timedelta(days=15))
    slots = sorted(range(n), key=lambda k: abs(k - (n - 1) / 2))            # centre slots first
    for (gse, r), k in zip(d.iterrows(), slots):
        yy = BY + (k - (n - 1) / 2) * PIT
        if r.disc: ax.scatter([xd(ctr)], [yy], s=10.0, color=ACC, edgecolor='white', lw=0.35, zorder=5)
        else: ax.scatter([xd(ctr)], [yy], s=4.6, color=TCOL[r.stratum], edgecolor='white', lw=0.2, zorder=3)
ax.text(LX - 2.0, BY, f'{len(T)} series,\nby month', fontsize=FF, ha='right', va='center', linespacing=1.0)
ax.text(RX + 1.6, BY, f'large dots: contradict\ntheir records ({int(T.disc.sum())});\nothers by sample\ntype, as in a', fontsize=FF, ha='left', va='center', linespacing=1.05, color=MUT)
# date axis: year ticks at the boundaries, year and k/n under each year
ax.plot([LX, RX], [AXY, AXY], color='#3A3A3A', lw=0.45)
for y_ in YRS + [YRS[-1] + 1]:
    xx = xd(pd.Timestamp(f'{y_}-01-01')); ax.plot([xx, xx], [AXY, AXY + 0.9], color='#3A3A3A', lw=0.45)
for y_, (_, r) in zip(YRS, g.iterrows()):
    xx = xd(pd.Timestamp(f'{y_}-07-01'))
    ax.text(xx, AXY + 1.9, str(int(y_)), fontsize=FF, ha='center', va='center')
    ax.text(xx, AXY + 3.9, f'{int(r.k)}/{int(r.n)}', fontsize=FF, ha='center', va='center', color=ACC_D if r.k else MUT)
ax.text(LX - 2.0, AXY + 3.9, 'k/n', fontsize=FF, ha='right', va='center', color=MUT)
out(fig, 'C3_dates', 'f3c')
