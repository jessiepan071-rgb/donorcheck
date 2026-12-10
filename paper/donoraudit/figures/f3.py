"""Figure 3, v6 (2026-11-16): the estimate, in the paper palette (kit6). v5's Fig. 3 was a text-heavy flowchart (taste model 0th
percentile); v6 draws the derivation as its units. Round 2 after a blind review (figures/v6/reviews/fig3_round1.md).
a  the derivation series by series (pick 3a, flowchart, drawn as an UpSet-like grid of the 29 flagged series x six checks): a thin
   orange track while a series is still counted, a grey stop where it is set aside with the reason; for the 13 that remain, what
   their linked paper says (pick 3d). Above the grid, the weighted share at each check; the estimate (fifth check) highlighted
   through strip and grid.
b  three endpoints by sample type, weighted share and 95% CI (pick 3c, TCR benchmark Fig. 6b).
c  every testable series as a square by sample type and public year (pick 3b, COPD Fig. 7d dot matrix), with the share per year
   on the same year columns below."""
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle
from statsmodels.stats.proportion import proportion_confint
from kit6 import *
import figparts as X

L = pd.read_csv(D / 'd3a_layers.csv').set_index('gse_a'); LC = list(L.columns)
SR = pd.read_csv(D / 'd3_series.csv').set_index('gse'); SE = pd.read_csv(D / 'd3_sensitivity.csv'); EP = pd.read_csv(D / 'd3c_endpoints.csv')
PA = pd.read_csv(D / 'd3d_papers.csv').set_index('gse')
L = L.astype(object).where(L.notna(), False).astype(bool); fl = L[L[LC[0]]].join(SR)
fl['last'] = fl[LC].apply(lambda r: max(k for k, c in enumerate(LC) if r[c]), axis=1)
if not (len(fl) == int(val('geo_prespec_n')) and int((fl['last'] >= 4).sum()) == int(val('geo_E_n'))): raise SystemExit('a: 29 flagged, 13 at E')
REASON = {'GSE197036': 'donors of both sexes share one genotype', 'GSE151878': 'co-culture stated in the record', 'GSE220468': 'cells from matching cords',
          'GSE121477': 'fibroblasts sorted from a co-culture', 'GSE135202': 'two separate collections', 'GSE173252': 'record ambiguous',
          'GSE214607': 'fetal villi beside maternal decidua', 'GSE237070': 'spatial library', 'GSE338025': 'DNA methylation libraries',
          'GSE242790': 'T-cell receptor libraries', 'GSE163018': 'chromatin accessibility', 'GSE107073': 'chromatin accessibility',
          'GSE146981': 'call did not recur', 'GSE269521': 'call did not recur', 'GSE118127': 'intransitive calls at depth',
          'GSE267108': 'partner holds few human reads', 'GSE191041': 'paper: duplicate libraries of two passages'}
VERD = {'contradicts paper': ('paper says otherwise too', True), 'contradicts record': ('paper silent', False),
        'contradicts record (paper not accessible)': ('paper not accessible', False),
        'contradicts record (record internally inconsistent)': ('record inconsistent in itself', False)}
TYPES = ['primary_tissue', 'primary_culture', 'organoid', 'cell_line']
TLAB = {'primary_tissue': 'Primary tissue', 'cell_line': 'Cell line', 'organoid': 'Organoid', 'primary_culture': 'Primary culture'}
HEAD6 = ['Flagged', 'Record\nread', 'Expression\nonly', 'Deeper\nreads', 'Calls\nconsistent', 'Paper\nread']
e5 = SE[(SE.layer == LC[4]) & (SE.stratum == 'all')].iloc[0]

# ------------------------------------------------------------------ a  29 flagged series through six checks
fig, W, Hh = panel('f3a'); ax = canvas(fig, W, Hh)
GX, CW, GY = 26.0, 8.0, 29.0
rows = fl.assign(so=fl.stratum.map({t: i for i, t in enumerate(TYPES)}).fillna(9)).sort_values(['last', 'so'], ascending=[False, True])
nk = int((rows['last'] >= 4).sum()); GAPK = 3.2; rp = (Hh - GY - 0.6 - GAPK) / len(rows)
RX = GX + 6 * CW + 2.0
ax.add_patch(Rectangle((GX + 4 * CW, 1.0), CW, Hh - 1.4, fc=ACC_L, alpha=0.28, ec='none', zorder=0))
sx = ax_mm(fig, GX, 2.0, 6 * CW, 17.0)
for c, lc in enumerate(LC):
    s = SE[(SE.layer == lc) & (SE.stratum == 'all')].iloc[0]; hot = c == 4
    col = ACC_D if hot else INK
    sx.plot([c + 0.5, c + 0.5], [100 * s.lo, 100 * s.hi], color=col, lw=1.0 if hot else 0.6, solid_capstyle='butt')
    sx.scatter([c + 0.5], [100 * s.share], s=24 if hot else 11, color=ACC if hot else 'white', edgecolor=col, lw=0.7, zorder=3)
    if not hot: sx.text(c + 0.62, 100 * s.share, f'{100 * s.share:.1f}', fontsize=5.0, va='center', ha='left', color=INK)
sx.patch.set_alpha(0); sx.set_xlim(0, 6); sx.set_ylim(0, 22); sx.set_yticks([0, 10, 20]); sx.set_yticklabels(['0', '10%', '20%']); sx.set_xticks([])
for sp in ('top', 'right', 'bottom'): sx.spines[sp].set_visible(False)
sx.set_ylabel('Share of testable\nseries (weighted)', fontsize=5.2, labelpad=1, linespacing=1.0)
ax.text(RX, 6.0, f"{val('geo_E_n')} of {val('geo_eval_n')} series", fontsize=6.0, fontweight='bold', color=ACC_D, va='center')
ax.text(RX, 9.6, f"{100 * e5.share:.1f}% ({100 * e5.lo:.1f}–{100 * e5.hi:.1f}%)", fontsize=8.0, fontweight='bold', color=ACC_D, va='center')
ax.text(RX, 13.4, 'the estimate: still counted after\nthe fifth check (95% CI)', fontsize=5.0, color=INK, va='top', linespacing=1.1)
for c, h in enumerate(HEAD6):
    ax.text(GX + (c + 0.5) * CW, GY - 1.0, h, fontsize=5.0, ha='center', va='bottom', color=INK, linespacing=1.0)
ax.text(0.6, GY - 1.0, 'flagged series', fontsize=5.0, ha='left', va='bottom', color=MUT)
ax.text(RX, GY - 1.0, 'what the linked paper says', fontsize=5.0, ha='left', va='bottom', color=MUT)
ax.text(RX, GY + nk * rp + GAPK - 0.6, 'reason set aside', fontsize=5.0, ha='left', va='bottom', color=MUT)
for r, (g, row) in enumerate(rows.iterrows()):
    y = GY + r * rp + (GAPK if r >= nk else 0); last = int(row['last']); kept = last >= 4; yc = y + rp / 2
    if r % 2 == 0: ax.add_patch(Rectangle((0.2, y), W - 0.4, rp, fc=GRF, ec='none', zorder=0))
    ax.text(0.6, yc, g, fontsize=5.0, va='center', color=INK, fontweight='bold' if kept else 'normal')
    ax.text(GX - 1.0, yc, TLAB.get(row.stratum, ''), fontsize=5.0, va='center', ha='right', color=MUT)
    paper_ok = bool(PA.loc[g, 'counted_F']) if g in PA.index else False
    end = last if not (kept and not paper_ok) else 4
    th = rp * 0.42
    ax.add_patch(Rectangle((GX + 0.6, yc - th / 2), (end + 1) * CW - 1.2, th, fc=ACC if kept else ACC_L, ec='none', zorder=2))
    if not kept:
        ax.plot([GX + (last + 1) * CW + 1.2, GX + (last + 2) * CW - 1.2], [yc, yc], color=FRM, lw=0.8, zorder=2)
        ax.text(RX, yc, REASON.get(g, ''), fontsize=5.0, va='center', color=MUT)
    elif not paper_ok:
        ax.add_patch(Rectangle((GX + 5 * CW + 0.6, yc - th / 2), CW - 1.2, th, fc='white', ec=ACC_D, lw=0.5, zorder=2))
        ax.add_patch(Rectangle((RX, yc - 0.7), 1.4, 1.4, fc=GRY, ec='none'))
        ax.text(RX + 2.2, yc, REASON[g], fontsize=5.0, va='center', color=INK)
    else:
        lab, both = VERD[PA.loc[g, 'class']]
        ax.add_patch(Rectangle((RX, yc - 0.7), 1.4, 1.4, fc=ACC if both else 'white', ec=ACC_D, lw=0.5))
        ax.text(RX + 2.2, yc, lab, fontsize=5.0, va='center', color=INK)
save(fig, 'f3a')

# ------------------------------------------------------------------ b  three endpoints by sample type
fig, W, Hh = panel('f3b')
EN = []
e = SE[SE.layer == LC[4]]
EN.append(('Contradicted donor', True, [('all', e[e.stratum == 'all'].iloc[0])] + [(t, e[e.stratum == t].iloc[0]) for t in TYPES]))
m = EP[EP.endpoint.str.startswith('undeclared mixed')]
EN.append(('Undeclared mixed library', False, [('all', m[m.stratum == 'all'].iloc[0])] + [(t, m[m.stratum == t].iloc[0]) for t in TYPES]))
sx_ = EP[EP.endpoint.str.startswith('sex conflict')]
EN.append(('Contradicted sex, all types', False, [('all', sx_[sx_.stratum == 'all'].iloc[0])]))
AXW = W - 21.0 - 17.0
ax = ax_mm(fig, 21.0, 3.0, AXW, Hh - 10.0)
y = 0; yt, yl = [], []
for gname, hot_e, items in EN:
    ax.text(-0.42, y, gname, transform=ax.get_yaxis_transform(), fontsize=5.6, ha='left', va='center', color=INK, fontweight='bold')
    y += 1
    for st, s in items:
        p_ = s['share'] if 'share' in s else s['p']; allr = st == 'all'
        col = ACC_D if hot_e else INK
        ax.plot([100 * s.lo, 100 * s.hi], [y, y], color=col, lw=0.9 if allr else 0.6, solid_capstyle='butt')
        ax.scatter([100 * p_], [y], s=22 if allr else 9, marker='D' if allr else 'o', color=(ACC if hot_e else '#6B707B') if allr else 'white', edgecolor=col, lw=0.6, zorder=3)
        n = int(s['series'] if 'series' in s else s['n']); k = int(s['with_discrepancy'] if 'with_discrepancy' in s else s['events'])
        ax.text(1.03, y, f'{100 * p_:.0f}%', transform=ax.get_yaxis_transform(), fontsize=5.2, va='center', ha='left', color=col, fontweight='bold' if allr else 'normal')
        ax.text(1.03 + 7.5 / AXW, y, f'{k}/{n}', transform=ax.get_yaxis_transform(), fontsize=5.0, va='center', ha='left', color=MUT)
        yt.append(y); yl.append('All' if allr else TLAB[st]); y += 1
    y += 0.5
ax.set_yticks(yt); ax.set_yticklabels(yl); ax.set_ylim(y - 0.7, -0.8); ax.tick_params(axis='y', length=0)
for t, lab in zip(ax.get_yticklabels(), yl): t.set_fontweight('bold' if lab == 'All' else 'normal')
ax.set_xlim(0, 50); ax.set_xticks([0, 10, 20, 30, 40, 50]); ax.set_xticklabels(['0', '', '20%', '', '40%', ''])
ax.set_xlabel('Weighted share (95% CI)', labelpad=1.5)
for sp in ('top', 'right', 'left'): ax.spines[sp].set_visible(False)
for xg in (10, 20, 30, 40): ax.axvline(xg, color=GRF, lw=0.6, zorder=0)
save(fig, 'f3b')

# ------------------------------------------------------------------ c  every testable series by type and year, share per year below
T = X.geo_testable()
fig, W, Hh = panel('f3c'); ax = canvas(fig, W, Hh)
YRS = sorted(T.year.unique()); LX = 21.0; RXc = W - 14.0; CWc = (RXc - LX) / len(YRS)
per = 6; sq = (CWc - 2.4) / per; TOP = 4.0
mx = {t: max(int(np.ceil(((T.stratum == t) & (T.year == y_)).sum() / per)) for y_ in YRS) for t in TYPES}
gap = 1.2; y = TOP
for c, y_ in enumerate(YRS):
    ax.text(LX + (c + 0.5) * CWc, 1.6, str(int(y_)), fontsize=5.4, ha='center', va='center')
    if c % 2 == 0: ax.add_patch(Rectangle((LX + c * CWc, TOP - 0.8), CWc, Hh - TOP + 0.4, fc=GRF, ec='none', zorder=0))
for t in TYPES:
    hb = mx[t] * sq
    ax.text(0.6, y + hb / 2, TLAB[t], fontsize=5.4, va='center', color=INK)
    for c, y_ in enumerate(YRS):
        d = T[(T.stratum == t) & (T.year == y_)].sort_values('disc', ascending=False)
        for k, (g, r) in enumerate(d.iterrows()):
            xx = LX + c * CWc + 1.2 + (k % per) * sq; yy = y + (k // per) * sq
            ax.add_patch(Rectangle((xx, yy), sq - 0.4, sq - 0.4, fc=ACC if r.disc else RDS['light'], ec='none', zorder=2))
    nd = int(T[T.stratum == t].disc.sum()); nt = int((T.stratum == t).sum())
    ax.text(W - 0.6, y + hb / 2, f'{nd} of {nt}', fontsize=5.2, ha='right', va='center', color=ACC_D if nd else MUT, fontweight='bold')
    y += hb + gap
SY = y + 2.0; SH = Hh - SY - 5.6
sa = ax_mm(fig, LX, SY, RXc - LX, SH)
g = T.groupby('year').agg(n=('disc', 'size'), k=('disc', 'sum'))
lo_, hi_ = proportion_confint(g.k, g.n, method='wilson')
xs = np.arange(len(YRS)) + 0.5
sa.axhspan(100 * e5.lo, 100 * e5.hi, color=ACC_L, alpha=0.35, lw=0, zorder=0); sa.axhline(100 * e5.share, color=ACC_D, lw=0.5, ls=(0, (2, 1.5)), zorder=1)
sa.vlines(xs, 100 * lo_, 100 * hi_, color='#8A8F98', lw=0.6, zorder=2)
sa.scatter(xs, 100 * g.k / g.n, s=12, color=ACC, edgecolor=ACC_D, lw=0.5, zorder=3, clip_on=False)
sa.set_xlim(0, len(YRS)); sa.set_ylim(-1.5, 45); sa.set_yticks([0, 20, 40]); sa.set_yticklabels(['0', '20%', '40%']); sa.set_xticks([])
sa.patch.set_alpha(0)
for sp in ('top', 'right', 'bottom'): sa.spines[sp].set_visible(False)
for x_, (y_, r) in zip(xs, g.iterrows()):
    sa.text(x_, -3.5, f'{int(r.k)}/{int(r.n)}', fontsize=5.0, ha='center', va='top', color=ACC_D if r.k else MUT)
ax.text(0.6, SY + SH / 2, 'share per\nyear (95% CI)', fontsize=5.0, ha='left', va='center', color=MUT, linespacing=1.05)
ax.text(RXc + 0.8, SY + SH * (1 - (100 * e5.share + 1.5) / 46.5), f"all years\n{val('geo_E_share')}", fontsize=5.0, ha='left', va='center', color=ACC_D, linespacing=1.0)
ax.text(RXc + 0.8, SY + SH * 0.12, f"OR per year\n{val('geo_year_or')}", fontsize=5.0, ha='left', va='center', color=INK, linespacing=1.0)
save(fig, 'f3c')
