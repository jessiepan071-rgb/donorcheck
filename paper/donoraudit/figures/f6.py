"""Figure 6b and 6c, v6 (2026-11-16): the paper palette (kit6): the deposited labels mauve, the reads lavender, error in a neutral ramp.
v5 notes follow.
b: joint layout, reference PMC11090817 Fig. 2a (marydmit/eco_evolutionary_factors_and_hgt: hand-built 2 x 2 gridspec, width ratios 5:1
   and height ratios 1:5, top-right off; centre sns.heatmap of log2(with/without) on a binned grid, BrBG symmetric, empty bins grey
   #bfbfbf, full frame; marginals overlaid histplots with kde, alpha 0.5, tan #d8b365 and teal #5ab4ac): the estimates of all five
   methods against the truth, binned; centre colour = log2(points scored against the reads / against the deposited labels) per bin,
   so teal marks where the read-based truth puts the estimates and brown where the labels do; marginals = the error under each truth.
c: tile grid of small maps, reference PMC10507381 Fig. 3D (KatherLab HistoBistro plot_scores: one square cell per tile, nearest
   interpolation, values clipped to the 5-95% quantiles then scaled 0-1, viridis, axes off, small multiples with titles): the absolute
   error of every estimate (library x line) for each method (columns) under each scoring (rows)."""
import numpy as np, pandas as pd
import seaborn as sns
from kit6 import *
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
LR = LinearSegmentedColormap.from_list('lr', [REC['deep'], REC['mid'], '#F7F2F4', '#F4F5FA', RDS['mid'], RDS['ink']])
ERR = LinearSegmentedColormap.from_list('er', ['#F6F6F8', '#D9DBE1', '#AEB2BC', '#7D828E', '#4D525E'])

E = pd.read_csv(D / 'd6bd_estimates.csv'); SC = pd.read_csv(D / 'd6_scores.csv')
SHORT = {'Constrained least squares': 'Constrained LS', 'nu-SVR (CIBERSORT)': 'ν-SVR (CIBERSORT)'}
TAN, TEAL = REC['mid'], RDS['mid']

# ------------------------------------------------------------------ b  (round 2 after review: step marginals, labelled scales, percent axes)
LCOL = {'MCF7': '#5E9F9A', 'Hs 343.T': '#D8B66A', 'hTERT-HME1': '#7484BC', 'Namalwa': '#A08C7A'}
fig, W, Hh = panel('f6b')
cx, cy, cw, ch = 11.0, 13.0, W - 11.0 - 24.0, Hh - 32.0
ax = ax_mm(fig, cx, cy, cw, ch); mt = ax_mm(fig, cx, 2.0, cw, cy - 2.8); mr = ax_mm(fig, cx + cw + 1.0, cy, W - cx - cw - 7.0, ch)
bins = np.linspace(0, 1, 13)
Hd, _, _ = np.histogram2d(E[E.scoring == 'deposited'].fraction, E[E.scoring == 'deposited'].estimate, bins=[bins, bins])
Hr, _, _ = np.histogram2d(E[E.scoring == 'reads'].fraction, E[E.scoring == 'reads'].estimate, bins=[bins, bins])
R = np.where((Hd + Hr) > 0, np.log2((Hr + 0.5) / (Hd + 0.5)), np.nan)
ax.add_patch(Rectangle((0, 0), 1, 1, fc='#DCDDE2', ec='none', zorder=0))
ax.pcolormesh(bins, bins, R.T, cmap=LR, vmin=-6.3, vmax=6.3, rasterized=True, edgecolors='white', linewidth=0.2, zorder=1)
ax.plot([0, 1], [0, 1], color='#333333', lw=0.4, ls=(0, (2, 1.5)), zorder=2)
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
ax.set_xticklabels(['0', '50%', '100%']); ax.set_yticklabels(['0', '50%', '100%'])
for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(0.5)
ax.set_xlabel('Truth: share of RNA from a line', labelpad=1.5); ax.set_ylabel('Estimate, five methods', labelpad=1)
eb = np.linspace(-1, 1, 41)
for sc, col in (('deposited', REC['deep']), ('reads', RDS['ink'])):
    d = E[E.scoring == sc]; err = d.estimate - d.fraction
    h1, _ = np.histogram(d.fraction, bins=bins); mt.step(bins[:-1], h1, where='post', color=col, lw=0.8)
    h2, _ = np.histogram(err, bins=eb); mr.step(h2, eb[:-1], where='post', color=col, lw=0.8)
mt.set_xlim(0, 1); mt.set_ylim(0, None); mt.set_xticks([]); mt.tick_params(labelsize=5.0, length=1, pad=0.5)
for sp in ('top', 'right', 'bottom'): mt.spines[sp].set_visible(False)
mt.set_ylabel('n', fontsize=5.0, labelpad=0.5)
mr.set_ylim(-1, 1); mr.axhline(0, color=GRY, lw=0.4); mr.set_yticks([-0.5, 0, 0.5]); mr.yaxis.tick_right(); mr.set_yticklabels(['−50', '0', '+50'])
mr.set_xticks([]); mr.tick_params(labelsize=5.0, length=1, pad=0.5)
for sp in ('top', 'left', 'bottom'): mr.spines[sp].set_visible(False)
fig.text((cx + cw + 1.0 + (W - cx - cw - 7.0) / 2) / W, 1 - (cy + ch + 2.2) / Hh, 'estimate −\ntruth (pp)', fontsize=5.0, ha='center', va='top', linespacing=1.0)
cbw = cw * 0.55
cb = ax_mm(fig, cx, Hh - 9.4, cbw, 1.4); cb.imshow(np.linspace(-6.3, 6.3, 60)[None], aspect='auto', cmap=LR, extent=[-6.3, 6.3, 0, 1]); cb.set_yticks([])
cb.set_xticks([-6, -3, 0, 3, 6]); cb.set_xticklabels(['−6', '−3', '0', '+3', '+6']); cb.tick_params(length=1, pad=0.5, labelsize=5.0)
for sp in cb.spines.values(): sp.set_linewidth(0.3)
fig.text(cx / W, 1 - (Hh - 10.2) / Hh, 'log$_2$ estimates per cell: more when scored against the labels ← → against the reads; grey: none', fontsize=5.0, va='bottom')
for k, (sc, col, lab) in enumerate((('deposited', REC['deep'], 'against the deposited labels'), ('reads', RDS['ink'], 'against the reads'))):
    r = SC[SC.scoring == sc].rmse
    fig.text((cx + cbw + 3.0) / W, 1 - (Hh - 7.4 + k * 3.0) / Hh, f'RMSE {r.min():.1f}–{r.max():.1f} pp {lab}', fontsize=5.0, color=col, va='center')
save(fig, 'f6b')

# ------------------------------------------------------------------ c  (round 2: framed maps, cell-line strip, row colours)
fig, W, Hh = panel('f6c')
M5 = SC[SC.scoring == 'reads'].sort_values('rmse').method.tolist()
SCO = [('deposited', 'against the\ndeposited labels', REC['deep']), ('reads_titles', 'reads, with the\ndeposited labels', INK), ('reads', 'against the\nreads', RDS['ink'])]
E['err'] = (E.estimate - E.fraction).abs()
lo, hi = np.percentile(E.err, [5, 95])
x0, y0 = 22.0, 6.0; mw, mh = (W - x0 - 0.6) / 5, (Hh - y0 - 7.0) / 3
lines = sorted(E.line.unique())
ERR2 = LinearSegmentedColormap.from_list('er2', ['#ECEDF0', '#C9CCD3', '#9DA1AB', '#6C717C', '#3E434D'])
for r, (sc, lab, col) in enumerate(SCO):
    fig.text((x0 - 3.2) / W, 1 - (y0 + r * mh + (mh - 3.4) / 2 + 0.6) / Hh, lab, fontsize=5.0, va='center', ha='right', linespacing=1.0, color=col)
    for c, m in enumerate(M5):
        d = E[(E.scoring == sc) & (E.method == m)].pivot(index='line', columns='lib', values='err').reindex(index=lines).dropna(axis=1, how='all')
        ax = ax_mm(fig, x0 + c * mw + 0.4, y0 + r * mh + 0.6, mw - 0.8, mh - 3.4)
        ax.imshow(np.clip((d.values - lo) / (hi - lo), 0, 1), aspect='auto', cmap=ERR2, interpolation='nearest', vmin=0, vmax=1)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(0.4); sp.set_color('#9A9EA8')
        rm = SC[(SC.scoring == sc) & (SC.method == m)].rmse.iloc[0]
        ax.text(1.0, -0.03, f'RMSE {rm:.1f}', transform=ax.transAxes, fontsize=5.0, ha='right', va='top', color=col, fontweight='bold' if sc == 'reads' else 'normal')
        if r == 0: ax.set_title(SHORT.get(m, m), fontsize=5.4, pad=3.0)
        if c == 0:
            hh_ = (mh - 3.4) / len(lines)
            for k_, ln in enumerate(lines):
                fig.patches.append(Rectangle(((x0 - 1.6) / W, 1 - (y0 + r * mh + 0.6 + (k_ + 1) * hh_) / Hh), 1.0 / W, (hh_ - 0.15) / Hh, transform=fig.transFigure, fc=LCOL[ln], ec='none'))
cb = ax_mm(fig, x0, Hh - 3.6, 24, 1.4); cb.imshow(np.linspace(0, 1, 50)[None], aspect='auto', cmap=ERR2, extent=[lo, hi, 0, 1]); cb.set_yticks([])
cb.set_xticks([lo, hi]); cb.set_xticklabels([f'{100 * lo:.0f}', f'≥{100 * hi:.0f}']); cb.tick_params(length=1, pad=0.5, labelsize=5.0)
for sp in cb.spines.values(): sp.set_linewidth(0.3)
fig.text((x0 + 27) / W, 1 - (Hh - 2.9) / Hh, f'absolute error (pp); each map: the 4 lines (strip, colours as in a) × {E[E.scoring == "reads"].lib.nunique()} mixtures in deposit order', fontsize=5.0, va='center')
save(fig, 'f6c')
