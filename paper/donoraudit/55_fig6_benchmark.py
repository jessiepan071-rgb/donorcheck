"""Figure 6 (round 2). Read from its own genotypes, a public deconvolution benchmark is recovered (design: figures/design.toml; analysis
plan notes/consequence_plan_2026-11-14.md, section A). a, the 40 libraries of GSE123604 in deposited order: the composition their titles
state (above) and the composition read from the allele fractions in their reads (below); b, each library's title against the designed
mixture (or pure line) that its reads match; c, error of five reference-based methods scored as deposited, on re-quantified reads with the
deposited labels, and as the reads show; d, the rank of each method under the three scorings; e, one method's estimates against the truth
under the deposited and the read-defined scoring; f, stated against read-defined fraction, beside in-silico mixtures read the same way."""
import sys, os
from pathlib import Path
import numpy as np, pandas as pd
import figkit as fk
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
sys.path.insert(0, str(Path(__file__).parent)); import figdata as F, figparts as X
from figparts import GRN, BLU, VER, GD, GR, GL, GF, WH, NOTE, val, ival

e = X.e
LINES = ['MCF7', 'Hs 343.T', 'hTERT-HME1', 'Namalwa']; LCOL = {k: e.color('cellline', k) for k in LINES}
INK = e.color('scoring', 'reads'); DEP = e.color('scoring', 'deposited')
FB, FT, FA = fk.pt('base'), fk.pt('tick'), fk.pt('annot')
CO = F.mine("select * from g123_composition"); VA = F.mine("select * from g123_validation"); SC = F.mine("select * from g123_scores")
ST = F.mine("select gsm, title from g123_stated").drop_duplicates('gsm')
SUB = [('MCF7', 'MCF7'), ('Hs 343.T', 'Hs_343'), ('hTERT-HME1', 'hTERT'), ('Namalwa', 'Namalwa')]
def order_key(t):
    if 'pure' in t: return (0 if t.endswith('_1') else 2, LINES.index(next(k for k, s_ in SUB if s_ in t)))
    return (1, int(t.rsplit('_', 1)[1]))
def short(t):
    if 'pure' in t: return f"pure {next(k for k, s_ in SUB if s_ in t)}"
    return f"mixture {int(t.rsplit('_', 1)[1])}"
ST['k'] = ST.title.map(order_key); ST = ST.sort_values('k').reset_index(drop=True)
F.check(len(ST) == ival('g123_runs') // 2, 'a: 40 libraries')
W = CO.pivot_table(index='gsm', columns='line', values='fraction')[LINES]; S = CO.pivot_table(index='gsm', columns='line', values='stated')[LINES]
single = set(CO[CO.single_component].gsm)

fig = fk.figure('double', height=180, profile=fk.target())
gs = fig.add_gridspec(3, 2, height_ratios=[0.62, 1.0, 1.0], width_ratios=[0.95, 1.2])

# a  the deposit, library by library
ax = fig.add_subplot(gs[0, :]); fk.panel(ax, 'a', 'GSE123604: what the titles state and what the reads contain')
for x, g in enumerate(ST.gsm):
    for y0, M in ((1.15, S), (0.0, W)):
        b = 0
        for k in LINES:
            v = float(M.loc[g, k])
            if v > 0: ax.add_patch(Rectangle((x - 0.42, y0 + b), 0.84, v, fc=LCOL[k], ec='none'))
            b += v
    if g in single: ax.plot(x, -0.13, marker='^', ms=3.2, color=GD)

for x0, x1, lab in ((0, 3, 'titled pure'), (4, 35, 'titled mixtures 1–32'), (36, 39, 'titled pure')):
    ax.plot([x0 - 0.4, x1 + 0.4], [2.27, 2.27], color=GR, lw=0.6); ax.text((x0 + x1) / 2, 2.33, lab, fontsize=FT, color=GD, ha='center', va='bottom')
for i, k in enumerate(LINES):
    ax.add_patch(Rectangle((4 + i * 7.2, -0.47), 0.8, 0.17, fc=LCOL[k], ec='none'))
    ax.text(5.0 + i * 7.2, -0.385, k, fontsize=FT, color=GD, va='center')
ax.plot(33.2, -0.385, marker='^', ms=3.2, color=GD); ax.text(33.7, -0.385, 'a single line by its reads', fontsize=FT, color=GD, va='center')
ax.set_xlim(-0.6, 39.6); ax.set_ylim(-0.6, 2.6); ax.set_xticks([]); ax.set_yticks([0.5, 1.65]); ax.set_yticklabels(['reads', 'titles'], fontsize=FT, color=GD)
ax.tick_params(length=0); [sp.set_visible(False) for sp in ax.spines.values()]

# b  the relabelling: title against the designed composition the reads match
ax = fig.add_subplot(gs[1, 0]); fk.panel(ax, 'b', 'The labels are permuted; the design is intact')
D = np.array([S.loc[g].values for g in ST.gsm]); n = len(ST)
hit = {}
for i, g in enumerate(ST.gsm):
    dist = np.sqrt(((W.loc[g].values - D) ** 2).mean(axis=1)); j = int(np.argmin(dist))
    hit[i] = i if np.isclose(dist[j], dist[i]) else j
ax.plot([0, n], [0, n], color=GF, lw=2.4, zorder=0)
for i, j in hit.items():
    ax.add_patch(Rectangle((j + 0.08, i + 0.08), 0.84, 0.84, fc=GD if i == j else VER, ec='none', zorder=3))
for x0, x1, lab in ((0, 4, 'pure'), (4, 36, 'mixtures 1–32'), (36, 40, 'pure')):
    ax.plot([x0 + 0.15, x1 - 0.15], [-0.7, -0.7], color=GR, lw=0.6); ax.text((x0 + x1) / 2, -1.0, lab, fontsize=FA, color=GD, ha='center', va='bottom')
    ax.plot([-0.7, -0.7], [x0 + 0.15, x1 - 0.15], color=GR, lw=0.6); ax.text(-1.1, (x0 + x1) / 2, lab, fontsize=FA, color=GD, ha='right', va='center')
ax.text(n / 2, n + 1.0, 'design whose composition the reads match', fontsize=FA, color=GD, ha='center', va='top')
ax.text(-1.1, 13.6, 'deposited\ntitle', fontsize=FA, color=GD, ha='right', va='center', fontweight='bold', linespacing=1.0)
ax.text(n, 9.5, 'dark: the title names\nthe composition in the reads\nvermilion: the reads match\nanother designed library', fontsize=FA, color=NOTE, ha='right', va='center', linespacing=1.05)
ax.set_xlim(-11.5, n + 0.3); ax.set_ylim(n + 3.0, -3.4); ax.set_aspect('equal'); ax.axis('off'); ax.set_anchor('N')

# c  method errors under the three scorings
ax = fig.add_subplot(gs[1, 1]); fk.panel(ax, 'c', 'Against its reads, methods err ten times less')
P_ = SC.pivot_table(index='method', columns='scoring', values='rmse').sort_values('deposited')
SHORT = {'Constrained least squares': 'Constrained LS', 'nu-SVR (CIBERSORT)': 'ν-SVR (CIBERSORT)'}
for y, (m, r) in enumerate(P_.iterrows()):
    ax.plot([r.reads, r.reads_titles], [y, y], color=GF, lw=1.6, zorder=1, solid_capstyle='round')
    ax.plot([r.reads, r.deposited], [y, y], color=GL, lw=1.6, zorder=1, solid_capstyle='round')
    ax.scatter(r.deposited, y, s=22, color=DEP, lw=0, zorder=3); ax.scatter(r.reads_titles, y, s=20, facecolors=WH, edgecolors=GD, lw=0.8, zorder=3)
    ax.scatter(r.reads, y, s=22, color=INK, lw=0, zorder=4)
    ax.text(r.reads - 0.9, y, f'{r.reads:.1f}', fontsize=FA, color=GD, ha='right', va='center')
ax.set_yticks(range(len(P_))); ax.set_yticklabels([SHORT.get(i, i) for i in P_.index], fontsize=FT); ax.set_ylim(-0.6, len(P_) + 1.75)
ax.set_xlabel('RMSE (percentage points)', fontsize=FB, color=GD); ax.set_xlim(-4, 44); fk.chart(ax, grid=None)
ax.spines['bottom'].set_bounds(0, 40); ax.set_xticks([0, 10, 20, 30, 40])
for k, (lab, kw) in enumerate((('as the reads show', dict(color=INK, lw=0)), ('as deposited', dict(color=DEP, lw=0)), ('reads, deposited labels', dict(facecolors=WH, edgecolors=GD, lw=0.8)))):
    xk = [9.0, 9.0, 24.0][k]; yk = len(P_) + [0.55, 1.25, 0.55][k]
    ax.scatter(xk, yk, s=16, zorder=4, **kw); ax.text(xk + 1.4, yk, lab, fontsize=FA, color=GD, va='center')

# d  ranks
ax = fig.add_subplot(gs[2, 0]); fk.panel(ax, 'd', 'EPIC moves from fourth to last')
cols3 = ['deposited', 'reads_titles', 'reads']; R = P_[cols3].rank(axis=0).astype(int)
F.check(int(R.loc['EPIC', 'deposited']) == ival('g123_worst_dep_rank') and int(R.loc['EPIC', 'reads']) == 5, 'd: EPIC ranks as in the text')
for m, r in R.iterrows():
    col = VER if m == 'EPIC' else GR
    ax.plot(range(3), r.values, color=col, lw=1.6 if m == 'EPIC' else 0.9, marker='o', ms=4.5 if m == 'EPIC' else 3.5, zorder=3 if m == 'EPIC' else 2)
    ax.text(2.12, r['reads'], SHORT.get(m, m), fontsize=FA, color=VER if m == 'EPIC' else GD, va='center', ha='left', fontweight='bold' if m == 'EPIC' else 'normal')
ax.set_xticks(range(3)); ax.set_xticklabels(['as\ndeposited', 'reads,\ndeposited\nlabels', 'as the\nreads\nshow'], fontsize=FA)
ax.set_yticks(range(1, 6)); ax.set_yticklabels(['1, best', '2', '3', '4', '5, worst'], fontsize=FA)
ax.set_ylim(5.5, 0.5); ax.set_xlim(-0.2, 3.55); fk.chart(ax, grid=None); ax.spines['bottom'].set_bounds(0, 2)
ax.set_ylabel('Rank of the method', fontsize=FB, color=GD)

# e  one method, two truths
ax = fig.add_subplot(gs[2, 1]); m = SC[SC.scoring == 'reads'].sort_values('rmse').method.iloc[0]
fk.panel(ax, 'e', f"{SHORT.get(m, m)}: two truths")
for sc, col in (('deposited', DEP), ('reads', INK)):
    E = F.mine(f"select e.lib, e.line, e.estimate, t.fraction from g123_est_{sc} e join g123_in_{sc}_truth t using (lib, line) where e.method = '{m}'")
    ax.scatter(E.fraction, E.estimate, s=8, color=col, lw=0, alpha=0.9 if sc == 'reads' else 0.7, zorder=3 if sc == 'reads' else 2,
               label=f"{'deposited labels' if sc == 'deposited' else 'composition in the reads'}: RMSE {100 * np.sqrt(((E.estimate - E.fraction) ** 2).mean()):.1f}")
ax.plot([0, 1], [0, 1], color=GL, lw=0.8, zorder=1)
ax.set_xlabel('Truth (fraction of RNA)', fontsize=FB, color=GD); ax.set_ylabel('Estimate', fontsize=FB, color=GD)
ax.set_xlim(-0.03, 1.03); ax.set_ylim(-0.03, 1.12); fk.chart(ax, grid=None)
ax.legend(loc='upper left', frameon=False, fontsize=FA, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25)

saved = fk.save(fig, fk.out(F.ROOT, 'fig6_benchmark'), strict=not os.environ.get('FIG_DRAFT')); print(saved.report)
