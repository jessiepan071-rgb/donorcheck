"""Figure S1 (Additional file 3). From the sampling frame to testable series, and what one million reads resolve by protocol
(plan notes/consequence_plan_2026-11-14.md, amendment 2, section E). a, the funnel; b, why a series was not testable;
c, median panel sites at eight or more reads per library; d, share of stated within-series pairs resolved."""
import sys, json
from pathlib import Path
import numpy as np
import figkit as fk
sys.path.insert(0, str(Path(__file__).parent)); import figdata as F

e = fk.enc('donoraudit'); VER = e.color('finding', 'discrepancy')
GD, GR, GL = fk.c.grey_dark, fk.c.grey, fk.c.grey_light
FB, FT = fk.pt('base'), fk.pt('tick')
VV = json.loads((F.ROOT / 'manuscript/values.json').read_text()); val = lambda k: int(str(VV[k]['value'] if isinstance(VV[k], dict) else VV[k]).replace(',', ''))
FS = F.mine("select status, count(*) n from funnel_series group by 1"); PS = F.mine("select * from platform_summary")

fig = fk.figure('double', height=95, kind='supp', profile=fk.target())
gs = fig.add_gridspec(2, 2, width_ratios=[1.1, 1])

ax = fig.add_subplot(gs[0, 0]); fk.panel(ax, 'a', 'From the frame to testable series')
steps = [('GEO search results', val('frame_n')), ('Eligible series (the frame)', val('frame_eligible_n')), ('Drawn at random', val('drawn_n')), ('With deposited reads', val('withruns_n')),
         ('Testable', val('geo_eval_n')), ('Confirmed discrepancy', val('geo_confirmed_n')), ('After the consistency check', val('geo_E_n'))]
for i, (lab, n) in enumerate(steps):
    y = len(steps) - 1 - i; c = VER if i >= 5 else GR
    ax.barh(y, np.log10(n), color=c, height=0.62, lw=0); ax.text(np.log10(n) + 0.05, y, f'{n:,}', fontsize=FT, color=GD, va='center')
ax.set_yticks(range(len(steps))); ax.set_yticklabels([s for s, _ in steps][::-1], fontsize=FT); ax.set_xlim(0, 4.9)
ax.set_xticks([0, 1, 2, 3, 4]); ax.set_xticklabels(['1', '10', '100', '1,000', '10,000'], fontsize=FT); fk.chart(ax, grid=None)
ax.set_xlabel('Series (log scale)', fontsize=FB, color=GD)

ax = fig.add_subplot(gs[1, 0]); fk.panel(ax, 'b', 'Why the other sampled series were not testable')
order = ['no stated relation between libraries', 'no stated pair resolvable at one million reads', 'removed by record review or genotype quality control', 'excluded (not a human experiment)']
labels = ['No stated relation between libraries', 'No stated pair resolvable', 'Lost at review, quality control or library filter', 'Not a human experiment']
fs = FS.set_index('status').n
for i, (k, lab) in enumerate(zip(order, labels)):
    y = len(order) - 1 - i; n = int(fs.get(k, 0)); ax.barh(y, n, color=GR, height=0.62, lw=0); ax.text(n + 1.5, y, str(n), fontsize=FT, color=GD, va='center')
ax.set_yticks(range(len(order))); ax.set_yticklabels(labels[::-1], fontsize=FT); ax.set_xlim(0, 100); fk.chart(ax, grid=None)
ax.set_xlabel('Series', fontsize=FB, color=GD)

cls = ["10x 3'", "10x 5'", 'single-nucleus', 'full-length (plate)', 'other droplet or well', 'bulk RNA-seq']
names = ["10x 3′", "10x 5′", 'Single-nucleus', 'Plate-based full-length', 'Other droplet or well', 'Bulk RNA-seq']
P_ = PS.set_index('protocol').reindex(cls)
ax = fig.add_subplot(gs[0, 1]); fk.panel(ax, 'c', 'Panel sites covered at one million reads')
for i, (k, lab) in enumerate(zip(cls, names)):
    y = len(cls) - 1 - i; v = P_.loc[k, 'median_sites']; ax.barh(y, v, color=GR, height=0.62, lw=0)
    ax.text(v + 150, y, f"{int(round(v, -2)):,}  ({int(P_.loc[k, 'series'])} series)", fontsize=FT, color=GD, va='center')
ax.set_yticks(range(len(cls))); ax.set_yticklabels(names[::-1], fontsize=FT); ax.set_xlim(0, 17000); fk.chart(ax, grid=None)
ax.set_xlabel('Median sites at eight or more reads per library', fontsize=FB, color=GD)

ax = fig.add_subplot(gs[1, 1]); fk.panel(ax, 'd', 'Stated within-series pairs resolved')
for i, k in enumerate(cls):
    y = len(cls) - 1 - i; v = P_.loc[k, 'resolved_share']; ax.barh(y, 100 * v, color=GR, height=0.62, lw=0)
    ax.text(100 * v + 1.5, y, f"{100 * v:.0f}%  ({int(P_.loc[k, 'stated_pairs']):,} pairs)", fontsize=FT, color=GD, va='center')
ax.set_yticks(range(len(cls))); ax.set_yticklabels(names[::-1], fontsize=FT); ax.set_xlim(0, 100); fk.chart(ax, grid=None)
ax.set_xlabel('% of stated pairs with a same-person or different-people call', fontsize=FB, color=GD)

saved = fk.save(fig, fk.out(F.ROOT, 'figS1_funnel')); print(saved.report)
