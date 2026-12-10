"""Figure 3 (round 2). About 7% of testable public human single-cell series deposit libraries whose genotypes contradict the stated
donors (design: figures/design.toml). a, the 29 series flagged by the pre-specified screen, each followed across the six layers of the
estimate to the layer at which it was set aside (with the reason) or kept; under each layer the weighted share with its 95% interval;
b, every testable series by sample type, discrepant ones in vermilion, with the weighted share; c, secondary endpoints;
d, the discrepant series of both sets against their linked publications."""
import sys, os
from pathlib import Path
import numpy as np, pandas as pd
import figkit as fk
from matplotlib.patches import Rectangle
sys.path.insert(0, str(Path(__file__).parent)); import figdata as F, figparts as X
from figparts import GRN, BLU, VER, GD, GR, GL, GF, WH, NOTE, val, ival

FB, FT, FA = fk.pt('base'), fk.pt('tick'), fk.pt('annot')
L = F.q(f"select * from {F.GEO}_series_by_layer").set_index('gse_a'); LC = list(L.columns)
SR = F.q(f"select gse, stratum, year from {F.GEO}_series").set_index('gse')
SE = F.q(f"select * from {F.GEO}_sensitivity")
L = L.astype(object).where(L.notna(), False).astype(bool)
fl = L[L[LC[0]]].join(SR)
F.check(len(fl) == ival('geo_prespec_n'), 'a: 29 flagged series')
last = fl[LC].apply(lambda r: max(k for k, c in enumerate(LC) if r[c]), axis=1)
fl = fl.assign(last=last).sort_values(['last', 'stratum', 'year'], ascending=[True, True, True])
REASON = {'GSE197036': 'donors of both sexes share one genotype', 'GSE151878': 'co-culture stated in the record',
          'GSE220468': 'cells from matching cords (paper)', 'GSE121477': 'fibroblasts sorted from a co-culture',
          'GSE135202': 'two separate collections', 'GSE173252': 'record ambiguous', 'GSE214607': 'fetal villi beside maternal decidua',
          'GSE237070': 'spatial library', 'GSE338025': 'DNA methylation libraries', 'GSE242790': 'T-cell receptor libraries',
          'GSE163018': 'chromatin accessibility libraries', 'GSE107073': 'chromatin accessibility library',
          'GSE146981': 'call did not recur', 'GSE269521': 'call did not recur', 'GSE118127': 'intransitive calls at depth',
          'GSE267108': 'partner holds few human reads', 'GSE191041': 'paper: duplicate libraries of two passages',
          'GSE235866': 'corrected controls are relatives', 'GSE242526': 'one stated donor, at least two people',
          'GSE132672': 'one stated line, two people', 'GSE249058': 'replicate carries a second person', 'GSE182694': 'MDA-MB-361 library is MDA-MB-231',
          'GSE174609': 'pre- and post-treatment, two people', 'GSE301351': 'tumour and blood, two people', 'GSE310542': 'two participants, one person',
          'GSE331527': 'edited clones from another person', 'GSE116141': 'mucosa and blood, two people', 'GSE130888': 'two patients, one person',
          'GSE275070': 'two healthy subjects, one person'}
F.check(set(REASON) == set(fl.index), 'a: a reason for every flagged series')
TYPE = {'primary_tissue': 'tissue', 'primary_culture': 'culture', 'organoid': 'organoid', 'cell_line': 'cell line'}

fig = fk.figure('double', height=185, profile=fk.target())
gs = fig.add_gridspec(2, 3, height_ratios=[1.75, 0.85], width_ratios=[1.3, 0.85, 0.95])

# a  the ledger
ax = fig.add_subplot(gs[0, :]); fk.panel(ax, 'a', 'Every series flagged by the pre-specified screen, followed to the layer at which it was set aside or kept')
HEAD = ['Pre-specified\nscreen', '+ full records\nread', '+ expression\nlibraries only', '+ confirmed on\ndisjoint reads', '+ calls internally\nconsistent', '+ linked papers\nread']
XC = np.arange(6) * 1.0; n = len(fl); RH = 1.0
for r, (g, row) in enumerate(fl.iterrows()):
    y = r * RH; k = int(row['last']); kept_E = bool(row[LC[4]])
    col = VER if kept_E else GR
    ax.plot([XC[0], XC[k]], [y, y], color=col, lw=1.3 if kept_E else 0.9, zorder=2, solid_capstyle='round')
    for c in range(k + 1):
        ax.scatter(XC[c], y, s=13 if kept_E else 9, color=col, lw=0, zorder=3)
    if k < 5:
        ax.scatter(XC[k + 1], y, s=12, marker='x', color=GR, lw=0.8, zorder=3)
        tx = XC[k + 1] + 0.12
    else:
        tx = XC[5] + 0.18
    ax.text(tx, y, REASON[g], fontsize=FA, color=VER if kept_E else NOTE, ha='left', va='center')
    ax.text(-0.22, y, g, fontsize=FA, color=GD, ha='right', va='center')
    ax.add_patch(Rectangle((-1.45, y - 0.27), 0.11, 0.54, fc=X.e.color('stratum', row['stratum']), ec='none'))
    ax.text(-1.28, y, TYPE[row['stratum']], fontsize=FA, color=NOTE, ha='left', va='center')
for c, hd in enumerate(HEAD):
    ax.text(XC[c], -1.55, hd, fontsize=FA, color=VER if c == 4 else GD, ha='center', va='bottom', linespacing=1.0, fontweight='bold' if c == 4 else 'normal')
    s = SE[(SE.layer == LC[c]) & (SE.stratum == 'all')].iloc[0]
    yb = n * RH + 0.35
    ax.text(XC[c], yb, f"{100 * s.share:.1f}%", fontsize=FB, color=VER if c == 4 else GD, ha='center', va='top', fontweight='bold')
    ax.text(XC[c], yb + 1.25, f"{100 * s.lo:.1f}–{100 * s.hi:.1f}%", fontsize=FA, color=NOTE, ha='center', va='top')
    ax.text(XC[c], yb + 2.2, f"{int(s.with_discrepancy)} of {int(s.series)}", fontsize=FA, color=NOTE, ha='center', va='top')
    ax.plot([XC[c], XC[c]], [-0.6, n * RH - 0.4], color=GF, lw=3.5, zorder=0)
ax.text(-1.42, n * RH + 0.35, 'weighted share', fontsize=FA, color=GD, ha='left', va='top')
ax.text(-1.42, n * RH + 1.6, '95% CI', fontsize=FA, color=NOTE, ha='left', va='top')
ax.text(-1.42, n * RH + 2.55, 'series', fontsize=FA, color=NOTE, ha='left', va='top')
ax.add_patch(Rectangle((XC[4] - 0.42, -1.75), 0.84, n * RH + 5.2, fc='none', ec=VER, lw=0.7, ls=(0, (2, 2)), zorder=1))
ax.set_xlim(-1.5, 7.55); ax.set_ylim(n * RH + 3.6, -2.6); ax.axis('off')

# b  by sample type: every testable series
ax = fig.add_subplot(gs[1, 0]); fk.panel(ax, 'b', 'Organoid series carry the most discrepancies')
T = X.geo_testable(); W = 27; y = 0.0
for st, lab in (('organoid', 'Organoid'), ('cell_line', 'Cell line'), ('primary_culture', 'Primary culture'), ('primary_tissue', 'Primary tissue')):
    d = T[T.stratum == st].sort_values('disc', ascending=False)
    s = SE[(SE.layer == LC[4]) & (SE.stratum == st)].iloc[0]
    ax.add_patch(Rectangle((0, y - 0.62), 0.62, 0.62, fc=X.e.color('stratum', st), ec='none'))
    ax.text(0.95, y - 0.31, lab, fontsize=FT, color=GD, ha='left', va='center', fontweight='bold')
    ax.text(W - 0.16, y - 0.31, f"{100 * s.share:.0f}%  ({int(s.with_discrepancy)} of {int(s.series)})", fontsize=FA, color=VER, ha='right', va='center')
    y -= 0.85
    for k, (g, rr) in enumerate(d.iterrows()):
        ax.add_patch(Rectangle((k % W, y - (k // W) - 0.84), 0.84, 0.84, fc=VER if rr.disc else GL, ec='none'))
    y -= (len(d) - 1) // W + 1 + 0.75
ax.text(0, y + 0.1, 'one square per testable series; vermilion, a discrepancy; weighted share', fontsize=FA, color=NOTE, ha='left', va='top')
ax.set_xlim(-0.2, W + 0.1); ax.set_ylim(y - 1.0, 0.45); ax.set_aspect('equal'); ax.axis('off'); ax.set_anchor('N')

# c  secondary endpoints
ax = fig.add_subplot(gs[1, 1]); fk.panel(ax, 'c', 'Mixed libraries and contradicted sex')
E = F.q(f"select * from {F.GEO}_estimates")
rows = [('Undeclared mixed library,\nper series', E[(E.endpoint.str.startswith('undeclared')) & (E.stratum == 'all')].iloc[0]),
        ('in organoid series', E[(E.endpoint.str.startswith('undeclared')) & (E.stratum == 'organoid')].iloc[0]),
        ('Stated sex contradicted,\nper library', E[(E.endpoint.str.startswith('sex')) & (E.stratum == 'all')].iloc[0])]
for y, (lab, s) in enumerate(rows):
    ax.plot([100 * s.lo, 100 * s.hi], [y, y], color=GD, lw=1.4, solid_capstyle='round', zorder=2)
    ax.scatter(100 * s.p, y, s=26, color=GD, lw=0, zorder=3)
    ax.text(100 * s.hi + 1.5, y, f"{100 * s.p:.1f}%  ({int(s.events)} of {int(s.n)})", fontsize=FA, color=GD, ha='left', va='center')
    ax.text(-1, y - 0.42, lab, fontsize=FA, color=GD, ha='left', va='bottom', linespacing=1.0)
ax.set_ylim(2.45, -0.85); ax.set_xlim(-1, 62); ax.set_yticks([])
fk.chart(ax, grid=None); ax.spines['left'].set_visible(False); ax.set_xticks([0, 20, 40]); ax.spines['bottom'].set_bounds(0, 40)
ax.set_xlabel('% with 95% CI (weighted)', fontsize=FB, color=GD)

# d  the discrepant series and their papers, both sets
ax = fig.add_subplot(gs[1, 2]); fk.panel(ax, 'd', 'Most discrepancies contradict the papers too')
RC = F.mine("select class from geo_paper_reconcile where counted_F")
geo = {'paper': ival('f_contra_paper'), 'record': 0, 'none': ival('f_contra_record')}
msk = {'paper': ival('msk_contra_paper'), 'record': ival('msk_record_wrong'), 'none': ival('msk_disc_n') - ival('msk_contra_paper') - ival('msk_record_wrong')}
F.check(sum(geo.values()) == ival('f_series'), 'd: random-sample tally')
cols = {'paper': VER, 'record': GR, 'none': GL}
labs = {'paper': 'genotypes contradict the paper', 'record': 'only the record is wrong', 'none': 'paper not checkable or inconsistent'}
for r, (name, d) in enumerate((('Random sample', geo), ('Discovery set', msk))):
    y0 = -r * 2.6; x = 0
    ax.text(0, y0 + 0.95, f'{name} ({sum(d.values())} series)', fontsize=FT, color=GD, ha='left', va='bottom', fontweight='bold')
    for kk in ('paper', 'record', 'none'):
        for _ in range(d[kk]):
            ax.add_patch(Rectangle((x, y0 - 0.5), 0.86, 1.15, fc=cols[kk], ec='none')); x += 1
for k_, kk in enumerate(('paper', 'record', 'none')):
    y = -5.6 - k_ * 1.25
    ax.add_patch(Rectangle((0, y - 0.4), 0.86, 0.8, fc=cols[kk], ec='none'))
    ax.text(1.3, y, labs[kk], fontsize=FA, color=GD, va='center')
ax.set_xlim(-0.2, 14.5); ax.set_ylim(-8.6, 2.6); ax.axis('off')

saved = fk.save(fig, fk.out(F.ROOT, 'fig3_estimate'), strict=not os.environ.get('FIG_DRAFT')); print(saved.report)
