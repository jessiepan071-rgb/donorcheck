"""Figure 5 (round 2). Deposited cell-line labels hold for most libraries, but not for every library (design: figures/design.toml).
a, every authenticable library, grouped by the line it is deposited as: opposite-homozygote rate to the complete reference genotype of
that line (matched, inconclusive, not the named line; co-culture fibroblasts whose record is correct); b, calibration on the same scale:
matched libraries against every other reference line and the reference lines against each other; c, GSE182694: marker expression of the
library deposited as MDA-MB-361 beside other lines of the same atlas; d, rate to the named line against rate to the nearest other line."""
import sys, os
from pathlib import Path
import numpy as np, pandas as pd
import figkit as fk
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
sys.path.insert(0, str(Path(__file__).parent)); import figdata as F, figparts as X
from figparts import GRN, BLU, VER, GD, GR, GL, GF, WH, NOTE, val, ival

FB, FT, FA = fk.pt('base'), fk.pt('tick'), fk.pt('annot')
Z = 1.2e-4
S = F.q("select * from cellauth_auth2_samples")
A = S[S.call.str.startswith('matches named') | S.call.str.startswith('not the named') | S.call.eq('inconclusive (rate)')].copy()
F.check(len(A) == ival('cl_auth_n'), 'a: 304 authenticable libraries (first reading)')
COCULT = {'GSM3436981', 'GSM3436982', 'GSM3436983'}       # fibroblasts sorted from an HT1080 + NHDF co-culture, as the record states
A['state'] = np.where(A.gsm.isin(COCULT), 'cocult', np.where(A.call.str.startswith('not the named'), 'off', np.where(A.call.str.startswith('matches'), 'ok', 'inc')))
F.check(int((A.state == 'off').sum()) == ival('clr_off_n'), 'a: 4 libraries not the named line after record review')
PRETTY = {'MCF7': 'MCF7', 'TF1': 'TF-1', 'MDAMB231': 'MDA-MB-231', 'HEL': 'HEL', 'U266B1': 'U266B1', 'A549': 'A549', 'THP1': 'THP-1', 'SKOV3': 'SK-OV-3',
          'HELA': 'HeLa', 'PANC1': 'PANC-1', 'HT1080': 'HT-1080', 'SKMEL5': 'SK-MEL-5', 'HSC3': 'HSC-3', 'CAL27': 'CAL 27', 'SKNSH': 'SK-N-SH', 'KLE': 'KLE',
          'JURKAT': 'Jurkat', 'KYSE30': 'KYSE-30', 'HL60': 'HL-60', 'MDAMB436': 'MDA-MB-436', 'HEPG2': 'Hep G2', 'K562': 'K-562', 'U2OS': 'U-2 OS',
          'HCC827': 'HCC827', 'BT549': 'BT-549', 'MDAMB453': 'MDA-MB-453', 'HCC1954': 'HCC1954', 'MDAMB361': 'MDA-MB-361', 'SKBR3': 'SK-BR-3'}
A['line'] = A.ccle_ref.str.split('_').str[0].map(PRETTY)
F.check(A.line.notna().all(), 'a: every reference line named')
CC = F.q("select rate, same_individual from cellauth_auth2_ccle_pairs"); NU = F.q("select rate from cellauth_auth2_null_pairs")
COL = {'ok': GRN, 'inc': GL, 'off': VER, 'cocult': GD}
xt = lambda a_: (a_.xaxis.set_major_locator(FixedLocator([Z, 1e-3, 5e-3, 1e-2, 1e-1])), a_.xaxis.set_major_formatter(FixedFormatter(['0', '0.1%', '0.5%', '1%', '10%'])),
                 a_.xaxis.set_minor_locator(NullLocator()))

fig = fk.figure('double', height=175, profile=fk.target())
gs = fig.add_gridspec(3, 2, height_ratios=[1.2, 0.55, 0.62], width_ratios=[1.12, 1.0])

# a  every library by the line it is deposited as
ax = fig.add_subplot(gs[0:2, 0]); fk.panel(ax, 'a', 'Libraries deposited as 29 lines, each against its named reference genotype')
order = A.groupby('line').size().sort_values(ascending=False).index.tolist()
ax.axvspan(8e-5, 0.005, color=fk.c['green@t0.4'], alpha=0.22, lw=0, zorder=0); ax.axvspan(0.01, 0.3, color=fk.c['blue@t0.4'], alpha=0.22, lw=0, zorder=0)
rng = np.random.default_rng(5)
for y, ln in enumerate(order):
    d = A[A.line == ln]
    for st in ('ok', 'inc', 'cocult', 'off'):
        dd = d[d.state == st]
        if len(dd): ax.scatter(dd.named_rate.clip(lower=Z) * np.exp(rng.uniform(-0.06, 0.06, len(dd))), y + rng.uniform(-0.22, 0.22, len(dd)),
                               s=12 if st == 'off' else 7, color=COL[st], lw=0, zorder=4 if st == 'off' else 3, alpha=1 if st in ('off', 'cocult') else 0.75)
    ax.text(0.29, y, f'{len(d)}', fontsize=FA, color=NOTE, ha='right', va='center')
for _, r in A[A.state == 'off'].iterrows():
    y = order.index(r.line); best = PRETTY.get(r.best_ccle.split('_')[0], r.best_ccle)
    note = f'is {best}' if r.call.endswith('MDAMB231_BREAST') else ('second person' if r.gse == 'GSE249058' else 'no match')
    ax.annotate(f'{r.gse}\n{note}', xy=(r.named_rate, y), xytext=(0.0112, y - 0.95 if (y >= 25 or r.line == 'PANC-1') else y + 0.95), fontsize=FA, color=VER, ha='left', va='center', linespacing=1.0,
                arrowprops=dict(arrowstyle='-', color=VER, lw=0.5), zorder=6)
ax.set_xscale('log'); ax.set_xlim(8e-5, 0.3); ax.set_ylim(len(order) - 0.4, -1.4); ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=FA); xt(ax)
fk.chart(ax, grid=None); ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
ax.text(1.4e-3, -1.0, 'named line', fontsize=FA, color=GRN, ha='center', va='center')
ax.text(0.055, -1.0, 'another person', fontsize=FA, color=BLU, ha='center', va='center')
ax.text(0.29, -1.0, 'n', fontsize=FA, color=NOTE, ha='right', va='center')

# b  calibration on the same scale
ax = fig.add_subplot(gs[2, 0]); fk.panel(ax, 'b', 'Reference lines are far apart')
bins = np.logspace(np.log10(8e-5), np.log10(0.3), 46)
for vals, c, lb, y0 in ((A[A.state == 'ok'].named_rate.clip(lower=Z), GRN, 'matched libraries, own line', 2),
                        (NU.rate.clip(lower=Z), GR, 'matched libraries, every other line', 1), (CC[~CC.same_individual.astype(bool)].rate, BLU, 'reference lines, pairwise', 0)):
    h, ed = np.histogram(vals, bins=bins); h = h / h.max() * 0.6
    ax.bar(ed[:-1], h, width=np.diff(ed), bottom=y0, align='edge', color=c, lw=0)
    ax.text(0.29 if c != GRN else 9e-5, y0 + 0.8, f'{lb} ({len(vals):,})', fontsize=FA, color=GD, va='center', ha='right' if c != GRN else 'left')
for t in (0.005, 0.01): ax.plot([t, t], [-0.1, 2.9], color=GD, lw=0.5, ls=(0, (2, 2)))
ax.set_xscale('log'); ax.set_xlim(8e-5, 0.3); ax.set_ylim(-0.1, 3.2); ax.set_yticks([]); xt(ax)
fk.chart(ax, grid=None); ax.spines['left'].set_visible(False); ax.set_xlabel('Opposite-homozygote rate (log scale)', fontsize=FB, color=GD)

# c  GSE182694: the deposited 'MDA-MB-361' library
ax = fig.add_subplot(gs[1:, 1]); fk.panel(ax, 'd', 'A library deposited as MDA-MB-361 expresses like MDA-MB-231')
M = F.q("select * from audit_geo_case_gse182694").set_index('gene')
genes = ['ESR1', 'PGR', 'GATA3', 'FOXA1', 'ERBB2', 'KRT19', 'CDH1', 'EPCAM', 'VIM', 'CD44']
cols = list(M.columns); V = np.log10(M.loc[genes, cols].values + 1).T
im = ax.imshow(V, aspect='auto', cmap=fk.cmap(), vmin=0, vmax=4)
yl = ['"MDA-MB-361"\n(reads: MDA-MB-231)' if 'deposited' in c else c for c in cols]
ax.set_yticks(range(len(cols))); ax.set_yticklabels(yl, fontsize=FA)
ax.set_xticks(range(len(genes))); ax.set_xticklabels([f'$\\it{{{g}}}$' for g in genes], fontsize=FA, rotation=45, ha='right', rotation_mode='anchor')
dep = [k for k, c in enumerate(cols) if 'deposited' in c][0]
ax.add_patch(Rectangle((-0.5, dep - 0.5), len(genes), 1, fill=False, ec=VER, lw=1.3))
ax.tick_params(length=0); [s_.set_visible(False) for s_ in ax.spines.values()]
fk.colorkey(ax, im, 'log$_{10}$(CPM + 1)')

# d  matched libraries are far from every other line
ax = fig.add_subplot(gs[0, 1]); fk.panel(ax, 'c', f"{val('clr_off_n')} of {val('clr_auth_n')} libraries are not their named line")
for st, lb in (('ok', 'named line'), ('inc', 'inconclusive'), ('cocult', 'co-culture fibroblasts, record correct'), ('off', 'not the named line')):
    d = A[A.state == st]
    ax.scatter(d.named_rate.clip(lower=Z), d.other_rate.clip(lower=Z), s=12 if st == 'off' else 7, color=COL[st], lw=0, zorder=4 if st == 'off' else 3,
               label=f'{lb} ({len(d)})')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(8e-5, 0.3); ax.set_ylim(8e-5, 0.3); xt(ax)
ax.yaxis.set_major_locator(FixedLocator([Z, 1e-3, 1e-2, 1e-1])); ax.yaxis.set_major_formatter(FixedFormatter(['0', '0.1%', '1%', '10%'])); ax.yaxis.set_minor_locator(NullLocator())
for t in (0.005, 0.01): ax.plot([t, t], [8e-5, 0.3], color=GD, lw=0.5, ls=(0, (2, 2)))
fk.chart(ax, grid=None)
ax.set_xlabel('Rate to the named line', fontsize=FB, color=GD); ax.set_ylabel('Rate to the nearest other line', fontsize=FB, color=GD)
ax.legend(loc='lower right', frameon=False, fontsize=FA, handletextpad=0.2, borderaxespad=0.2, labelspacing=0.3)
saved = fk.save(fig, fk.out(F.ROOT, 'fig5_celllines'), strict=not os.environ.get('FIG_DRAFT')); print(saved.report)
