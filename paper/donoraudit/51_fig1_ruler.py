"""Figure 2 (round 2). Opposite homozygotes in about one million deposited reads identify the person behind each library (design:
figures/design.toml). a, every pair of single-person libraries sharing >= 300 panel sites: opposite-homozygote rate against shared sites
(2-D density by call) with the distribution of the rate; b, nuclear against mitochondrial calls; c, sex from the same reads; d, rates of the
flagged pairs and controls at the first million and on five million disjoint reads; e, het-hom discordance of same-person calls against
the two thirds expected for a parent and child; f, informative sites per pair of donorcheck, Somalier and ntsm on the same libraries."""
import sys, os
from pathlib import Path
import numpy as np, pandas as pd
import figkit as fk
from matplotlib.colors import ListedColormap
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
sys.path.insert(0, str(Path(__file__).parent)); import figdata as F, figparts as X
from figparts import GRN, BLU, VER, GD, GR, GL, GF, WH, NOTE, val, ival

FB, FT, FA = fk.pt('base'), fk.pt('tick'), fk.pt('annot')
S, i, j, n, o = F.allpairs()
single = (S.library == 'single').values
ok = (n >= 300) & single[i] & single[j]; nn, rr = n[ok], o[ok] / n[ok]
F.check(ok.sum() == ival('pairs_resolved'), 'a: pair count as in the text')
P = F.q(f"select * from {F.GEO}_pairs where gse_a = gse_b")
SM = F.q(f"select * from {F.GEO}_samples")
CF = F.q(f"select * from {F.GEO}_confirm_pairs").drop_duplicates(['role', 'gsm_a', 'gsm_b'])
CF = CF[CF.gse.isin(F.q(f"select gse from {F.GEO}_series").gse)]
RH = F.mine("select * from relatives_hethom_after_sorted where set = 'geo'")
TP = F.mine("select * from toolcmp_pairs where depth = 1000000")

fig = fk.figure('double', height=175, profile=fk.target())
gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.05], width_ratios=[1.05, 1.05, 1])
ZERO = 2.2e-5
cls = lambda r: np.where(r < 0.005, 0, np.where(r < 0.01, 1, 2))

# a  the ruler: rate (x) against shared sites (y), the distribution of the rate on top
ax = fig.add_subplot(gs[0:2, 0:2]); fk.panel(ax, 'a', 'Opposite homozygotes separate one person from two, more cleanly as shared sites increase')
ye = np.logspace(np.log10(300), np.log10(nn.max() * 1.05), 40)
xe = np.concatenate([[1.4e-5, 3.4e-5], np.logspace(np.log10(5e-5), np.log10(0.45), 56)])
rx = np.where(rr == 0, ZERO, rr)
H, _, _ = np.histogram2d(rx, nn, bins=[xe, ye])
xc = np.sqrt(xe[:-1] * xe[1:]); kind = cls(np.where(xc < 3.5e-5, 0, xc))
GRY = [fk.c['grey_light@t0.4'], fk.c.grey_light, fk.c['grey@t0.4'], fk.c.grey, fk.c['grey_dark@t0.4'], fk.c['grey_dark@t0.2'], fk.c.grey_dark]
for k_, name in ((0, 'green'), (1, None), (2, 'blue')):
    ramp = fk.seq(7, name=name) if name else GRY
    Z = np.ma.masked_where((H == 0) | (kind[:, None] != k_), np.log10(np.maximum(H, 1)))
    ax.pcolormesh(xe, ye, Z.T, cmap=ListedColormap(ramp), vmin=0, vmax=np.log10(H.max()), shading='flat', rasterized=True, zorder=2)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1.4e-5, 0.45); ax.set_ylim(300, ye[-1])
for t in (0.005, 0.01): ax.plot([t, t], [300, ye[-1]], color=GD, lw=0.6, ls=(0, (2, 2)), zorder=3)
ax.xaxis.set_major_locator(FixedLocator([ZERO, 1e-4, 1e-3, 5e-3, 1e-2, 1e-1])); ax.xaxis.set_major_formatter(FixedFormatter(['0', '0.01%', '0.1%', '0.5%', '1%', '10%']))
ax.xaxis.set_minor_locator(NullLocator())
ax.yaxis.set_major_locator(FixedLocator([300, 1000, 3000, 10000])); ax.yaxis.set_major_formatter(FixedFormatter(['300', '1,000', '3,000', '10,000']))
ax.yaxis.set_minor_locator(NullLocator())
fk.chart(ax, grid=None)
ax.set_ylabel('Panel sites shared by the two libraries (log scale)', fontsize=FB, color=GD)
ax.set_xlabel('Opposite-homozygote rate among shared sites (log scale)', fontsize=FB, color=GD)
nS, nD = int((P.nuclear == 'same').sum()), int((P.nuclear == 'different').sum())
top = ye[-1] / 1.25
ax.text(3.9e-5, top, f'same person\n{nS:,} calls within series', fontsize=FB, color=GRN, ha='left', va='top', linespacing=1.05,
        bbox=dict(fc=WH, ec='none', pad=1.0, alpha=0.85), zorder=5)
ax.text(0.4, top, f'different people\n{nD:,} calls within series', fontsize=FB, color=BLU, ha='right', va='top', linespacing=1.05,
        bbox=dict(fc=WH, ec='none', pad=1.0, alpha=0.85), zorder=5)
ax.text(0.0071, 330, 'not\ncalled', fontsize=FA, color=GD, ha='center', va='bottom', linespacing=1.0, bbox=dict(fc=WH, ec='none', pad=0.5, alpha=0.85), zorder=5)
mid1000 = ((rr >= 0.005) & (rr < 0.01) & (nn >= 1000)).sum() / (nn >= 1000).sum()
ax.text(4.2e-5, 330, f"{ok.sum():,} pairs of\nsingle-person libraries;\nwith ≥1,000 shared sites,\n{100 * mid1000:.1f}% fall between\nthe thresholds\n\ndarker: more pairs",
        fontsize=FT, color=NOTE, ha='left', va='bottom', linespacing=1.1, zorder=5)
mg = ax.inset_axes([0, 1.015, 1, 0.17], zorder=1); mg._figkit_kind = 'mini'
h, _ = np.histogram(rx, bins=xe)
mg.bar(xe[:-1], h, width=np.diff(xe), align='edge', color=[GRN if k_ == 0 else (GL if k_ == 1 else BLU) for k_ in kind], lw=0)
mg.set_xscale('log'); mg.set_yscale('log'); mg.set_xlim(ax.get_xlim()); mg.set_ylim(0.8, h.max() * 1.5); mg.set_xticks([]); mg.set_yticks([])
mg.xaxis.set_minor_locator(NullLocator()); mg.yaxis.set_minor_locator(NullLocator())
for sp in mg.spines.values(): sp.set_visible(False)
mg.text(0.995, 0.95, 'all pairs (log count)', transform=mg.transAxes, fontsize=FA, color=NOTE, ha='right', va='top')

# b  two layers, one call
ax = fig.add_subplot(gs[0, 2]); fk.panel(ax, 'b', 'Nuclear and mitochondrial calls never conflict')
PA = F.q(f"select nuclear, mt from {F.GEO}_pairs")                     # all screened pairs, within and between series, as in the text
B = PA[PA.nuclear.isin(['same', 'different']) & PA.mt.isin(['same', 'different'])]
T = B.groupby(['nuclear', 'mt']).size()
F.check(T.get(('same', 'different'), 0) == 0 and len(B) == ival('both_layers_n'), 'b: no conflict, pair count as in the text')
ax.set_xlim(-0.95, 2.02); ax.set_ylim(-0.62, 2.02); ax.axis('off')
cells = {('same', 'same'): (0, 1, GRN), ('different', 'different'): (1, 0, BLU), ('different', 'same'): (1, 1, GL), ('same', 'different'): (0, 0, None)}
for (nu, mt), (cx, cy, col) in cells.items():
    v = int(T.get((nu, mt), 0))
    if col is None:
        ax.add_patch(FancyBboxPatch((cx + 0.04, cy + 0.05), 0.92, 0.9, boxstyle='square,pad=0', fc=WH, ec=VER, lw=0.9, ls=(0, (2, 1.5))))
        ax.text(cx + 0.5, cy + 0.5, '0 pairs', fontsize=FB, color=VER, ha='center', va='center', fontweight='bold')
    else:
        ax.add_patch(FancyBboxPatch((cx + 0.04, cy + 0.05), 0.92, 0.9, boxstyle='square,pad=0', fc=col, ec='none'))
        ax.text(cx + 0.5, cy + 0.5, f'{v:,}', fontsize=FB, color=fk.on(col), ha='center', va='center', fontweight='bold')
ax.text(0.5, -0.03, 'nuclear:\nsame', fontsize=FT, color=GD, ha='center', va='top', linespacing=1.0); ax.text(1.5, -0.03, 'nuclear:\ndifferent', fontsize=FT, color=GD, ha='center', va='top', linespacing=1.0)
ax.text(-0.04, 1.5, 'mtDNA:\nsame', fontsize=FT, color=GD, ha='right', va='center', linespacing=1.0)
ax.text(-0.04, 0.5, 'mtDNA:\ndifferent', fontsize=FT, color=GD, ha='right', va='center', linespacing=1.0)

# c  sex
ax = fig.add_subplot(gs[1, 2]); fk.panel(ax, 'c', 'Sex read from the same reads')
Xs = SM[SM.claim_sex.isin(['F', 'M']) & SM.y_frac.notna()].copy(); Xs['xi'] = np.log10(Xs.xist + 1)
male = (Xs.y_frac >= 0.25) & (Xs.xist <= 10); female = (Xs.y_frac <= 0.03) & (Xs.xist >= 20)
Xs['conflict'] = (male & (Xs.claim_sex == 'F')) | (female & (Xs.claim_sex == 'M'))
for sx, mk, c, lab in (('F', 'o', GD, 'stated female'), ('M', '^', GR, 'stated male')):
    d = Xs[(Xs.claim_sex == sx) & ~Xs.conflict]; ax.scatter(d.y_frac, d.xi, s=4, marker=mk, color=c, lw=0, alpha=0.6, label=lab, rasterized=True)
d = Xs[Xs.conflict]; ax.scatter(d.y_frac, d.xi, s=12, facecolor='none', edgecolor=VER, lw=0.8, label=f'contradicted ({len(d)})', zorder=4)
ax.axvspan(0.03, 0.25, color=GF, zorder=0, lw=0)
ax.set_xlim(-0.02, 0.62); ax.set_ylim(-0.15, 5.2); ax.set_yticks([0, 2, 4]); ax.set_yticklabels(['0', '100', '10,000'])
fk.chart(ax, grid=None); ax.set_xlabel('Y share of X/Y gametolog reads', fontsize=FB, color=GD); ax.set_ylabel('XIST reads', fontsize=FB, color=GD)
ax.legend(loc='upper right', fontsize=FA, frameon=False, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25)

# d  recurrence on disjoint reads
ax = fig.add_subplot(gs[2, 0]); fk.panel(ax, 'd', 'Calls recur on five million disjoint reads')
f = CF[CF.role == 'flagged']; k = CF[CF.role != 'flagged']; conf = f.grade.str.startswith('confirmed')
fl = lambda v: np.where(v.fillna(0) <= 0, 4e-5, v)
ax.axhspan(0.005, 0.01, color=GF, zorder=0, lw=0); ax.axvspan(0.005, 0.01, color=GF, zorder=0, lw=0)
ax.plot([4e-5, 0.4], [4e-5, 0.4], color=GL, lw=0.6, zorder=1)
ax.scatter(fl(k.first_rate), fl(k.deep_rate), s=12, marker='D', color=GRN, lw=0, zorder=3, label=f'stated same, control ({len(k)})')
ax.scatter(fl(f.first_rate[conf]), fl(f.deep_rate[conf]), s=10, color=VER, lw=0, zorder=4, label=f'flagged, call recurs ({int(conf.sum())})')
ax.scatter(fl(f.first_rate[~conf]), fl(f.deep_rate[~conf]), s=13, facecolor='none', edgecolor=GR, lw=0.8, zorder=4, label=f'flagged, not recurring ({int((~conf).sum())})')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(2.5e-5, 0.4); ax.set_ylim(2.5e-5, 0.4)
for a_ in (ax.xaxis, ax.yaxis):
    a_.set_major_locator(FixedLocator([4e-5, 1e-3, 1e-2, 1e-1])); a_.set_major_formatter(FixedFormatter(['0', '0.1%', '1%', '10%'])); a_.set_minor_locator(NullLocator())
fk.chart(ax, grid=None)
ax.set_xlabel('Rate, first million reads', fontsize=FB, color=GD); ax.set_ylabel('Rate, 5 million disjoint reads', fontsize=FB, color=GD)
ax.legend(loc='upper left', fontsize=FA, frameon=False, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25)

# e  relatives
ax = fig.add_subplot(gs[2, 1]); fk.panel(ax, 'e', 'Same-person calls are not parent and child')
bins = np.linspace(0, 1, 51)
for lab, d, col, y0 in ((f"same-person calls ({ival('both_layers_n') and len(RH[RH.identity == 'same']):,})", RH[RH.identity == 'same'].het_hom, GRN, 1.15),
                        (f"different people ({len(RH[RH.identity != 'same']):,})", RH[RH.identity != 'same'].het_hom, BLU, 0.0)):
    h, _ = np.histogram(d, bins=bins); h = h / h.max() * 0.95
    ax.fill_between(np.repeat(bins, 2)[1:-1], y0, y0 + np.repeat(h, 2), color=col, lw=0, alpha=0.9, step=None)
    ax.text(0.14 if col == GRN else 0.02, y0 + 0.62, lab, fontsize=FA, color=col, ha='left', va='center')
ax.plot([2 / 3, 2 / 3], [-0.05, 2.25], color=GD, lw=0.7, ls=(0, (2, 2)))
ax.text(2 / 3 + 0.02, 2.3, 'parent and\nchild, 2/3', fontsize=FA, color=GD, ha='left', va='bottom', linespacing=1.0)
ax.set_xlim(0, 1); ax.set_ylim(-0.08, 2.75); ax.set_yticks([])
fk.chart(ax, grid=None); ax.spines['left'].set_visible(False)
ax.set_xlabel('Heterozygous sites at which the partner is homozygous', fontsize=FB, color=GD)

# f  informative sites against two published tools
ax = fig.add_subplot(gs[2, 2]); fk.panel(ax, 'f', f"{val('tc_sites_ratio')}× the informative sites of Somalier")
rng = np.random.default_rng(7); TL = ['donorcheck', 'Somalier', 'ntsm']
for y, t in enumerate(TL):
    v = TP[TP.tool == t].shared_sites.dropna().clip(lower=1).values; col = X.e.color('tool', t)
    ax.scatter(v, y + rng.uniform(-0.17, 0.17, len(v)), s=6, color=col, lw=0, alpha=0.6, zorder=3)
    ax.plot([np.median(v)] * 2, [y - 0.3, y + 0.3], color=col, lw=1.8, zorder=4)
    ax.text(np.median(v), y - 0.33, f'median {np.median(v):,.0f}', fontsize=FA, color=GD, ha='center', va='bottom')
ax.axvline(100, color=GR, lw=0.6, ls=(0, (2, 2)), zorder=1)
ax.set_xscale('log'); ax.set_xlim(1.5, 3000); ax.set_ylim(2.45, -0.85)
ax.xaxis.set_major_locator(FixedLocator([10, 100, 1000])); ax.xaxis.set_major_formatter(FixedFormatter(['10', '100', '1,000'])); ax.xaxis.set_minor_locator(NullLocator())
ax.set_yticks(range(3)); ax.set_yticklabels(TL, fontsize=FT)
fk.chart(ax, grid=None)
ax.set_xlabel(f"Informative sites per pair, 1 million reads ({val('tc_pairs')} pairs)", fontsize=FB, color=GD)

saved = fk.save(fig, fk.out(F.ROOT, 'fig2_ruler'), strict=not os.environ.get('FIG_DRAFT')); print(saved.report)
