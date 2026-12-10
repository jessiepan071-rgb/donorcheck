"""Figure 5, v6 (2026-11-16): cell lines, in the paper palette (kit6): what the record names = mauve, what the reads match = lavender,
the mismatch = orange.
a  every matched library (286) against all 40 reference genotypes (pick 5a, AQUA-FAANG Fig. 2a ComplexHeatmap layout: row slices by
   deposited line, no clustering, rasterised): opposite-homozygote rate in one lavender ramp, dark = same person, so each slice's own
   line is the dark diagonal block.
b  the library deposited as MDA-MB-361 against five reference lines of its series (pick 5c, iMKT Fig. 2c clustered square matrix with
   dendrograms): correlation of marker expression, the deposited library outlined in orange.
c  the three other libraries that are not their named line: rate to the named line (mauve) and to the closest of the 40 (lavender)."""
import numpy as np, pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from scipy.cluster.hierarchy import linkage, dendrogram, leaves_list
from kit6 import *

PRETTY = {'MCF7': 'MCF7', 'TF1': 'TF-1', 'MDAMB231': 'MDA-MB-231', 'HEL': 'HEL', 'U266B1': 'U266B1', 'A549': 'A549', 'THP1': 'THP-1', 'SKOV3': 'SK-OV-3',
          'HELA': 'HeLa', 'PANC1': 'PANC-1', 'HT1080': 'HT-1080', 'SKMEL5': 'SK-MEL-5', 'HSC3': 'HSC-3', 'CAL27': 'CAL 27', 'SKNSH': 'SK-N-SH', 'KLE': 'KLE',
          'JURKAT': 'Jurkat', 'KYSE30': 'KYSE-30', 'HL60': 'HL-60', 'MDAMB436': 'MDA-MB-436', 'HEPG2': 'Hep G2', 'K562': 'K-562', 'U2OS': 'U-2 OS',
          'HCC827': 'HCC827', 'BT549': 'BT-549', 'MDAMB453': 'MDA-MB-453', 'HCC1954': 'HCC1954', 'MDAMB361': 'MDA-MB-361', 'SKBR3': 'SK-BR-3',
          'MDAMB468': 'MDA-MB-468', 'NCIH1975': 'NCI-H1975', 'OCIAML2': 'OCI-AML2', 'HS578T': 'Hs 578T', 'BT474': 'BT-474', 'HUH6': 'HuH-6', 'HUH7': 'HuH-7',
          'CALU3': 'Calu-3', 'SUIT2': 'SUIT-2', 'T47D': 'T-47D', 'RD': 'RD'}
pr = lambda x: PRETTY.get(x.split('_')[0], x.split('_')[0])
RAMP = LinearSegmentedColormap.from_list('r', ['#262A6B', '#555BA6', '#9CA2D3', '#D6D9EE', '#F7F7FB'])
CRAMP = LinearSegmentedColormap.from_list('c', ['#F6F6F8', '#D9DBE1', '#AEB2BC', '#7D828E', '#4D525E'])

# ------------------------------------------------------------------ a  286 libraries x 40 references
M = pd.read_csv(D / 'd5a_matrix.csv'); M['named_p'] = M.named.map(pr); M['ref_p'] = M.ref.map(pr)
assert M.gsm.nunique() == 286 and M.groupby('gsm').size().eq(40).all()
first = M.drop_duplicates('gsm'); lib_order = first.named_p.value_counts().index.tolist()
others = sorted(set(M.ref_p) - set(lib_order)); cols = lib_order + others
Wm = M.pivot(index='gsm', columns='ref_p', values='rate')[cols]
nm = first.set_index('gsm').named_p.reindex(Wm.index)
own = pd.Series([Wm.loc[g, nm[g]] for g in Wm.index], index=Wm.index)
order = sorted(Wm.index, key=lambda g: (lib_order.index(nm[g]), own[g]))
Wm = Wm.loc[order]; nm = nm.loc[order]
Lg = np.log10(np.maximum(Wm.values, 1e-4)); vmin, vmax = -4, np.log10(0.05)
fig, W, Hh = panel('f5a')
X0, Y0, XW, YH = 19.0, 7.0, W - 20.0, Hh - 27.0
sizes = nm.value_counts().reindex(lib_order).values; gapr = 0.35; colgap = 1.0
unit_h = (YH - gapr * (len(lib_order) - 1)) / len(nm); unit_w = (XW - colgap) / len(cols)
y = Y0; i = 0
for s_, ln in zip(sizes, lib_order):
    h = s_ * unit_h
    for c0, c1, xoff in [(0, len(lib_order), 0), (len(lib_order), len(cols), colgap)]:
        ax = ax_mm(fig, X0 + c0 * unit_w + xoff, y, (c1 - c0) * unit_w, h)
        ax.imshow(Lg[i:i + s_, c0:c1], aspect='auto', cmap=RAMP, vmin=vmin, vmax=vmax, interpolation='nearest', rasterized=True)
        ax.axis('off')
    if s_ >= 5: fig.text((X0 - 1.0) / W, 1 - (y + h / 2) / Hh, f'{ln} ({s_})', fontsize=5.0, ha='right', va='center')
    y += h + gapr; i += s_
nsmall = int((sizes < 5).sum())
fig.text((X0 - 1.0) / W, 1 - (y - 7) / Hh, f'{nsmall} lines with\nfewer than 5\nlibraries', fontsize=5.0, ha='right', va='center', color=MUT, linespacing=1.0)
for c0, c1, xoff, lab in [(0, len(lib_order), 0, f'the deposited lines ({len(lib_order)})'), (len(lib_order), len(cols), colgap, f'other references ({len(others)})')]:
    fig.text((X0 + (c0 + c1) / 2 * unit_w + xoff) / W, 1 - (Y0 - 2.4) / Hh, lab, fontsize=5.4, ha='center', va='center')
    for k in range(c0, c1):
        hl = cols[k] in ('MDA-MB-361', 'MDA-MB-231')
        fig.text((X0 + (k + 0.5) * unit_w + xoff) / W, 1 - (Y0 + YH + 0.8) / Hh, cols[k] + ('*' if cols[k] == 'MDA-MB-361' else ''), fontsize=5.0, ha='center', va='top', rotation=90, color=ACC_D if hl else INK, fontweight='bold' if hl else 'normal')
fig.text((X0 - 1.0) / W, 1 - (Y0 - 2.4) / Hh, 'library deposited as', fontsize=5.0, ha='right', va='center', color=MUT)
cb = ax_mm(fig, X0, Hh - 3.8, 28, 1.6); cb.imshow(np.linspace(vmin, vmax, 100)[None], aspect='auto', cmap=RAMP, extent=[vmin, vmax, 0, 1]); cb.set_yticks([])
cb.set_xticks([-4, -3, -2, np.log10(0.05)]); cb.set_xticklabels(['<0.01%', '0.1%', '1%', '≥5%']); cb.tick_params(length=1, pad=0.5, labelsize=5.0)
for sp in cb.spines.values(): sp.set_linewidth(0.3)
fig.text(X0 / W, 1 - (Hh - 6.4) / Hh, 'opposite-homozygote rate (log); dark = same person', fontsize=5.0, va='bottom')
fig.text((X0 + 32) / W, 1 - (Hh - 3.0) / Hh, f'{len(nm)} libraries that match their named line\n* MDA-MB-361 reference: closer to every library (median 2.7%)', fontsize=5.0, va='center', linespacing=1.1, color=MUT)
save(fig, 'f5a')

# ------------------------------------------------------------------ b  MDA-MB-361 by expression
E = pd.read_csv(D / 'd5c_expression.csv').set_index('gene')
V = np.log10(E + 1); Cm = np.corrcoef(V.T.values)
labs = ['deposited as\nMDA-MB-361' if 'deposited' in c else c for c in V.columns]
Z = linkage(V.T.values, 'average', metric='correlation'); lv = leaves_list(Z)
fig, W, Hh = panel('f5b')
S0, SW = 12.0, min(W - 32.0, Hh - 15.0)
dt = ax_mm(fig, S0, 1.0, SW, 6.0); dl = ax_mm(fig, S0 - 6.6, 8.0, 6.0, SW)
dn = dendrogram(Z, ax=dt, color_threshold=0, above_threshold_color=INK, no_labels=True); dt.axis('off')
for c_ in dt.collections: c_.set_linewidth(0.5)
for l_ in dt.lines: l_.set_linewidth(0.5)
dendrogram(Z, ax=dl, orientation='left', color_threshold=0, above_threshold_color=INK, no_labels=True); dl.axis('off'); dl.invert_yaxis()
for c_ in dl.collections: c_.set_linewidth(0.5)
ax = ax_mm(fig, S0, 8.0, SW, SW)
ax.imshow(Cm[np.ix_(lv, lv)], cmap=CRAMP, vmin=0, vmax=1, interpolation='nearest')
ax.set_xticks([]); ax.set_yticks(range(len(lv))); ax.set_yticklabels([labs[i] for i in lv], fontsize=5.0, linespacing=0.95); ax.yaxis.tick_right()
for t_ in ax.get_yticklabels():
    if 'MDA-MB-361' in t_.get_text(): t_.set_color(ACC_D); t_.set_fontweight('bold')
ax.tick_params(length=0, pad=1)
for sp in ax.spines.values(): sp.set_visible(False)
dep = [k for k, i in enumerate(lv) if 'deposited' in V.columns[i]][0]
ax.add_patch(Rectangle((-0.5, dep - 0.5), len(lv), 1, fill=False, ec=ACC, lw=1.0)); ax.add_patch(Rectangle((dep - 0.5, -0.5), 1, len(lv), fill=False, ec=ACC, lw=1.0))
for k in range(len(lv)):
    for j in range(len(lv)):
        v = Cm[lv[k], lv[j]]
        ax.text(j, k, f'{v:.2f}', fontsize=5.0, ha='center', va='center', color='white' if v > 0.6 else INK)
cb = ax_mm(fig, S0, 8.0 + SW + 2.2, 24, 1.4); cb.imshow(np.linspace(0, 1, 50)[None], aspect='auto', cmap=CRAMP, extent=[0, 1, 0, 1]); cb.set_yticks([])
cb.set_xticks([0, 0.5, 1]); cb.set_xticklabels(['0', '0.5', '1']); cb.tick_params(labelsize=5.0, length=1, pad=0.5)
for sp in cb.spines.values(): sp.set_linewidth(0.3)
fig.text((S0 + 26) / W, 1 - (8.0 + SW + 2.9) / Hh, f'correlation, {len(V)} marker\ngenes; columns as rows', fontsize=5.0, va='center', linespacing=1.0)
save(fig, 'f5b')

# ------------------------------------------------------------------ c  the three other mislabelled libraries
S = pd.read_csv(D / 'd5_samples.csv'); COCULT = {'GSM3436981', 'GSM3436982', 'GSM3436983'}
OFF = S[S.call.str.startswith('not the named') & ~S.gsm.isin(COCULT)].copy()
assert len(OFF) == int(val('clr_off_n'))
fig, W, Hh = panel('f5c')
ax = ax_mm(fig, 25.0, 7.0, W - 27.0, Hh - 20.0)
OFF['line'] = OFF.ccle_ref.map(pr); OFF['mda'] = OFF.ccle_ref.str.startswith('MDAMB361'); OFF = OFF.sort_values(['mda', 'named_rate'], ascending=[False, True])
ax.axvspan(np.log10(0.0015), np.log10(0.005), color=RDS['faint'], lw=0, zorder=0); ax.axvspan(np.log10(0.005), -2, color=GRF, lw=0, zorder=0)
for y, r in enumerate(OFF.itertuples()):
    xn, xo = np.log10(r.named_rate), np.log10(r.other_rate)
    ax.plot([xo, xn], [y, y], color=ACC, lw=1.4, zorder=1, solid_capstyle='round')
    dy = 0.12 if abs(xn - xo) < 0.08 else 0
    ax.scatter(xn, y - dy, s=22, color=REC['deep'], zorder=3, lw=0.4, edgecolors='white')
    ax.scatter(xo, y + dy, s=22, color=RDS['deep'], zorder=4, lw=0.4, edgecolors='white')
    for xv, v, col in [(xn, r.named_rate, REC['deep']), (xo, r.other_rate, RDS['deep'])]:
        right = xv >= max(xn, xo)
        ax.text(xv + (0.05 if right else -0.05), y - 0.2, f'{100 * v:.1f}%', fontsize=5.0, color=col, va='bottom', ha='left' if right else 'right')
    ax.text(xo, y + 0.2, ('= ' if r.mda else 'closest other: ') + pr(r.other_best), fontsize=5.0, va='top', ha='center',
            color=ACC_D if r.mda else MUT, fontweight='bold' if r.mda else 'normal')
ax.set_xlim(np.log10(0.0015), np.log10(0.25)); ax.set_xticks([np.log10(0.002), np.log10(0.005), -2, np.log10(0.05), -1]); ax.set_xticklabels(['0.2%', '0.5%', '1%', '5%', '10%'])
ax.set_ylim(len(OFF) - 0.4, -0.7); ax.set_yticks(range(len(OFF))); ax.set_yticklabels([f'{r.gse}\ndeposited as {r.line}' + (' (b)' if r.mda else '') for r in OFF.itertuples()], fontsize=5.0, linespacing=1.05)
ax.tick_params(axis='y', length=0)
for sp in ('top', 'right', 'left'): ax.spines[sp].set_visible(False)
ax.set_xlabel('Opposite-homozygote rate (log scale)', labelpad=1.5)
ax.text(np.log10(0.0026), -0.62, 'same\nperson', fontsize=5.0, ha='center', va='top', color=RDS['ink'], linespacing=1.0)
ax.text(np.log10(0.0071), -0.62, 'not\ncalled', fontsize=5.0, ha='center', va='top', color=MUT, linespacing=1.0)
for x_, lab, col in [(0.6, 'to the named line', REC['deep']), (27.0, 'to the closest other of the 40', RDS['deep'])]:
    fig.lines.append(plt.Line2D([(x_ + 0.8) / W], [1 - 2.0 / Hh], transform=fig.transFigure, marker='o', ms=3.0, color=col, lw=0))
    fig.text((x_ + 2.0) / W, 1 - 2.0 / Hh, lab, fontsize=5.0, va='center', color=col)
save(fig, 'f5c')
