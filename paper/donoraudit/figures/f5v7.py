"""Fig. 5 v7 (2026-11-17, drawn in one pass after the user's "一次性全做完"): cell lines.
v6 (5th percentile of the user's liked figures; blind review 6/10: "a too pale, right column sparse").
a  every matched library (286) against all 40 reference genotypes (AQUA-FAANG ComplexHeatmap layout, kept): the ramp now runs to 30%,
   so the different-person background carries visible texture and each slice's own line still reads as the dark block.
b  the library deposited as MDA-MB-361 against five reference lines of its series: correlation of marker expression, clustered.
c  the marker expression behind b, one column per line in b's order, the deposited library outlined: what the correlation is made of.
d  the calibration the calls rest on, at full density: library vs its own named line (286), library vs the 39 other references
   (11,154), reference vs reference (780), on one log axis; the four libraries that are not their named line drawn over it, rate to
   the named line and to the closest other reference.
Type sizes from the finished figure system (kit6: FA 6, FF 5).
Colour stage 2026-11-17: a on kit6's shared rate ramp; b, c on the reads ramp; d ridges own line reads, others g2 / g3, dumbbell record
to reads joined in acc; with FK_OUT set, output in $FK_OUT/panels and $FK_OUT/pilots (kit6)."""
import numpy as np, pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from scipy.cluster.hierarchy import linkage, dendrogram, leaves_list
from scipy.stats import gaussian_kde
from kit6 import *

from layout import audit


def out(fig, name):
    p = PAN7 / f'{name}.svg'; audit.sidecar(fig, p, None); fig.savefig(p, transparent=True, dpi=600)
    fig.savefig(PILOTS / f'{name}_v7.png', dpi=600, facecolor='white'); plt.close(fig); print(name)


PRETTY = {'MCF7': 'MCF7', 'TF1': 'TF-1', 'MDAMB231': 'MDA-MB-231', 'HEL': 'HEL', 'U266B1': 'U266B1', 'A549': 'A549', 'THP1': 'THP-1', 'SKOV3': 'SK-OV-3',
          'HELA': 'HeLa', 'PANC1': 'PANC-1', 'HT1080': 'HT-1080', 'SKMEL5': 'SK-MEL-5', 'HSC3': 'HSC-3', 'CAL27': 'CAL 27', 'SKNSH': 'SK-N-SH', 'KLE': 'KLE',
          'JURKAT': 'Jurkat', 'KYSE30': 'KYSE-30', 'HL60': 'HL-60', 'MDAMB436': 'MDA-MB-436', 'HEPG2': 'Hep G2', 'K562': 'K-562', 'U2OS': 'U-2 OS',
          'HCC827': 'HCC827', 'BT549': 'BT-549', 'MDAMB453': 'MDA-MB-453', 'HCC1954': 'HCC1954', 'MDAMB361': 'MDA-MB-361', 'SKBR3': 'SK-BR-3',
          'MDAMB468': 'MDA-MB-468', 'NCIH1975': 'NCI-H1975', 'OCIAML2': 'OCI-AML2', 'HS578T': 'Hs 578T', 'BT474': 'BT-474', 'HUH6': 'HuH-6', 'HUH7': 'HuH-7',
          'CALU3': 'Calu-3', 'SUIT2': 'SUIT-2', 'T47D': 'T-47D', 'RD': 'RD'}
pr = lambda x: PRETTY.get(x.split('_')[0], x.split('_')[0])
RAMP = RATE_CMAP                                            # the shared opposite-homozygote ramp (kit6), 0.01% -> 30%
CRAMP = READS_CMAP                                          # expression: the reads ramp (kit6)
from shapely.geometry import box as _box
from shapely.ops import unary_union
from matplotlib.patches import Polygon as _Poly


def frame_rc(ax, dep, n_rows, n_cols, row=True, col=True, lw=0.8):
    """One outline round the deposited library's row and/or column (no doubled stroke where they cross)."""
    parts = ([_box(-0.5, dep - 0.5, n_cols - 0.5, dep + 0.5)] if row else []) + ([_box(dep - 0.5, -0.5, dep + 0.5, n_rows - 0.5)] if col else [])
    u = unary_union(parts); ax.add_patch(_Poly(list(u.exterior.coords), closed=True, fill=False, ec=ACC, lw=lw, joinstyle='miter', clip_on=False, zorder=5))

# ================================================================== a  286 libraries x 40 references
M = pd.read_csv(D / 'd5a_matrix.csv'); M['named_p'] = M.named.map(pr); M['ref_p'] = M.ref.map(pr)
assert M.gsm.nunique() == 286 and M.groupby('gsm').size().eq(40).all()
first = M.drop_duplicates('gsm'); lib_order = first.named_p.value_counts().index.tolist()
others = sorted(set(M.ref_p) - set(lib_order)); cols = lib_order + others
Wm = M.pivot(index='gsm', columns='ref_p', values='rate')[cols]
nm = first.set_index('gsm').named_p.reindex(Wm.index)
own = pd.Series([Wm.loc[g, nm[g]] for g in Wm.index], index=Wm.index)
order = sorted(Wm.index, key=lambda g: (lib_order.index(nm[g]), own[g]))
Wm = Wm.loc[order]; nm = nm.loc[order]
vmin, vmax = np.log10(RATE_LO), np.log10(RATE_HI); Lg = np.log10(np.maximum(Wm.values, RATE_LO))
fig, W, Hh = panel('f5a')
X0, Y0, XW, YH = 20.0, 7.0, W - 21.0, Hh - 30.0
sizes = nm.value_counts().reindex(lib_order).values; gapr = 0.35; colgap = 1.0
unit_h = (YH - gapr * (len(lib_order) - 1)) / len(nm); unit_w = (XW - colgap) / len(cols)
y = Y0; i = 0
for s_, ln in zip(sizes, lib_order):
    h = s_ * unit_h
    for c0, c1, xoff in [(0, len(lib_order), 0), (len(lib_order), len(cols), colgap)]:
        ax = ax_mm(fig, X0 + c0 * unit_w + xoff, y, (c1 - c0) * unit_w, h)
        ax.imshow(Lg[i:i + s_, c0:c1], aspect='auto', cmap=RAMP, vmin=vmin, vmax=vmax, interpolation='nearest', rasterized=True)
        ax.axis('off')
    if s_ >= 5: fig.text((X0 - 1.0) / W, 1 - (y + h / 2) / Hh, f'{ln} ({s_})', fontsize=FF, ha='right', va='center')
    y += h + gapr; i += s_
nsmall = int((sizes < 5).sum())
fig.text((X0 - 1.0) / W, 1 - (y - 7) / Hh, f'{nsmall} lines with\nfewer than 5\nlibraries', fontsize=FF, ha='right', va='center', color=MUT, linespacing=1.0)
for c0, c1, xoff, lab in [(0, len(lib_order), 0, f'the deposited lines ({len(lib_order)})'), (len(lib_order), len(cols), colgap, f'other references ({len(others)})')]:
    fig.text((X0 + (c0 + c1) / 2 * unit_w + xoff) / W, 1 - (Y0 - 2.4) / Hh, lab, fontsize=FF, ha='center', va='center')
    for k in range(c0, c1):
        hl = cols[k] in ('MDA-MB-361', 'MDA-MB-231')
        fig.text((X0 + (k + 0.5) * unit_w + xoff) / W, 1 - (Y0 + YH + 0.8) / Hh, cols[k] + ('*' if cols[k] == 'MDA-MB-361' else ''), fontsize=FF, ha='center', va='top',
                 rotation=90, color=ACC_D if hl else INK, fontweight='bold' if hl else 'normal')
fig.text((X0 - 1.0) / W, 1 - (Y0 - 2.4) / Hh, 'library deposited as', fontsize=FF, ha='right', va='center', color=MUT)
cb = ax_mm(fig, X0, Hh - 4.6, 26, 1.6); cb.imshow(np.linspace(vmin, vmax, 100)[None], aspect='auto', cmap=RAMP, extent=[vmin, vmax, 0, 1]); cb.set_yticks([])
cb.set_xticks([-4, -3, -2, -1]); cb.set_xticklabels(['<0.01%', '0.1%', '1%', '10%']); cb.tick_params(length=1, pad=0.5, labelsize=FF)
for sp in cb.spines.values(): sp.set_linewidth(0.3)
fig.text(X0 / W, 1 - (Hh - 6.6) / Hh, 'opposite-homozygote rate (log); dark = same person', fontsize=FF, va='bottom')   # clear of the rotated names
fig.text((X0 + 29) / W, 1 - (Hh - 2.9) / Hh, f'{len(nm)} libraries that match their named line\n* MDA-MB-361 reference: median 2.7% to every library', fontsize=FF, va='center', linespacing=1.1, color=MUT)
out(fig, 'f5a')

# ================================================================== b  MDA-MB-361 by expression (clustered correlation)
E = pd.read_csv(D / 'd5c_expression.csv').set_index('gene')
V = np.log10(E + 1); Cm = np.corrcoef(V.T.values)
labs = ['as MDA-MB-361' if 'deposited' in c else c for c in V.columns]
Z = linkage(V.T.values, 'average', metric='correlation'); lv = leaves_list(Z)
fig, W, Hh = panel('f5b')
S0 = 8.0; SW = min(W - S0 - 22.0, Hh - 9.0)
dt = ax_mm(fig, S0, 0.6, SW, 5.6); dl = ax_mm(fig, S0 - 6.6, 6.8, 6.0, SW)
dendrogram(Z, ax=dt, color_threshold=0, above_threshold_color=INK, no_labels=True); dt.axis('off')
for l_ in dt.collections: l_.set_linewidth(0.5)
dendrogram(Z, ax=dl, orientation='left', color_threshold=0, above_threshold_color=INK, no_labels=True); dl.axis('off'); dl.invert_yaxis()
for l_ in dl.collections: l_.set_linewidth(0.5)
ax = ax_mm(fig, S0, 6.8, SW, SW)
ax.imshow(Cm[np.ix_(lv, lv)], cmap=CRAMP, vmin=0, vmax=1, interpolation='nearest')
ax.set_xticks([]); ax.set_yticks(range(len(lv))); ax.set_yticklabels([labs[i] for i in lv], fontsize=FF); ax.yaxis.tick_right()
for t_ in ax.get_yticklabels():
    if 'MDA-MB-361' in t_.get_text(): t_.set_color(ACC_D); t_.set_fontweight('bold')
ax.tick_params(length=0, pad=1)
for sp in ax.spines.values(): sp.set_visible(False)
dep = [k for k, i in enumerate(lv) if 'deposited' in V.columns[i]][0]
frame_rc(ax, dep, len(lv), len(lv))
for k in range(len(lv)):
    for j in range(len(lv)):
        v = Cm[lv[k], lv[j]]; ax.text(j, k, f'{v:.2f}', fontsize=FF - 0.6, ha='center', va='center', color=onfill(CRAMP(v)))
fig.text((S0 + SW + 1.4) / W, 1 - 0.5 / Hh, f'correlation, {len(V)} genes', fontsize=FF, va='top', color=MUT)
kb = ax_mm(fig, S0 + SW + 1.6, 2.7, 13.0, 1.1); kb.imshow(np.linspace(0, 1, 50)[None], aspect='auto', cmap=CRAMP, extent=[0, 1, 0, 1]); kb.set_yticks([])
kb.set_xticks([0, 0.5, 1]); kb.set_xticklabels(['0', '0.5', '1']); kb.tick_params(length=1, pad=0.5, labelsize=FF)
for sp in kb.spines.values(): sp.set_linewidth(0.3)
out(fig, 'f5b')

# ================================================================== c  the marker genes behind b, columns in b's order
fig, W, Hh = panel('f5c')
G = V.iloc[:, lv]; Gs = G.div(G.max(axis=1).replace(0, 1), axis=0)          # each gene scaled to its highest line
gord = Gs.iloc[:, dep].sort_values(ascending=False).index                  # genes ordered by the deposited library
Gs = Gs.loc[gord]
cw = SW / len(lv); rh = (Hh - 2.4) / len(Gs)
ax = ax_mm(fig, S0, 0.4, SW, rh * len(Gs))
ax.imshow(Gs.values, cmap=CRAMP, vmin=0, vmax=1, aspect='auto', interpolation='nearest')
ax.set_xticks([]); ax.set_yticks(range(len(Gs))); ax.set_yticklabels(list(Gs.index), fontsize=FF, fontstyle='italic'); ax.yaxis.tick_right()
ax.tick_params(length=0, pad=1)
for sp in ax.spines.values(): sp.set_visible(False)
frame_rc(ax, dep, len(Gs), len(lv), row=False)
for x_ in range(1, len(lv)): ax.axvline(x_ - 0.5, color='white', lw=0.5)
fig.text((S0 + SW + 11.6) / W, 1 - (0.6) / Hh, 'columns\nas in b', fontsize=FF, ha='left', va='top', color=MUT, linespacing=1.0)
fig.text((S0 + SW + 11.6) / W, 1 - 4.6 / Hh, 'each gene\nscaled to its\nhighest line', fontsize=FF, ha='left', va='top', linespacing=1.0, color=MUT)
kc = ax_mm(fig, S0 + SW + 11.8, 10.6, 10.0, 1.1); kc.imshow(np.linspace(0, 1, 50)[None], aspect='auto', cmap=CRAMP, extent=[0, 1, 0, 1]); kc.set_yticks([])
kc.set_xticks([0, 1]); kc.set_xticklabels(['0', 'max']); kc.tick_params(length=1, pad=0.5, labelsize=FF)
for sp in kc.spines.values(): sp.set_linewidth(0.3)
out(fig, 'f5c')

# ================================================================== d  calibration at full density + the four libraries
S = pd.read_csv(D / 'd5_samples.csv'); COCULT = {'GSM3436981', 'GSM3436982', 'GSM3436983'}
OFF = S[S.call.str.startswith('not the named') & ~S.gsm.isin(COCULT)].copy()
assert len(OFF) == int(val('clr_off_n'))
REF = pd.read_csv(D / 'd5_ccle_pairs.csv').rate.values; OTH = pd.read_csv(D / 'd5a_matrix_other.csv').rate.values; OWN = own.values
fig, W, Hh = panel('f5d')
FLOOR = 0.0003; lx = lambda v: np.log10(np.maximum(v, FLOOR))
ax = ax_mm(fig, 22.0, 6.0, W - 23.0, Hh - 15.0)
XL = (np.log10(FLOOR) - 0.05, np.log10(0.3))
xs = np.linspace(*XL, 300)
DIST = [('library vs its own line (286)', OWN, READS, 0), ('library vs other references (11,154)', OTH, G2, 1), ('reference vs reference (780)', REF, G3, 2)]
for lab, v, col, k in DIST:
    kd = gaussian_kde(lx(v), bw_method=0.25)(xs); kd = kd / kd.max() * 0.85
    ax.fill_between(xs, k, k - kd, where=kd > 0.02, color=col, alpha=0.85 if k == 0 else 0.7, lw=0, zorder=2)   # no baseline under the labels
    ax.plot(np.where(kd > 0.02, xs, np.nan), k - kd, color=col, lw=0.5, zorder=3)          # outline only where the ridge is: no line under labels
    if k == 0: ax.text(XL[1] - 0.02, k - 0.14, lab, fontsize=FF, ha='right', va='bottom', color=ctext(READS))
    else: ax.text(np.log10(0.015), k - 0.1, lab.replace(' (', '\n('), fontsize=FF, ha='right', va='bottom', color='#3A3A3A', linespacing=1.0)
YB = 3.0 + len(OFF) * 0.62 - 0.1
OFF['line'] = OFF.ccle_ref.map(pr); OFF['mda'] = OFF.ccle_ref.str.startswith('MDAMB361'); OFF = OFF.sort_values(['mda', 'named_rate'], ascending=[False, True])
for j, r in enumerate(OFF.itertuples()):
    yy = 3.0 + j * 0.62
    xn, xo = lx(r.named_rate), lx(r.other_rate)
    ax.plot([xo, xn], [yy, yy], color=ACC, lw=1.6, zorder=4, solid_capstyle='round')
    ax.scatter(xn, yy, s=16, color=REC['deep'], zorder=5, lw=0.4, edgecolors='white')
    ax.scatter(xo, yy, s=16, color=READS, zorder=6, lw=0.4, edgecolors='white')
    fig.text((22.0 - 1.0) / W, 1 - (6.0 + (Hh - 15.0) * (yy + 0.95) / (YB + 0.95)) / Hh, f'as {r.line}', fontsize=FF, ha='right', va='center',
             color=ACC_D, fontweight='bold' if r.mda else 'normal')   # all four in the contradiction colour
    if r.mda: ax.text(xo - 0.09, yy, 'MDA-MB-231', fontsize=FF, ha='right', va='center', color=ctext(READS), fontweight='bold')   # the closest reference is the match
ax.add_patch(Rectangle((XL[0], -0.95), np.log10(0.005) - XL[0], 2.95 + 0.95 - 0.7, fc=READS_ZONE, lw=0, zorder=0))   # tint behind the ridges only: no label on it
ax.plot([np.log10(0.005)] * 2, [2.25, 3.0 + len(OFF) * 0.62 - 0.1], color=GRY, lw=0.5, ls=(0, (2, 1.5)), zorder=1)   # the zone's edge (0.5%) carried down through the four rows, as the 4a threshold lines
ax.set_xlim(*XL); ax.set_ylim(3.0 + len(OFF) * 0.62 - 0.1, -0.95)
ax.set_xticks([np.log10(FLOOR), -3, -2, -1]); ax.set_xticklabels(['≤0.03%', '0.1%', '1%', '10%']); ax.set_yticks([])
for sp in ('top', 'right', 'left'): ax.spines[sp].set_visible(False)
ax.set_xlabel('Opposite-homozygote rate (log)', labelpad=1.5)
ax.text((XL[0] + np.log10(0.005)) / 2, -1.0, 'same person', fontsize=FF, ha='center', va='bottom', color=ctext(READS), clip_on=False)   # header above its zone
for x_, lab, col in [(0.6, 'to the named line', REC['deep']), (26.0, 'to the closest other reference', READS)]:
    fig.lines.append(plt.Line2D([(x_ + 0.8) / W], [1 - 1.8 / Hh], transform=fig.transFigure, marker='o', ms=2.8, color=col, lw=0))
    fig.text((x_ + 2.0) / W, 1 - 1.8 / Hh, lab, fontsize=FF, va='center', color=ctext(col))
fig.text(0.6 / W, 1 - (6.0 + (Hh - 15.0) * (3.0 - 0.75 + 0.95) / (YB + 0.95)) / Hh, 'not their line:', fontsize=FF, va='center', color=MUT)
out(fig, 'f5d')
