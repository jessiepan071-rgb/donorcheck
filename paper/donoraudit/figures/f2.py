"""Figure 2, v6 (2026-11-16): the ruler, in the paper palette (kit6). Reads concepts in lavender: same person = ink, different people =
mid lavender; not called = grey; contradiction = orange.
a  joint density of all 1.39 million library pairs (pick 2a, HGT Fig. 2e joint grid): opposite-homozygote rate x shared panel sites;
   cells coloured by the call they fall in (same person ink ramp, not called grey ramp, different people lavender ramp) with log10
   pairs per bin as depth; top marginal = pairs per rate bin by call, class labels above it; right marginal = shared sites.
b  nuclear call x mitochondrial call as a 2 x 2 agreement matrix (pick 2b reframed after review: the off-diagonal counts are the point).
c  sex read from the same reads, faceted by the stated sex (pick 2c, gastrulation Fig. 4e: density over the grey population).
d  het-hom discordance of same-person calls and of different people as filled tracks, the band a parent and child would occupy (2d).
e  first million reads vs five million disjoint reads for every flagged pair and the controls, identity line, marginals (2e).
f  informative sites per pair: three tools x three read depths, every pair as a dot with the median (2f; dots after review, n = 39).
Round 2 after two blind reviews (figures/v6/reviews/fig2_round1.md).
Colour stage 2026-11-17: every data colour from the kit6 roles (palettes8.json): same person = reads, different people = reads_diff,
not called = nc, contradiction = acc; context (2a all-pair marginal, 2c other sex, 2e marginals) in warm greys."""
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde, pearsonr
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import matplotlib.text as mtext
from kit6 import *

SAME, DIFF = READS, READS_DIFF                              # NC (not called) comes from kit6
BOT = 9.0                                                   # bottom row: axes end this far above the panel bottom (d, e, f share it)


def ramp(c1, dark=None):
    """near white -> c1 (-> c1 darkened, for a light role such as nc, so the class keeps its depth)."""
    return LinearSegmentedColormap.from_list('r', [NEAR_WHITE, c1] + ([mix(c1, INK, dark)] if dark else []))


def frame(ax, lw=0.45):
    for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(lw); sp.set_color('#3A3A3A')


# ------------------------------------------------------------------ a  every pair
rr = np.load(D / 'd2a_rate.npy').astype(float); nn = np.load(D / 'd2a_sites.npy').astype(float)
assert len(rr) == int(val('pairs_resolved').replace(',', ''))
lo = 1e-4
xe = np.concatenate([[-1, lo / 2], np.logspace(np.log10(lo), np.log10(0.36), 64)])
ye = np.logspace(np.log10(300), np.log10(nn.max() * 1.01), 50)
H, _, _ = np.histogram2d(np.clip(rr, 0, 0.359), nn, bins=[xe, ye])
xi = lambda v: np.interp(np.log10(v), np.log10(xe[2:]), np.arange(2, len(xe)))
yi = lambda v: np.interp(np.log10(v), np.log10(ye), np.arange(len(ye)))
xr_ = np.r_[0, xe[2:]][:H.shape[0]]
cls = np.where(xr_ < 0.005, 0, np.where(xr_ < 0.01, 1, 2))
vmax = np.log10(H.max())
CM = [ramp(SAME), ramp(NC, dark=0.45), ramp(DIFF)]   # v8: the different-people ramp stops at reads_diff, apart from the same-person ramp
img = np.ones((H.shape[1], H.shape[0], 3))
for i in range(H.shape[0]):
    for j in range(H.shape[1]):
        if H[i, j] > 0: img[j, i] = CM[cls[i]](0.18 + 0.82 * np.log10(H[i, j]) / vmax)[:3]
fig, W, Hh = panel('f2a')
MX, MY, MW, MH = 12.0, 14.0, 84.0, Hh - 27.5
ax = ax_mm(fig, MX, MY, MW, MH); top = ax_mm(fig, MX, 5.6, MW, MY - 6.4); rgt = ax_mm(fig, MX + MW + 1.0, MY, W - MX - MW - 1.6, MH)
ax.imshow(img, origin='lower', extent=(0, len(xe) - 1, 0, len(ye) - 1), aspect='auto', interpolation='nearest')
x5, x10 = xi(0.005), xi(0.01)
for x in (x5, x10): ax.axvline(x, color='#3A3A3A', lw=0.5, ls=(0, (2, 1.4)))
ax.axvline(1, color='white', lw=1.4)
xt = [(0.5, '0'), (xi(1e-3), '0.1%'), (x5, '0.5%'), (x10, '1%'), (xi(0.1), '10%')]
ax.set_xticks([a for a, _ in xt]); ax.set_xticklabels([b for _, b in xt])
ax.set_yticks([yi(v) for v in (300, 1000, 3000)]); ax.set_yticklabels(['300', '1,000', '3,000'])
ax.set_xlim(0, len(xe) - 1); ax.set_ylim(0, len(ye) - 1); frame(ax); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)   # open L-axes
for dx in (0.12, 0.52):                                     # axis break right of the 0 column (as in Fig. 4a)
    ax.plot([1 + dx - 0.35, 1 + dx + 0.35], [-0.9, 0.9], color='#3A3A3A', lw=0.5, clip_on=False, zorder=6)
ax.set_xlabel('Opposite-homozygote rate among the shared sites', labelpad=1.5); ax.set_ylabel('Panel sites shared by the two libraries')
nS = int((rr < 0.005).sum()); nD = int((rr >= 0.01).sum()); nM = len(rr) - nS - nD
hx = H.sum(1); cx = np.arange(len(hx)) + 0.5
top.bar(cx, np.log10(np.maximum(hx, 1)), width=0.9, color=[[SAME, NC, DIFF][c] for c in cls], lw=0)
top.set_xlim(0, len(xe) - 1); top.set_ylim(0, 6.0); top.axis('off')
for x, lab, col, ha in [(x5 / 2, f'same-person range\n{nS:,}', ctext(SAME), 'center'), ((x5 + x10) / 2, f'no-call range\n{nM:,}', ctext(NC), 'center'), ((x10 + len(xe) - 1) / 2, f'different-people range\n{nD:,}', ctext(DIFF), 'center')]:
    fig.text((MX + MW * x / (len(xe) - 1)) / W, 1 - 2.5 / Hh, lab, fontsize=5.6, ha=ha, va='center', color=col, fontweight='bold', linespacing=1.0)   # each over its own zone
hy = H.sum(0)
rgt.barh(np.arange(len(hy)) + 0.5, hy / hy.max(), height=0.9, color=G3, lw=0); rgt.set_ylim(0, len(ye) - 1); rgt.set_xlim(0, 1.05); rgt.axis('off')   # all pairs, every class: neutral warm grey
for i_, (cm_, lab_) in enumerate([(CM[0], 'same person'), (CM[1], 'not called'), (CM[2], 'different people')]):
    ck = ax_mm(fig, MX + i_ * 21.0, Hh - 4.4, 17.0, 1.4)
    ck.imshow(np.linspace(0.18, 1, 100)[None], aspect='auto', cmap=cm_, extent=[0, vmax, 0, 1], vmin=0, vmax=1); ck.set_yticks([])
    tv = [0, 2, 4] if vmax > 4 else [0, 2]
    ck.set_xticks(tv); ck.set_xticklabels([f'{10 ** v:,.0f}' for v in tv]); ck.tick_params(length=1, pad=0.5, labelsize=5.0)
    for sp in ck.spines.values(): sp.set_linewidth(0.3)
    fig.text((MX + i_ * 21.0) / W, 1 - (Hh - 5.2) / Hh, lab_, fontsize=5.0, va='bottom', color=MUT)
fig.text((MX + 64.0) / W, 1 - (Hh - 3.7) / Hh, 'pairs per bin;\nwhite: none', fontsize=5.0, va='center', color=MUT, linespacing=1.05)
top.text(len(xe) - 1, 6.0, 'pairs (log)', fontsize=5.0, ha='right', va='top', color=MUT)
save(fig, 'f2a')

# ------------------------------------------------------------------ b  nuclear x mitochondrial agreement matrix
L = pd.read_csv(D / 'd2b_layers.csv'); tab = {(r.nuclear, r.mt): r.pairs for r in L.itertuples()}
fig, W, Hh = panel('f2b'); ax = canvas(fig, W, Hh)
CX, CYb, cw, ch = 17.5, 5.6, 11.5, (Hh - 6.4) / 2
BCOL = {('same', 'same'): READS, ('different', 'different'): READS_DIFF, ('same', 'different'): READS_LIGHT, ('different', 'same'): READS_LIGHT}   # by class, not by count
for k, nu in enumerate(['same', 'different']):
    ax.text(CX - 1.0, CYb + (k + 0.5) * ch, f'nuclear: {nu}', fontsize=5.2, ha='right', va='center', color=INK)
    for c, mt in enumerate(['same', 'different']):
        v = tab.get((nu, mt), 0); fc = BCOL[(nu, mt)]
        ax.add_patch(Rectangle((CX + c * cw, CYb + k * ch), cw, ch, fc=fc, ec='white', lw=0.6))
        ax.text(CX + c * cw + cw / 2, CYb + k * ch + ch / 2, f'{v:,}', fontsize=5.4, ha='center', va='center', color=onfill(fc))
for c, mt in enumerate(['same', 'different']):
    ax.text(CX + c * cw + cw / 2, CYb - 0.5, f'mtDNA\n{mt}', fontsize=5.0, ha='center', va='bottom', color=INK, linespacing=1.15)
ax.plot([CX + 2 * cw + 0.3, CX + 2 * cw + 1.8], [CYb + 0.5 * ch, CYb + 0.5 * ch], color=FRM, lw=0.35)
ax.text(CX + 2 * cw + 2.2, CYb + 0.5 * ch, 'no same-person call\nwith another mtDNA', fontsize=5.0, va='center', color=MUT, linespacing=1.2)
ax.plot([CX + 2 * cw + 0.3, CX + 2 * cw + 1.8], [CYb + 1.5 * ch, CYb + 1.5 * ch], color=FRM, lw=0.35)
ax.text(CX + 2 * cw + 2.2, CYb + 1.5 * ch, f"{tab.get(('different', 'same'), 0)} different people\nshare an mtDNA", fontsize=5.0, va='center', color=MUT, linespacing=1.2)
save(fig, 'f2b')

# ------------------------------------------------------------------ c  sex from the same reads
X = pd.read_csv(D / 'd2c_sex.csv'); X['xi'] = np.log10(X.xist + 1)
fig, W, Hh = panel('f2c')
wp = (W - 13.5) / 2
CRAMP = cmap_part(READS_CMAP, 0.15, 1.0)                    # density of the stated sex: the reads ramp (its near-white end left out)
OTHER = G4                                                  # the other sex: one warm grey for dots and key
XL = (-0.07, 0.92)
for k, (sx, lab) in enumerate([('F', 'stated female'), ('M', 'stated male')]):
    ax = ax_mm(fig, 10.5 + k * (wp + 2.0), 1.2, wp, Hh - 14.1)
    o = X[X.claim_sex != sx]; ax.scatter(o.y_frac, o.xi, s=2.2, color=OTHER, lw=0, rasterized=True, zorder=1)
    d = X[X.claim_sex == sx]
    kde = gaussian_kde(np.vstack([d.y_frac, d.xi]), bw_method=0.25)
    gx, gy = np.meshgrid(np.linspace(XL[0] - 0.1, XL[1] + 0.2, 200), np.linspace(-0.4, 5.0, 160)); gz = kde(np.vstack([gx.ravel(), gy.ravel()])).reshape(gx.shape)
    gz[(gy < -0.08) | (gx < -0.015)] = 0
    lv = np.quantile(gz[gz > gz.max() * 0.02], np.linspace(0.1, 0.98, 7))
    cf_ = ax.contourf(gx, gy, gz, levels=np.r_[lv, gz.max()], cmap=CRAMP, alpha=1.0, zorder=2)
    cl_ = ax.contour(gx, gy, gz, levels=lv, colors=READS, linewidths=0.45, alpha=0.95, zorder=3)
    for cs_ in (cf_, cl_): cs_.set_clip_path(Rectangle((0, 0), 2.0, 10.0, transform=ax.transData))   # v8: densities end flat at zero on both axes
    c = d[d.contradicted]; ax.scatter(c.y_frac, c.xi, s=10, facecolor='white', edgecolor=ACC, lw=0.7, zorder=6)   # on top, white-filled so overlaps stay countable
    ax.text(0.97, 0.98, f'{lab} ({len(d)})', transform=ax.transAxes, ha='right', va='top', fontsize=5.6, color=INK)
    ax.text(0.97, 0.90, f'{len(c)} contradicted', transform=ax.transAxes, ha='right', va='top', fontsize=5.2, color=ACC_D)
    ax.set_xlim(*XL); ax.set_ylim(-0.45, 4.3); ax.set_xticks([0, 0.3, 0.6]); ax.set_xticklabels(['0', '0.3', '0.6'])
    ax.set_yticks([0, 1, 2, 3, 4]); ax.set_yticklabels(['0', '10', '100', '1k', '10k'] if k == 0 else [])
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    for sp in ('left', 'bottom'): ax.spines[sp].set_linewidth(0.45)
    if k == 0: ax.set_ylabel('XIST reads', labelpad=1)
fig.text((10.5 + wp + 1.0) / W, 1 - (Hh - 7.0) / Hh, 'Y share of X/Y gametolog reads', ha='center', va='center', fontsize=FA)
kx, ky = 8.5, Hh - 2.2
fig.patches.append(Rectangle((kx / W, 1 - (ky + 0.8) / Hh), 2.4 / W, 1.6 / Hh, transform=fig.transFigure, fc=CRAMP(0.5), ec='none'))
fig.text((kx + 3.0) / W, 1 - ky / Hh, 'libraries of that stated sex', fontsize=5.0, va='center')
fig.lines.append(plt.Line2D([(kx + 28.6) / W], [1 - ky / Hh], transform=fig.transFigure, marker='o', ms=1.6, color=OTHER, lw=0))
fig.text((kx + 30.0) / W, 1 - ky / Hh, 'the other sex', fontsize=5.0, va='center')
fig.lines.append(plt.Line2D([(kx + 43.6) / W], [1 - ky / Hh], transform=fig.transFigure, marker='o', ms=3.0, mfc='none', mec=ACC, mew=0.7, lw=0))
fig.text((kx + 45.0) / W, 1 - ky / Hh, 'contradicted', fontsize=5.0, va='center', color=ACC_D)
save(fig, 'f2c')

# ------------------------------------------------------------------ d  not parent and child
R = pd.read_csv(D / 'd2d_relatives.csv')
fig, W, Hh = panel('f2d')
bins = np.linspace(0, 1, 101); xc_ = (bins[:-1] + bins[1:]) / 2
avail = Hh - BOT - 2.0 - 1.6; th1, th2 = avail * 0.4, avail * 0.6
for k, (sel, col, lab) in enumerate([(R.identity == 'same', SAME, 'same-person calls'), (R.identity == 'different', DIFF, 'different people')]):
    y0_ = 2.0 if k == 0 else 2.0 + th1 + 1.6; th = th1 if k == 0 else th2
    ax = ax_mm(fig, 9.0, y0_, W - 11.5, th)
    d = R[sel].het_hom.dropna(); h, _ = np.histogram(d, bins=bins); h = h / h.sum() * 100
    ax.axvspan(0.6, 0.73, color=tint(G4, 0.5), lw=0, zorder=0)
    ax.bar(xc_, h, width=bins[1] - bins[0], color=col, alpha=0.9, lw=0, zorder=2)
    ym = 100 if k == 0 else 5 * np.ceil(h.max() / 5); ax.set_xlim(0, 1); ax.set_ylim(0, ym); ax.set_yticks([0, ym / 2, ym]); ax.set_yticklabels(['0', f'{ym / 2:.0f}', f'{ym:.0f}'])
    ax.text(0.08 if k == 0 else 0.03, 0.92, f'{lab}\n({len(d):,} pairs with het sites)', transform=ax.transAxes, ha='left', va='top', fontsize=5.2, color=ctext(col), linespacing=1.05)
    for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(0.45)
    if k == 0:
        ax.tick_params(labelbottom=False)
        ax.text(0.665, ym * 1.02, 'parent and child', fontsize=5.0, ha='center', va='bottom', color=ctext(G4))
    else: ax.set_xlabel('Share of het sites with a homozygous partner', labelpad=1.5)
fig.text(1.2 / W, 1 - (2.0 + avail / 2) / Hh, '% of pairs', rotation=90, va='center', ha='left', fontsize=5.6)
save(fig, 'f2d')

# ------------------------------------------------------------------ e  recurrence on disjoint reads
E = pd.read_csv(D / 'd2e_recurrence.csv')
fl = lambda v: np.log10(np.where(v.fillna(0) <= 0, 4e-5, v))
E['x'] = fl(E.first_rate); E['y'] = fl(E.deep_rate)
fig, W, Hh = panel('f2e')
r_ = 4.0; S_ = (W - 10.5) * r_ / (r_ + 1); AH = (Hh - BOT - 7.0) / 1.25; mh = AH / r_
ax = ax_mm(fig, 9.0, Hh - BOT - AH, S_, AH)
mx = ax_mm(fig, 9.0, Hh - BOT - AH - mh, S_, mh); my = ax_mm(fig, 9.0 + S_, Hh - BOT - AH, (W - 10.5) - S_, AH)
f = E[E.group == 'flagged, call recurs']; nr = E[E.group == 'flagged, not recurring']; ct = E[E.group == 'stated same, control']
ax.axhspan(np.log10(0.005), np.log10(0.01), color=PAL.tint(NC, 0.5), zorder=0, lw=0); ax.axvspan(np.log10(0.005), np.log10(0.01), color=PAL.tint(NC, 0.5), zorder=0, lw=0)
ax.plot([-3.7, -0.3], [-3.7, -0.3], color=GRY, lw=0.5, ls=(0, (2, 1.5)), zorder=1)
ax.scatter(f.x, f.y, s=6, color=ACC, alpha=0.75, lw=0, zorder=3)
ax.scatter(nr.x, nr.y, s=8, facecolor='white', edgecolor=ACC_D, lw=0.6, zorder=4)
ax.scatter(ct.x, ct.y, s=7, marker='D', color=READS, lw=0, zorder=5)
c0 = int(((ct.x < -4.3) & (ct.y < -4.3)).sum())
ann_ = ax.annotate(f'{c0} controls at 0', xy=(-4.38, -4.38), xytext=(-3.3, -4.05), fontsize=5.0, va='center', ha='left', color=ctext(READS), arrowprops=dict(arrowstyle='-', color=READS, lw=0.4, shrinkA=0, shrinkB=1.5))
fig.canvas.draw(); tb_ = mtext.Text.get_window_extent(ann_, fig.canvas.get_renderer()); pd_ = fig.dpi * 0.45 / 25.4   # colour stage: the solid nc band
(kx0, ky0), (kx1, ky1) = ax.transData.inverted().transform([(tb_.x0 - pd_, tb_.y0 - pd_), (tb_.x1 + pd_, tb_.y1 + pd_)])   # breaks under this label (white,
ax.add_patch(Rectangle((kx0, ky0), kx1 - kx0, ky1 - ky0, fc='white', ec='none', zorder=0.5))                                # under every mark), as 1a's frames do
ok = f[(f.first_rate > 0) & (f.deep_rate > 0)]; r_v = pearsonr(ok.x, ok.y)[0]
ax.text(0.04, 0.96, f'r = {r_v:.2f}, {len(ok)} pairs\nwith both rates > 0', transform=ax.transAxes, va='top', fontsize=5.0, color=INK, linespacing=1.05)
tk = [np.log10(4e-5), -3, -2, -1]; tl = ['0', '0.1%', '1%', '10%']
ax.set_xticks(tk); ax.set_xticklabels(tl); ax.set_yticks(tk); ax.set_yticklabels(tl)
ax.set_xlim(-4.6, -0.3); ax.set_ylim(-4.6, -0.3); ax.set_xlabel('Rate, first million reads', labelpad=1.5); ax.set_ylabel('Rate, 5 million disjoint reads', labelpad=1)
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
bb = np.linspace(-4.6, -0.3, 56)
mx.hist(E.x, bins=bb, color=G3, edgecolor='white', lw=0.15, density=True); my.hist(E.y, bins=bb, color=G3, edgecolor='white', lw=0.15, orientation='horizontal', density=True)   # all pairs: context (g4 would sit on the nc band)
gg = np.linspace(-4.6, -0.3, 200)
gg = np.linspace(-3.6, -0.3, 160)
for v_, a_, hor in ((E.x, mx, False), (E.y, my, True)):
    v_ = v_[v_ > -4.3]; kd = gaussian_kde(v_, bw_method=0.18)(gg) * (len(v_) / len(E))
    (a_.plot(kd, gg, color=G2, lw=0.6) if hor else a_.plot(gg, kd, color=G2, lw=0.6))
mx.set_xlim(ax.get_xlim()); my.set_ylim(ax.get_ylim()); mx.axis('off'); my.axis('off')
for k, (lab, kw) in enumerate([(f'flagged, call recurs ({len(f)})', dict(marker='o', ms=2.6, color=ACC, alpha=0.75, lw=0)),
                               (f'not recurring ({len(nr)})', dict(marker='o', ms=2.8, mfc='white', mec=ACC_D, mew=0.6, lw=0)),
                               (f'controls ({len(ct)})', dict(marker='D', ms=2.2, color=READS, lw=0))]):
    xx = [0.6, 27.5, 0.6][k]; yy = 1.6 + (2.6 if k == 2 else 0)
    fig.lines.append(plt.Line2D([(xx + 0.8) / W], [1 - yy / Hh], transform=fig.transFigure, **kw))
    fig.text((xx + 2.0) / W, 1 - yy / Hh, lab, fontsize=5.0, va='center')
fig.patches.append(Rectangle(((27.5 + 0.2) / W, 1 - 4.9 / Hh), 1.6 / W, 1.4 / Hh, transform=fig.transFigure, fc=PAL.tint(NC, 0.5), ec='none', lw=0.3))   # the band's own colour
fig.text((27.5 + 2.4) / W, 1 - 4.2 / Hh, 'not called', fontsize=5.0, va='center', color=ctext(NC))
save(fig, 'f2e')

# ------------------------------------------------------------------ f  three tools, three depths
TL = pd.read_csv(D / 'd2f_tools.csv')
fig, W, Hh = panel('f2f')
TOOLS = ['donorcheck', 'ntsm', 'Somalier']; TOOLC = {'donorcheck': READS, 'ntsm': G2, 'Somalier': G2}
DEP = [(250000, '0.25 M\nreads'), (500000, '0.5 M\nreads'), (1000000, '1 M\nreads')]
AT = 6.0; rh_ = (Hh - BOT - AT) / 3
rng = np.random.default_rng(3)
for r, (dp, dl) in enumerate(DEP):
    ax = ax_mm(fig, 16.0, AT + r * rh_, W - 17.0, rh_ - 2.2)
    for c, t in enumerate(TOOLS):
        d = TL[(TL.tool == t) & (TL.depth == dp)]; v = np.log10(d.shared_sites.clip(lower=1))
        ax.scatter(c + rng.uniform(-0.22, 0.22, len(v)), v, s=2.6, color=TOOLC[t], lw=0, alpha=0.9, zorder=2)
        med = np.median(d.shared_sites); ax.plot([c - 0.3, c + 0.3], [np.log10(med)] * 2, color=INK, lw=0.8, zorder=3)
        ax.text(c + 0.34, np.log10(med), f'{med:.0f}', fontsize=5.0, va='center', ha='left', color=INK)
        _w = int((d.called & ~d.agree).sum()); _s = d[d.truth == 'same']
        _lab = 'no calls' if not d.called.any() else (f'{d.agree.mean() * 100:.0f}%, {_w} wrong' if t == 'donorcheck' else f'{d.agree.mean() * 100:.0f}%, {int(_s.agree.sum())}/{len(_s)} same')
        ax.text(c, -0.55, _lab, fontsize=5.0, ha='center', va='top', color=ctext(READS) if t == 'donorcheck' else MUT)
    ax.set_xlim(-0.5, 2.75); ax.set_ylim(-0.4, 3.4); ax.set_yticks([0, 1, 2, 3]); ax.set_yticklabels(['1', '10', '100', '1k'])
    ax.set_xticks([]); [ax.spines[s].set_visible(False) for s in ('top', 'right', 'bottom')]
    fig.text(0.6 / W, 1 - (AT + r * rh_ + (rh_ - 2.2) / 2) / Hh, dl, fontsize=5.2, ha='left', va='center', color=INK, linespacing=1.0)
for c, t in enumerate(TOOLS):
    xx = 16.0 + (W - 17.0) * (c + 0.5) / 3.25
    fig.text(xx / W, 1 - 2.2 / Hh, t, ha='center', va='center', fontsize=5.4, color=ctext(READS) if t == 'donorcheck' else MUT, fontweight='bold' if t == 'donorcheck' else 'normal')
fig.text(16.0 / W, 1 - (Hh - BOT + 3.2) / Hh, f'{len(TL) // 9} known pairs ({int((TL[TL.tool == TOOLS[0]].truth == "same").sum()) // 3} one donor); % correct', fontsize=5.0, ha='left', va='center', color=MUT)
save(fig, 'f2f')
