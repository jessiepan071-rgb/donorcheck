"""Fig. 2 pilots (2026-11-17, same process as p1.py): only the panels where a better-matching reference exists get a new pilot; the others
are judged as the v6 panels against their own references.
D1  HGT overlaid histograms (PMC11090817 Fig. 2b,c): both classes on one axis, translucent fills, swatch legend on top, test result.
F1  horizontal violins with dots (PMC12457187 Fig. 3d, 'Distributions of EVs'): one row per tool x depth.
Output: figures/v6/pilots/<name>.png and, for later use, figures/v7/panels/<slot>.svg when picked (not here); with FK_OUT set, $FK_OUT/pilots
and $FK_OUT/panels (kit6). Colour stage 2026-11-17: same person = reads, different people = reads_diff, parent-child band and the two
other tools warm grey (context)."""
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde, mannwhitneyu
from matplotlib.patches import Rectangle
from kit6 import *

OUTP = PILOTS


V7P = PAN7
from layout import audit


def out(fig, name, slot_name=None):
    """Pilot PNG; with slot_name also the composer's panel SVG + sidecar for figures/v7 (the user picked this pilot)."""
    if slot_name:
        p = V7P / f'{slot_name}.svg'; audit.sidecar(fig, p, None); fig.savefig(p, transparent=True, dpi=600)
    fig.savefig(OUTP / f'{name}.png', dpi=600, facecolor='white'); plt.close(fig); print(name, slot_name or '')


# ------------------------------------------------------------------ D1  overlaid histograms
R = pd.read_csv(D / 'd2d_relatives.csv')
fig, W, Hh = panel('f2d')
ax = ax_mm(fig, 10.5, 7.0, W - 12.5, Hh - 16.0)   # v8: d, e, f share plot top (7 mm) and baseline (9 mm above the bottom)
bins = np.linspace(0, 1, 61)
S_ = R[R.identity == 'same'].het_hom.dropna(); Df = R[R.identity == 'different'].het_hom.dropna()
ax.axvspan(0.6, 0.73, color=tint(G4, 0.5), lw=0, zorder=0)   # parent-child zone: context
for d, col, a in [(Df, READS_DIFF, 0.9), (S_, READS, 0.9)]:   # v8: grey means 'not called' in a and e; different people reads_diff as in a
    ax.hist(d, bins=bins, weights=np.full(len(d), 100 / len(d)), color=col, alpha=a, edgecolor='white', lw=0.2, zorder=2)
ax.set_yscale('log'); ax.set_ylim(0.05, 150); ax.set_xlim(0, 1)
ax.set_yticks([0.1, 1, 10, 100]); ax.set_yticklabels(['0.1', '1', '10', '100']); ax.minorticks_off()
ax.set_xlabel('Share of het sites with a homozygous partner', labelpad=1.5); ax.set_ylabel('% of pairs', labelpad=1)
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
ax.text(0.665, 1.01, 'parent and child', transform=ax.get_xaxis_transform(), fontsize=5.0, ha='center', va='bottom', color=ctext(G4), clip_on=False)   # above the band, off the bars
p = mannwhitneyu(S_, Df).pvalue
ax.text(0.275, 0.80, 'P < 10$^{-300}$' if p == 0 else f'P = {p:.0e}', transform=ax.transAxes, fontsize=5.0, ha='center', va='bottom')
ax.text(0.275, 0.62, 'no same-person\ncall above 0.34', transform=ax.transAxes, fontsize=5.0, ha='center', va='bottom', color=ctext(READS), linespacing=1.05)
for i_, (lab, col, a) in enumerate([(f'same-person calls ({len(S_):,})', READS, 0.9), (f'different people ({len(Df):,})', READS_DIFF, 0.9)]):
    fig.patches.append(Rectangle(((10.5 + i_ * 25.0) / W, 1 - 4.4 / Hh), 2.4 / W, 1.8 / Hh, transform=fig.transFigure, fc=col, alpha=a, ec='none'))
    fig.text((10.5 + i_ * 25.0 + 3.0) / W, 1 - 3.5 / Hh, lab, fontsize=5.0, va='center')
out(fig, 'D1_hgt', 'f2d')

# ------------------------------------------------------------------ F1  horizontal violins with dots
TL = pd.read_csv(D / 'd2f_tools.csv')
fig, W, Hh = panel('f2f')
ax = ax_mm(fig, 20.0, 7.0, W - 22.0, Hh - 16.0)
TOOLS = ['donorcheck', 'ntsm', 'Somalier']; TOOLC = {'donorcheck': READS, 'ntsm': G2, 'Somalier': G2}   # unordered tools: one grey
DEP = [(250000, '0.25 M'), (500000, '0.5 M'), (1000000, '1 M')]
rows, labs, y = [], [], 0
rng = np.random.default_rng(2)
for t in TOOLS:
    for dp, dl in DEP:
        d = TL[(TL.tool == t) & (TL.depth == dp)]; v = np.log10(d.shared_sites.clip(lower=1))
        kde = gaussian_kde(v, bw_method=0.35); xs = np.linspace(v.min() - 0.2, v.max() + 0.2, 120); k = kde(xs); k = k / k.max() * 0.6
        ax.plot([v.min(), v.max()], [y + 0.02, y + 0.02], color=TOOLC[t], lw=0.5, zorder=2); ax.plot([v.min()] * 2, [y - 0.06, y + 0.1], color=TOOLC[t], lw=0.5); ax.plot([v.max()] * 2, [y - 0.06, y + 0.1], color=TOOLC[t], lw=0.5)
        ax.fill_between(xs, y, y - k, color=TOOLC[t], alpha=0.8, lw=0, zorder=2); ax.plot(xs, y - k, color=TOOLC[t], lw=0.5, zorder=3)
        ax.scatter(v, y + 0.16 + rng.uniform(-0.07, 0.07, len(v)), s=2.4, color=TOOLC[t], lw=0, alpha=0.9, zorder=3)
        med = np.median(v); ax.plot([med, med], [y - 0.45, y + 0.05], color=INK, lw=0.8, zorder=4)
        _w = int((d.called & ~d.agree).sum()); _s = d[d.truth == 'same']
        _lab = (f'{d.agree.mean() * 100:.0f}%, {_w} wrong' if t == 'donorcheck' else f'{d.agree.mean() * 100:.0f}%, {int(_s.agree.sum())}/{len(_s)} same') if d.called.any() else 'no call'
        ax.text(3.75, y - 0.1, _lab, fontsize=5.0, ha='right', va='center', color=ctext(READS) if t == 'donorcheck' else MUT)
        labs.append(f'{t}  {dl}'); y += 1
    y += 0.5
ax.set_ylim(y - 0.5, -0.8); ax.set_xlim(-0.6, 3.8)
ax.set_yticks([i + (i // 3) * 0.5 - 0.15 for i in range(9)]); ax.set_yticklabels(labs, fontsize=5.0); ax.tick_params(axis='y', length=0)
for t_, l_ in zip(ax.get_yticklabels(), labs): t_.set_color(ctext(READS) if l_.startswith('donorcheck') else MUT)
ax.set_xticks([0, 1, 2, 3]); ax.set_xticklabels(['1', '10', '100', '1k']); ax.set_xlabel('Informative sites per pair', labelpad=1.5)
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
for sp in ('left', 'bottom'): ax.spines[sp].set_linewidth(0.45)
ax.text(3.75, -0.85, 'called\ncorrectly', fontsize=5.0, ha='right', va='bottom', color=MUT, linespacing=1.0)
fig.text(20.0 / W, 1 - 1.4 / Hh, f'{len(TL) // 9} pairs with a known answer; tick: median', fontsize=5.0, va='center', color=MUT)
out(fig, 'F1_eeg', 'f2f')
