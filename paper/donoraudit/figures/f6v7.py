"""Fig. 6 v7 panels b and c (2026-11-17, drawn in one pass after the user's "一次性全做完"). a (the ring, f6.R) is re-rendered with
the final type sizes into figures/v7/panels (PAN_DIR).
b  v6 encoded the two truths as a binned log2 ratio, hard to read. Now every estimate against its truth, one facet per truth on a
   shared axis (against the deposited labels | against the reads), points in the line colours of a, identity line, RMSE inside;
   under them each method's RMSE under both truths as a dumbbell: the whole result in one line per method.
c  the error maps of v6, kept, at the final type sizes.
Colour stage 2026-11-17: the four lines are kit6's LCOL (g1-g4, as in a); truths in their roles (record, reads); error ramp neutral grey
(kit6 ERR_CMAP); with FK_OUT set, output in $FK_OUT/panels and $FK_OUT/pilots (kit6)."""
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
from kit6 import *

from layout import audit


def out(fig, name):
    p = PAN7 / f'{name}.svg'; audit.sidecar(fig, p, None); fig.savefig(p, transparent=True, dpi=600)
    fig.savefig(PILOTS / f'{name}_v7.png', dpi=600, facecolor='white'); plt.close(fig); print(name)


E = pd.read_csv(D / 'd6bd_estimates.csv'); SC = pd.read_csv(D / 'd6_scores.csv')
SHORT = {'Constrained least squares': 'Constrained LS', 'nu-SVR (CIBERSORT)': 'ν-SVR (CIBERSORT)'}

# ================================================================== b  estimate against truth, one facet per truth + RMSE per method
fig, W, Hh = panel('f6b')
FX0, FW_, FG, FY0 = 10.0, (W - 10.0 - 4.0 - 3.2) / 2, 4.0, 8.0; FH = Hh - FY0 - 10.0   # v8: the RMSE dumbbell repeated Fig. 1d and is gone; the facets take its height
rng = np.random.default_rng(3)
for k, (sc, lab, col) in enumerate((('deposited', 'against the deposited labels', ctext(REC['deep'])), ('reads', 'against the reads', ctext(READS)))):
    ax = ax_mm(fig, FX0 + k * (FW_ + FG), FY0, FW_, FH)
    d = E[E.scoring == sc]
    ax.plot([0, 1], [0, 1], color='#3A3A3A', lw=0.5, ls=(0, (2, 1.5)), zorder=1)
    for ln, c_ in LCOL.items():
        dd = d[d.line == ln]
        ax.scatter(dd.fraction + rng.uniform(-0.006, 0.006, len(dd)), dd.estimate, s=2.2, color=c_, alpha=0.75, lw=0, zorder=2, rasterized=True)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02); ax.set_aspect('auto')
    ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(['0', '50%', '100%']); ax.set_yticks([0, 0.5, 1])
    ax.set_yticklabels(['0', '50%', '100%'] if k == 0 else [])
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    ax.set_xlabel('Truth: share of RNA', labelpad=1.2)
    if k == 0: ax.set_ylabel('Estimate', labelpad=1)
    r = SC[SC.scoring == sc].rmse
    fig.text((FX0 + k * (FW_ + FG)) / W, 1 - (FY0 - 1.6) / Hh, lab, fontsize=FF, va='center', color=col, fontweight='bold')   # facet name over its plot (points reach every corner)
    ax.text(0.97, 0.03, f'RMSE {r.min():.1f}–{r.max():.1f} pp', transform=ax.transAxes, fontsize=FF, ha='right', va='bottom', color=col)
# key: line colours as in a
for i_, (ln, c_) in enumerate(LCOL.items()):
    xk = FX0 + i_ * 21.0
    fig.lines.append(plt.Line2D([(xk + 0.8) / W], [1 - 1.8 / Hh], marker='o', ms=2.4, color=c_, lw=0, transform=fig.transFigure))
    fig.text((xk + 2.0) / W, 1 - 1.8 / Hh, ln, fontsize=FF, va='center')
nE = E.groupby('scoring').size(); assert nE['deposited'] == nE['reads']
fig.text((W - 0.6) / W, 1 - 1.8 / Hh, f"{nE['reads']:,} estimates per facet", fontsize=FF, ha='right', va='center', color=MUT)
M5 = SC[SC.scoring == 'reads'].sort_values('rmse').method.tolist()
out(fig, 'f6b')

# ================================================================== c  error maps (v6, final type sizes)
fig, W, Hh = panel('f6c')
SCO = [('deposited', 'against the\ndeposited labels', ctext(REC['deep'])), ('reads_titles', 'reads, with the\ndeposited labels', INK), ('reads', 'against the\nreads', ctext(READS))]
E['err'] = (E.estimate - E.fraction).abs()
lo, hi = np.percentile(E.err, [5, 95])
x0, y0 = 22.0, 6.0; mw, mh = (W - x0 - 0.6) / 5, (Hh - y0 - 7.0) / 3
lines = sorted(E.line.unique())
ERR2 = ERR_CMAP                                             # neutral greys (kit6)
for r, (sc, lab, col) in enumerate(SCO):
    fig.text((x0 - 3.2) / W, 1 - (y0 + r * mh + (mh - 3.4) / 2 + 0.6) / Hh, lab, fontsize=FF, va='center', ha='right', linespacing=1.0, color=col)
    for c, m in enumerate(M5):
        d = E[(E.scoring == sc) & (E.method == m)].pivot(index='line', columns='lib', values='err').reindex(index=lines).dropna(axis=1, how='all')
        ax = ax_mm(fig, x0 + c * mw + 0.4, y0 + r * mh + 0.6, mw - 0.8, mh - 3.4)
        ax.imshow(np.clip((d.values - lo) / (hi - lo), 0, 1), aspect='auto', cmap=ERR2, interpolation='nearest', vmin=0, vmax=1)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(0.4); sp.set_color('#9A9EA8')
        rm = SC[(SC.scoring == sc) & (SC.method == m)].rmse.iloc[0]
        ax.text(1.0, -0.03, f'RMSE {rm:.1f}', transform=ax.transAxes, fontsize=FF, ha='right', va='top', color=col, fontweight='bold' if sc == 'reads' else 'normal')
        if r == 0: ax.set_title(SHORT.get(m, m), fontsize=FF + 0.5, pad=3.0)
        if c == 0:
            hh_ = (mh - 3.4) / len(lines)
            for k_, ln in enumerate(lines):
                fig.patches.append(Rectangle(((x0 - 1.6) / W, 1 - (y0 + r * mh + 0.6 + (k_ + 1) * hh_) / Hh), 1.0 / W, (hh_ - 0.15) / Hh, transform=fig.transFigure, fc=LCOL[ln], ec='none'))
cb = ax_mm(fig, x0, Hh - 3.6, 24, 1.4); cb.imshow(np.linspace(0, 1, 50)[None], aspect='auto', cmap=ERR2, extent=[lo, hi, 0, 1]); cb.set_yticks([])
cb.set_xticks([lo, hi]); cb.set_xticklabels([f'{100 * lo:.0f}', f'≥{100 * hi:.0f}']); cb.tick_params(length=1, pad=0.5, labelsize=FF)
for sp in cb.spines.values(): sp.set_linewidth(0.3)
fig.text((x0 + 27) / W, 1 - (Hh - 2.9) / Hh, f'absolute error (pp); each map: the 4 lines (strip, colours as in a) × {E[E.scoring == "reads"].lib.nunique()} mixtures in deposit order', fontsize=FF, va='center')
out(fig, 'f6c')
