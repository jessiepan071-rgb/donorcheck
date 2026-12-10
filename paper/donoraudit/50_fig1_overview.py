"""Figure 1 (round 2). Genotypes in deposited reads contradict the stated donors of public single-cell series (design: figures/design.toml).
a, every testable series of the random GEO sample as a thumbnail identity matrix in its public year (upper triangle the record, lower the
reads; confirmed discrepancies in vermilion); b, design and scale of the audit, and how to read the matrices; c, a named case from the
musculoskeletal discovery set, GSE199280, at full size; d, the consequence for a public deconvolution benchmark (GSE123604).
Round 2b (after the mock desk review): the discovery-set mosaic is left out so that the random sample and one case carry the figure."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import figkit as fk
from matplotlib.patches import Rectangle, FancyBboxPatch
sys.path.insert(0, str(Path(__file__).parent)); import figdata as F, figparts as X
from figparts import GRN, BLU, VER, GD, GR, GL, GF, WH, NOTE, val, ival

FB, FT, FA = fk.pt('base'), fk.pt('tick'), fk.pt('annot')
T = X.geo_testable(); MG = X.confirmed_pairs(set(T.index[T.disc]))
M = X.msk_testable(); MM = X.msk_marks(set(M.index[M.disc]))
F.check(len(T) == ival('geo_eval_n') and int(T.disc.sum()) == ival('geo_E_n'), 'a: 13 of 189 as in the text')
F.check(len(M) == ival('msk_eval_n') and int(M.disc.sum()) == ival('msk_disc_n'), 'c: musculoskeletal counts as in the text')

fig = fk.figure('double', height=165, profile=fk.target())
gs = fig.add_gridspec(2, 3, height_ratios=[1.12, 1.0], width_ratios=[0.86, 0.96, 1.18])
PITCH, SZ = 1.0, 0.84


def mosaic(ax, rows, prefix, marks, disc, x0=0.0):
    """rows: list of (label, [gse...]); draws thumbnails on a unit grid, row 0 at the top."""
    pos = {}
    for r, (lab, gl) in enumerate(rows):
        for c, g in enumerate(gl):
            im = X.thumb(prefix, g, marks); x, y = x0 + c * PITCH, -r * PITCH
            ax.imshow(im, extent=(x, x + SZ, y - SZ, y), interpolation='nearest', zorder=2)
            ax.add_patch(Rectangle((x, y - SZ), SZ, SZ, fc='none', ec=VER if g in disc else GL, lw=1.0 if g in disc else 0.25, zorder=3))
            pos[g] = (x, y - SZ)
    return pos


# a  the random sample, every testable series by public year
ax = fig.add_subplot(gs[0, :]); fk.panel(ax, 'a', 'Every testable series of the random GEO sample: what the record states (upper half) and what the reads show (lower half)')
years = sorted(T.year.unique()); disc = set(T.index[T.disc])
rows = [(y, sorted(T[T.year == y].index, key=lambda g: (-T.loc[g, 'samples'], g))) for y in years]
ncol = max(len(g) for _, g in rows)
pos = mosaic(ax, rows, F.GEO, MG, disc)
for r, (y, gl) in enumerate(rows):
    ax.text(-0.35, -r * PITCH - SZ / 2, str(y), fontsize=FT, color=GD, ha='right', va='center')
    k = sum(g in disc for g in gl)
    ax.text(ncol + 0.15, -r * PITCH - SZ / 2, f'{k} of {len(gl)}', fontsize=FT, color=VER if k else NOTE, ha='left', va='center')
ax.set_xlim(-2.0, ncol + 2.2); ax.set_ylim(-len(rows) * PITCH - 0.05, 0.25); ax.set_aspect('equal'); ax.axis('off')
fk.key(ax, len(rows[0][1]) + 0.9, -0.45, f"{ival('geo_E_n')} of {ival('geo_eval_n')}",
       f"series contradict the stated donors\n{val('geo_E_share')} (95% CI {val('geo_E_ci')})", color=VER, side='right')

# b  design and scale
ax = fig.add_subplot(gs[1, 0]); fk.panel(ax, 'b', 'From the archive to a call per library pair')
steps = [(ival('frame_n'), 'in the sampling frame', 'human single-cell GEO, 2018–2026'),
         (ival('drawn_n'), 'drawn at random', '45 series per public year'),
         (ival('withruns_n'), 'with reads in the SRA', f"{val('withruns_samples')} libraries"),
         (ival('geo_eval_n'), 'testable', 'a stated pair resolved'),
         (ival('geo_E_n'), 'contradict the stated donors', 'after review and confirmation')]
lo, hi = np.log10(10), np.log10(12000); cols = fk.seq(len(steps) + 1)
for k, (n, lab, sub) in enumerate(steps):
    w = 0.16 + (np.log10(n) - lo) / (hi - lo) * 0.22; fc = VER if k == len(steps) - 1 else cols[k + 1]
    ax.add_patch(FancyBboxPatch((0.0, k - 0.36), w, 0.72, boxstyle='round,pad=0,rounding_size=0.012', fc=fc, ec='none', mutation_aspect=8))
    ax.text(w / 2, k, f'{n:,}', fontsize=FT, color=fk.on(fc), ha='center', va='center', fontweight='bold')
    ax.text(0.42, k - 0.17, lab, fontsize=FT, color=GD, ha='left', va='center')
    ax.text(0.42, k + 0.22, sub, fontsize=FA, color=NOTE, ha='left', va='center')
yb = len(steps) - 0.25
ax.plot([0.0, 0.98], [yb, yb], color=GL, lw=0.5)
for k, (num, lab) in enumerate([(f"{val('msk_series')} series · {val('msk_samples')} libraries", 'musculoskeletal discovery set'),
                                (f"{val('clr_auth_n')} cell-line libraries", 'against 40 complete reference genotypes'),
                                ("about 1 million reads per library", f"{val('panel_n')} SNPs, mtDNA, X/Y gametologs")]):
    y = yb + 0.55 + k * 0.92
    ax.text(0.0, y, num, fontsize=FT, color=GD, fontweight='bold', va='center')
    ax.text(0.0, y + 0.4, lab, fontsize=FA, color=NOTE, va='center')
yk = yb + 0.55 + 3 * 0.92 + 0.15
ax.plot([0.0, 0.98], [yk - 0.45, yk - 0.45], color=GL, lw=0.5)
ax.text(0.0, yk, 'How to read the matrices', fontsize=FT, color=GD, fontweight='bold', va='center')
for k, (fc, lab) in enumerate([(GD, 'record: same donor (upper half)'), (GF, 'record: different donors'), (GRN, 'reads: same person (lower half)'),
                               (BLU, 'reads: different people'), (GL, 'reads: not resolved'), (VER, 'reads contradict the record')]):
    y = yk + 0.62 + k * 0.5
    ax.add_patch(Rectangle((0.0, y - 0.17), 0.07, 0.34, fc=fc, ec=GL if fc == GF else 'none', lw=0.3))
    ax.text(0.11, y, lab, fontsize=FT, color=GD, va='center')
ax.set_xlim(0, 1); ax.set_ylim(yk + 0.62 + 5 * 0.5 + 0.4, -0.6); ax.axis('off')

# c  the case
axd = fig.add_subplot(gs[1, 1]); fk.panel(axd, 'c', 'Five of six donors, one man')
C = X.calls(F.MSK, 'GSE199280')
libs = [('GSM5968653', 'Healthy 1'), ('GSM5968654', 'Healthy 2'), ('GSM5968655', 'Healthy 3'),
        ('GSM5968656', 'Injured, 1 wk'), ('GSM5968657', 'Injured, 2 wk'), ('GSM5968658', 'Injured, 6 mo')]
F.check(sum(C.get(tuple(sorted((a, b))), '') == 'same' for i, (a, _) in enumerate(libs) for b, _ in libs[i + 1:]) == 10, 'd: five libraries share one person')
X.matrix(axd, libs, {g: g for g, _ in libs}, C, lw=0.9, outline=1.0, labels=False)
for i, (_, lab) in enumerate(libs):
    axd.text(-0.15, 5.5 - i, lab, fontsize=FT, color=GD, ha='right', va='center')
axd.text(-2.55, -1.0, f"GSE199280, anterior cruciate ligament repair. Published:\nthree healthy donors aged 44–57 and three injured patients\naged 20–30. Tested as stated, injured and\nhealthy fibroblast-like cells differ in {val('acl_de_stated_fib')} genes; with the\nindividual as the unit, no degree of freedom remains.",
         fontsize=FA, color=NOTE, ha='left', va='top', linespacing=1.15)
axd.set_xlim(-2.6, 6.05); axd.set_ylim(-4.0, 6.9); axd.set_aspect('auto')
for i, lab in enumerate(['H1', 'H2', 'H3', 'I1', 'I2', 'I3']):
    axd.text(i + 0.5, -0.3, lab, ha='center', va='center', fontsize=FA, color=GD)

# d  the consequence
ax = fig.add_subplot(gs[1, 2]); fk.panel(ax, 'd', 'Benchmark labels inflate every error tenfold')
SC = F.mine("select * from g123_scores"); P_ = SC.pivot_table(index='method', columns='scoring', values='rmse').sort_values('deposited', ascending=True)
SHORT = {'Constrained least squares': 'Constrained LS', 'nu-SVR (CIBERSORT)': 'ν-SVR (CIBERSORT)'}
INK, GRS = X.e.color('scoring', 'reads'), X.e.color('scoring', 'deposited')
for y, (m, r) in enumerate(P_.iterrows()):
    ax.plot([r.reads, r.deposited], [y, y], color=GL, lw=2.2, zorder=1, solid_capstyle='round')
    ax.scatter(r.deposited, y, s=22, color=GRS, zorder=3, lw=0); ax.scatter(r.reads, y, s=22, color=INK, zorder=4, lw=0)
    ax.text(r.deposited + 0.7, y, f'{r.deposited:.1f}', fontsize=FA, color=NOTE, va='center')
    ax.text(r.reads, y + 0.3, f'{r.reads:.1f}', fontsize=FA, color=GD, va='bottom', ha='center', fontweight='bold' if m == 'EPIC' else 'normal')
ax.set_yticks([])
for y, m in enumerate(P_.index): ax.text(-16.5, y, SHORT.get(m, m), fontsize=FA, color=GD, ha='left', va='center', fontweight='bold' if m == 'EPIC' else 'normal')
ax.set_xlim(-17, 31); ax.set_ylim(-0.7, len(P_) + 1.6)
fk.chart(ax, grid=None); ax.spines['left'].set_visible(False); ax.spines['bottom'].set_bounds(0, 30)
ax.set_xticks([0, 10, 20, 30])
ax.set_xlabel('Root-mean-square error (percentage points)', fontsize=FB, color=GD)
ax.text(P_.reads.min() + 1.5, len(P_) - 0.05, 'against the\ncomposition\nin its reads', fontsize=FT, color=INK, va='bottom', ha='center', linespacing=1.0)
ax.text(P_.deposited.min() + 1.0, len(P_) - 0.05, 'against its\ndeposited\nlabels', fontsize=FT, color=GRS, va='bottom', ha='center', linespacing=1.0)

saved = fk.save(fig, fk.out(F.ROOT, 'fig1_overview'), strict=not __import__('os').environ.get('FIG_DRAFT')); print(saved.report)
