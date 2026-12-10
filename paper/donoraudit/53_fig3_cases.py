"""Figure 4 (round 2). The discrepancies change isogenic comparisons, donor counts, matched designs and replication across studies
(design: figures/design.toml). Matrices are split along the diagonal: above, what the record or the paper states (dark: same donor);
below, what the reads show (green same person, blue different people, pale grey unresolved); vermilion outline, the halves disagree.
a, GSE331527 (genome-edited clones, a mock-edited line and the parental line, all stated to be one isogenic line); b, GSE275070 (healthy
and affected subjects); c, GSE235866 (patient lines and their corrected controls, as described in the paper); d, every confirmed
discrepant pair of the 13 series on the opposite-homozygote ruler, at the first million reads and on five million disjoint reads;
e, one fetus in two independent musculoskeletal studies (GSE184118 and GSE209948)."""
import sys, os, re
from pathlib import Path
import numpy as np, pandas as pd
import figkit as fk
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
sys.path.insert(0, str(Path(__file__).parent)); import figdata as F, figparts as X
from figparts import GRN, BLU, VER, GD, GR, GL, GF, WH, NOTE, val, ival

FB, FT, FA = fk.pt('base'), fk.pt('tick'), fk.pt('annot')
fig = fk.figure('double', height=165, profile=fk.target())
LA, LB, LC_ = 7.4, 3.4, 4.3                     # label widths in cells; every matrix on one cell size (y range = the largest matrix)
gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.15], width_ratios=[15 + LA, 9 + LB, 8 + LC_])
NY = 15.3

# a  isogenic clones from another person
ax = fig.add_subplot(gs[0, 0]); fk.panel(ax, 'a', 'Edited clones come from another person than their parental line')
C = X.calls(F.GEO, 'GSE331527')
cl = F.q("select gsm, title from audit_geo_claims where gse = 'GSE331527' order by gsm")
def lab331(t):
    r = re.search(r'rep (\d)', t).group(1)
    if 'nucleofected' in t: return f"Edited clone {re.search(r'nucleofected (\w+)', t).group(1)}, rep {r}"
    return f"Mock-edited line, rep {r}" if 'control' in t else f"Parental line, rep {r}"
libs = [(g, lab331(t)) for g, t in zip(cl.gsm, cl.title)]
order = {'Parental': 0, 'Mock-edited': 1, 'Edited': 2}
libs = sorted(libs, key=lambda x: (order[x[1].split()[0]], x[1]))
X.matrix(ax, libs, {g: 'one line' for g, _ in libs}, C, labels=False, lw=0.7, outline=0.9)
n = len(libs)
for k_, (_, lab) in enumerate(libs):
    ax.text(-0.2, n - 0.5 - k_, lab, fontsize=FA, color=GD, ha='right', va='center')
ax.set_xlim(-LA, n + 0.05); ax.set_ylim(n - NY, n + 0.3); ax.set_anchor('NW')

# b  donor counts
ax = fig.add_subplot(gs[0, 1]); fk.panel(ax, 'b', 'Two healthy subjects are one person')
C = X.calls(F.GEO, 'GSE275070')
T5 = F.q("select c.gsm, c.title from audit_geo_claims c join audit_geo4_samples s using(gsm) where c.gse = 'GSE275070' and s.excluded is null order by c.gsm")
libs = [(g, t.split(',')[0].replace('Healthy Subject', 'Healthy').replace('PCD Subject', 'PCD')) for g, t in zip(T5.gsm, T5.title)]
F.check(C.get(('GSM8465150', 'GSM8465151')) == 'same', 'b: healthy 4 and 5 are one person')
X.matrix(ax, libs, {g: g for g, _ in libs}, C, labels=False, lw=0.6, outline=0.9)
n = len(libs)
for k_, (_, lab) in enumerate(libs):
    ax.text(-0.2, n - 0.5 - k_, lab, fontsize=FA, color=GD, ha='right', va='center')
ax.set_xlim(-LB, n + 0.05); ax.set_ylim(n - NY, n + 0.3); ax.set_anchor('NW')

# c  corrected controls
ax = fig.add_subplot(gs[0, 2]); fk.panel(ax, 'c', 'Corrected controls are not the patient')
C = X.calls(F.GEO, 'GSE235866')
libs = [('GSM7510973', 'Patient 1A'), ('GSM7510972', 'Corrected 1A'), ('GSM7510974', 'Patient 1B'), ('GSM7510976', 'Patient 1C'),
        ('GSM7510975', 'Corrected 1C'), ('GSM7510978', 'Patient 2'), ('GSM7510977', 'Corrected 2'), ('GSM7510979', 'Control line')]
st = {'GSM7510973': '1A', 'GSM7510972': '1A', 'GSM7510974': '1B', 'GSM7510976': '1C', 'GSM7510975': '1C', 'GSM7510978': '2', 'GSM7510977': '2', 'GSM7510979': 'WT3'}
X.matrix(ax, libs, st, C, labels=False, lw=0.6, outline=0.9)
n = len(libs)
for k_, (_, lab) in enumerate(libs):
    ax.text(-0.2, n - 0.5 - k_, lab, fontsize=FA, color=GD, ha='right', va='center')
ax.set_xlim(-LC_, n + 0.05); ax.set_ylim(n - NY, n + 0.3); ax.set_anchor('NW')
for k_, (fc, lab) in enumerate([(GD, 'record: same donor (upper half)'), (GF, 'record: different donors'), (GRN, 'reads: same person (lower half)'),
                                (BLU, 'reads: different people'), (GL, 'reads: not resolved'), (WH, 'record and reads disagree')]):
    y = -1.0 - k_ * 1.05
    ax.add_patch(Rectangle((-LC_ + 0.1, y - 0.35), 0.7, 0.7, fc=fc, ec=VER if fc == WH else (GL if fc == GF else 'none'), lw=0.9 if fc == WH else 0.3))
    ax.text(-LC_ + 1.1, y, lab, fontsize=FA, color=GD, va='center')

# d  every confirmed discrepant pair on the ruler
ax = fig.add_subplot(gs[1, 1:]); fk.panel(ax, 'e', 'Every confirmed discrepancy lies far from the thresholds')
TT = X.geo_testable(); E13 = list(TT.index[TT.disc])
CP = F.q(f"select * from {F.GEO}_confirm_pairs where role = 'flagged' and grade like 'confirmed%'")
CP = CP[CP.gse.isin(E13)]
FORM = {'GSE275070': 'two subjects, one person', 'GSE130888': 'two patients, one person', 'GSE191041': 'two donors, one person', 'GSE310542': 'two participants, one person',
        'GSE174609': 'before/after treatment', 'GSE301351': 'tumour and blood', 'GSE116141': 'mucosa and blood',
        'GSE242526': 'one donor, two people', 'GSE132672': 'one line, two people', 'GSE235866': 'corrected controls',
        'GSE331527': 'edited clones', 'GSE182694': 'MDA-MB-361 is MDA-MB-231', 'GSE249058': 'second person in a replicate'}
rows = [g for g in FORM if g in E13]
F.check(len(rows) == 13 and set(rows) == set(E13), 'e: the 13 counted series')
ZERO = 3e-5; fl = lambda v: np.where(np.asarray(v, float) <= 0, ZERO, v)
ax.axvspan(1.5e-5, 0.005, color=fk.c['green@t0.4'], alpha=0.25, lw=0, zorder=0)
ax.axvspan(0.01, 0.4, color=fk.c['blue@t0.4'], alpha=0.25, lw=0, zorder=0)
rng = np.random.default_rng(3)
for y, g in enumerate(rows):
    d = CP[CP.gse == g]; col = np.where(d.finding.str.contains('same person'), GRN, BLU)
    jit = rng.uniform(-0.18, 0.18, len(d))
    ax.scatter(fl(d.first_rate), y + jit, s=9, facecolor='none', edgecolors=col, lw=0.6, zorder=3)
    ax.scatter(fl(d.deep_rate), y + jit, s=9, c=col, lw=0, zorder=4)
    ax.text(5.5e-5, y, f'{g}  {FORM[g]}', fontsize=FA, color=GD, ha='left', va='center')
ax.set_xscale('log'); ax.set_xlim(1.5e-5, 0.4); ax.set_ylim(len(rows) - 0.4, -1.3)
ax.xaxis.set_major_locator(FixedLocator([ZERO, 1e-3, 5e-3, 1e-2, 1e-1])); ax.xaxis.set_major_formatter(FixedFormatter(['0', '0.1%', '0.5%', '1%', '10%']))
ax.xaxis.set_minor_locator(NullLocator()); ax.set_yticks([])
fk.chart(ax, grid=None); ax.spines['left'].set_visible(False)
ax.set_xlabel('Opposite-homozygote rate of each contradicted pair\n(open: first million reads; filled: 5 million disjoint reads)', fontsize=FB, color=GD)
ax.text(1.8e-5, -0.95, 'same-person range', fontsize=FA, color=GRN, ha='left', va='center')
ax.text(0.38, -0.95, 'different-people range', fontsize=FA, color=BLU, ha='right', va='center')

# e  one fetus in two studies
ax = fig.add_subplot(gs[1, 0]); fk.panel(ax, 'd', 'One fetus in two independent studies')
A = F.q(f"select gsm, claim_donor from {F.MSK}_samples where gse = 'GSE184118' order by gsm")
B = F.q(f"select gsm, claim_donor from {F.MSK}_samples where gse = 'GSE209948' order by gsm")
XP = F.q(f"select gsm_a, gsm_b, nuc_sites, opposite_hom from {F.MSK}_pairs where gse_a = 'GSE184118' and gse_b = 'GSE209948' and identity = 'same'")
F.check(len(XP) == 2, 'e: two cross-study same-person pairs')
ya = {g: k for k, g in enumerate(A.gsm)}; yb = {g: (k + 3) for k, g in enumerate(B.gsm)}
for g, d in zip(A.gsm, A.claim_donor):
    hit = g in set(XP.gsm_a)
    ax.add_patch(Rectangle((0, ya[g] - 0.36), 1.0, 0.72, fc=GRN if hit else GF, ec='none'))
    ax.text(-0.15, ya[g], d.split(':')[1], fontsize=FA, color=GD, ha='right', va='center')
for g, d in zip(B.gsm, B.claim_donor):
    hit = g in set(XP.gsm_b)
    ax.add_patch(Rectangle((6.0, yb[g] - 0.36), 1.0, 0.72, fc=GRN if hit else GF, ec='none'))
    ax.text(7.15, yb[g], d.split(':')[1].replace('W', ' weeks').replace('12 weeksA', '12 weeks A').replace('12 weeksB', '12 weeks B'), fontsize=FA, color=GD, ha='left', va='center')
for _, r in XP.iterrows():
    ax.add_patch(FancyArrowPatch((1.0, ya[r.gsm_a]), (6.0, yb[r.gsm_b]), connectionstyle='arc3,rad=-0.12', arrowstyle='-', color=GRN, lw=1.4, zorder=3))
r0 = XP.iloc[0]
ax.text(3.5, 4.6, f"same person:\n0 opposite homozygotes\nat {int(XP.nuc_sites.min()):,} and {int(XP.nuc_sites.max()):,} sites", fontsize=FA, color=GRN, ha='center', va='center', linespacing=1.05)
ax.text(0.5, -0.75, 'GSE184118\nchondrosarcoma study:\nfetal femur and tumours', fontsize=FA, color=GD, ha='center', va='bottom', linespacing=1.0)
ax.text(6.5, -0.75, 'GSE209948\nfetal knee and\nmeniscus by age', fontsize=FA, color=GD, ha='center', va='bottom', linespacing=1.0)
ax.text(3.5, 10.4, 'neither record names the other study', fontsize=FA, color=VER, ha='center', va='center')
ax.set_xlim(-1.6, 10.2); ax.set_ylim(11.0, -3.6); ax.axis('off')

saved = fk.save(fig, fk.out(F.ROOT, 'fig4_cases'), strict=not os.environ.get('FIG_DRAFT')); print(saved.report)
