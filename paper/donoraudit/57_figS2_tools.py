"""Figure S2 (Additional file 3). donorcheck, Somalier and ntsm on the same public libraries at 250,000, 500,000 and 1,000,000 reads
(plan notes/consequence_plan_2026-11-14.md, amendment 2, section C). a, informative sites shared by each stated pair; b, each tool's calls
against the record, for pairs stated to be different donors and pairs stated to be one donor; c, computing time per library;
d, pairs called at one million reads by protocol. Somalier without its shared-site minimum is an additional analysis."""
import sys
from pathlib import Path
import numpy as np
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
import figkit as fk
sys.path.insert(0, str(Path(__file__).parent)); import figdata as F

e = fk.enc('donoraudit'); GD, GR, GL = fk.c.grey_dark, fk.c.grey, fk.c.grey_light
FB, FT = fk.pt('base'), fk.pt('tick')
R = F.mine("select * from toolcmp_summary"); PP = F.mine("select * from toolcmp_pairs"); TM = F.mine("select * from toolcmp_times")
TOOLS = ['donorcheck', 'Somalier', 'ntsm']; DEP = [250000, 500000, 1000000]; XL = ['250k', '500k', '1M']
col = lambda t: e.kw('tool', t.split(',')[0])['color']; mk = lambda t: e.kw('tool', t.split(',')[0])['marker']
TXT = {'donorcheck': fk.c['teal@s0.35'], 'Somalier': fk.c.indigo, 'ntsm': fk.c.olive}; tcol = lambda t: TXT[t.split(',')[0]]

fig = fk.figure('double', height=150, kind='supp', profile=fk.target())
gs = fig.add_gridspec(3, 2, width_ratios=[1, 1.15], height_ratios=[1, 1, 0.62])

# a: shared informative sites per stated pair
ax = fig.add_subplot(gs[0, 0]); fk.panel(ax, 'a', 'Informative sites shared by each stated pair')
rng = np.random.default_rng(7)
for i, t in enumerate(TOOLS):
    for j, dp in enumerate(DEP):
        v = PP[(PP.tool == t) & (PP.depth == dp)].shared_sites.dropna().clip(lower=1).values
        x = j + (i - 1) * 0.25
        ax.scatter(x + rng.uniform(-0.06, 0.06, len(v)), v, s=5, color=col(t), alpha=0.45, lw=0, marker=mk(t))
        ax.plot([x - 0.09, x + 0.09], [np.median(v)] * 2, color=col(t), lw=1.6)
ax.axhline(100, color=GR, lw=0.6, ls=(0, (3, 2))); ax.set_yscale('log'); ax.set_ylim(0.8, 6000)
ax.yaxis.set_major_locator(FixedLocator([1, 10, 100, 1000])); ax.yaxis.set_major_formatter(FixedFormatter(['1', '10', '100', '1,000'])); ax.yaxis.set_minor_locator(NullLocator())
ax.text(-0.45, 2500, 'Dashed line: the 100-site minimum\nset here for Somalier calls', fontsize=FT, color=GD, va='center')
fk.endlabels(ax, [(np.median(PP[(PP.tool == t) & (PP.depth == DEP[-1])].shared_sites.dropna()), f"{t}  {np.median(PP[(PP.tool == t) & (PP.depth == DEP[-1])].shared_sites.dropna()):,.0f}", tcol(t)) for t in TOOLS], x=2.4, min_sep=11)
ax.set_xticks(range(3)); ax.set_xticklabels(XL, fontsize=FT); ax.set_xlim(-0.5, 3.35)
ax.set_xlabel('Reads per library', fontsize=FB, color=GD); ax.set_ylabel('Shared sites per pair (log scale)', fontsize=FB, color=GD); fk.chart(ax, grid='y')

# b: calls against the record, by stated relation
ax = fig.add_subplot(gs[0:2, 1]); fk.panel(ax, 'b', 'Calls against the record')
ROWS = [(t, dp) for t in TOOLS + ['Somalier, no site minimum'] for dp in DEP]
n_diff = int(R[(R.protocol == 'all')].iloc[0].pairs - R[(R.protocol == 'all')].iloc[0].same_pairs); n_same = int(R[(R.protocol == 'all')].iloc[0].same_pairs)
GAP = 6
for k, (t, dp) in enumerate(ROWS):
    y = len(ROWS) - 1 - k + (3 - k // 3) * 0.6
    d = PP[(PP.tool == t) & (PP.depth == dp)]
    for off, truth, n in ((0, 'different', n_diff), (n_diff + GAP, 'same', n_same)):
        s = d[d.truth == truth]; ok = int(s.agree.sum()); wrong = int((s.called & ~s.agree).sum()); none = len(s) - ok - wrong
        if ok: ax.barh(y, ok, left=off, height=0.7, color=col(t), lw=0)
        if wrong: ax.barh(y, wrong, left=off + ok, height=0.7, color=fk.c['vermilion@t0.4'], lw=0, hatch='////', edgecolor=fk.c.vermilion)
        if none: ax.barh(y, none, left=off + ok + wrong, height=0.7, color=GL, lw=0)
    ax.text(-1, y, f"{t}  {XL[DEP.index(dp)]}" if dp == DEP[0] else XL[DEP.index(dp)], fontsize=FT, color=GD, va='center', ha='right')
ax.set_yticks([]); ax.set_xlim(0, n_diff + GAP + n_same); ax.set_ylim(-0.8, len(ROWS) + 2.5)
ax.set_xticks([0, 16, 32, n_diff + GAP, n_diff + GAP + n_same]); ax.set_xticklabels(['0', '16', '32', '0', '7'], fontsize=FT)
ax.text(n_diff / 2, len(ROWS) + 1.75, f'{n_diff} pairs stated to be different donors', fontsize=FT, color=GD, ha='center', va='center')
ax.text(n_diff + GAP + n_same / 2, len(ROWS) + 1.75, f'{n_same} stated\nto be one donor', fontsize=FT, color=GD, ha='center', va='center')
ax.set_xlabel('Pairs', fontsize=FB, color=GD); fk.chart(ax, grid=None)
fk.legend_top(ax, [Patch(color=GD, label='Agrees with the record (in the tool colour)'), Patch(facecolor=fk.c['vermilion@t0.4'], edgecolor=fk.c.vermilion, hatch='////', label='Contradicts the record'), Patch(color=GL, label='No call')], ncol=1)

# c: time per library
ax = fig.add_subplot(gs[1, 0]); fk.panel(ax, 'c', 'Computing time per library')
for i, t in enumerate(TOOLS):
    d = TM[TM.tool == t]
    for j, dp in enumerate(DEP):
        v = d[d.depth == dp].seconds.values; x = j + (i - 1) * 0.25
        ax.scatter(x + rng.uniform(-0.06, 0.06, len(v)), v, s=5, color=col(t), alpha=0.45, lw=0, marker=mk(t))
        ax.plot([x - 0.09, x + 0.09], [np.median(v)] * 2, color=col(t), lw=1.6)
ax.set_yscale('log'); ax.set_ylim(1, 300)
ax.yaxis.set_major_locator(FixedLocator([1, 10, 100])); ax.yaxis.set_major_formatter(FixedFormatter(['1', '10', '100'])); ax.yaxis.set_minor_locator(NullLocator())
fk.endlabels(ax, [(np.median(TM[(TM.tool == t) & (TM.depth == DEP[-1])].seconds), f"{t}  {np.median(TM[(TM.tool == t) & (TM.depth == DEP[-1])].seconds):.0f} s", tcol(t)) for t in TOOLS], x=2.4, min_sep=11)
ax.set_xticks(range(3)); ax.set_xticklabels(XL, fontsize=FT); ax.set_xlim(-0.5, 3.35)
ax.set_xlabel('Reads per library', fontsize=FB, color=GD); ax.set_ylabel('Seconds on eight cores (log scale)', fontsize=FB, color=GD); fk.chart(ax, grid='y')

# d: the 106 confirmed discrepant pairs (plan amendment 3)
ax = fig.add_subplot(gs[2, :]); fk.panel(ax, 'd', 'On the confirmed discrepant pairs, calls of the other tools against the audit')
DP = F.mine("select * from toolcmp_disc_pairs")
nd, ns = int((DP.truth == 'different').sum()), int((DP.truth == 'same').sum())
RW = [('Somalier', 'somalier_call'), ('Somalier, no site minimum', 'somalier_nomin_call'), ('ntsm', 'ntsm_call')]
for k, (t, c) in enumerate(RW):
    y = len(RW) - 1 - k
    for off, truth, n_ in ((0, 'different', nd), (nd + 22, 'same', ns)):
        d = DP[DP.truth == truth]; ok = int((d[c] == truth).sum()); wrong = int((d[c].notna() & (d[c] != truth)).sum()); none = len(d) - ok - wrong
        sc = (nd / 26) if truth == 'same' else 1.0                         # the 4 same-person pairs drawn on a stretched scale, marked below
        if ok: ax.barh(y, ok * sc, left=off, height=0.62, color=col(t), lw=0)
        if wrong: ax.barh(y, wrong * sc, left=off + ok * sc, height=0.62, color=fk.c['vermilion@t0.4'], lw=0, hatch='////', edgecolor=fk.c.vermilion)
        if none: ax.barh(y, none * sc, left=off + (ok + wrong) * sc, height=0.62, color=GL, lw=0)
        ax.text(off + n_ * sc + 0.8, y, f'{ok} of {n_}', fontsize=FT, color=GD, va='center')
    ax.text(-38, y, t, fontsize=FT, color=GD, ha='left', va='center')
ax.text(nd / 2, len(RW) - 0.25, f'{nd} pairs stated as one donor, different people by the audit', fontsize=FT, color=GD, ha='center', va='bottom')
ax.text(nd + 22 + 2 * nd / 26, len(RW) - 0.25, f'{ns} pairs stated as different donors, one person', fontsize=FT, color=GD, ha='center', va='bottom')
ax.set_yticks([]); ax.set_xlim(-39, nd + 22 + nd / 26 * ns + 14); ax.set_ylim(-0.6, len(RW) + 0.45); ax.set_xticks([])
fk.chart(ax, grid=None); ax.spines['left'].set_visible(False); ax.spines['bottom'].set_visible(False)

saved = fk.save(fig, fk.out(F.ROOT, 'figS2_tools')); print(saved.report)
