"""v8 = the delivery set (2026-11-17): every figure composed from figures/v7/panels into figures/v8 at the final type sizes. Copy of 99_compose_v7.py."""
"""Assemble figures/v7 (Fig. 1 from the picked pilots, 2026-11-17) with the figtaste layout layer: every panel SVG placed in its slot, letters and titles in the title band,
then the audit (text outside its panel or the page, text on text, text on marks). Usage: 99_compose.py [fig names]"""
import sys
sys.path.insert(0, '/Volumes/ResearchData/Claude/figtaste'); sys.path.insert(0, '/Volumes/ResearchData/Claude/donoraudit/scripts/v6')
from layout import Figure
from lay6 import SLOTS, HEIGHTS, OWNER

import os
V6 = '/Volumes/ResearchData/Claude/donoraudit/figures/v8'; PNL = '/Volumes/ResearchData/Claude/donoraudit/figures/v7/panels'
if os.environ.get('FK_OUT'):                                # colour stage 2026-11-17: panels from $FK_OUT/panels, figures into $FK_OUT
    V6 = os.environ['FK_OUT']; PNL = os.path.join(V6, 'panels')
TITLES = {
    'f1a': ('a', 'donorcheck: what the record states against what the reads show, for every pair of libraries'),
    'f1b': ('b', 'All 189 testable series: 13 contradict their records (framed)'),
    'f1c': ('c', 'All 405 sampled series, by public year, sample type and outcome'),
    'f1d': ('d', 'A mislabelled benchmark inflates every method\'s error'),
    'f3a': ('a', '29 flagged series narrow to 13 that contradict their records'),
    'f3b': ('b', 'Contradicted donors and mixed libraries by sample type'),
    'f3c': ('c', 'All 189 testable series by year: no detectable trend, 2018 to 2026'),
    'f4a': ('a', 'Every confirmed contradicted pair, at one and at five million reads'),
    'f4b': ('b', 'Two stated patients, one person'),
    'f4c': ('c', 'Edited clones, another person'),
    'f4d': ('d', 'Corrected controls differ'),
    'f4e': ('e', 'One fetus in two studies'),
    'f5a': ('a', 'Every matched cell-line library against all 40 reference genotypes'),
    'f5b': ('b', 'MDA-MB-361 library expresses like MDA-MB-231'),
    'f5c': ('c', 'The marker genes behind the match'),
    'f5d': ('d', 'Four libraries are not their named line'),
    'f6a': ('a', 'GSE123604 libraries by what their reads contain'),
    'f6b': ('b', 'Five methods, two truths: the deposited labels and the reads'),
    'f6c': ('c', 'The error of every estimate, method by method'),
    'f2a': ('a', '1.39 million library pairs sharing 300 or more sites: opposite homozygotes separate one person from two'),
    'f2b': ('b', 'Nuclear and mitochondrial calls agree'),
    'f2c': ('c', 'Sex read from the same reads'),
    'f2d': ('d', 'Same-person calls are not parent and child'),
    'f2e': ('e', 'Calls recur on five million disjoint reads'),
    'f2f': ('f', 'Informative sites: three tools, three depths'),
}
want = sys.argv[1:] or list(HEIGHTS)
for fig in want:
    names = [k for k in SLOTS if OWNER[k] == fig]
    F = Figure(fig, {k: SLOTS[k] for k in names}, HEIGHTS[fig], V6, PNL)
    for name in names:
        letter, title = TITLES[name]; F.panel(name, letter, title)
    rep = F.build()
    iss = rep.get('issues', [])
    print(fig, rep['size'], f"{len(iss)} text issues"); [print('  ', str(i)[:160]) for i in iss[:12]]
