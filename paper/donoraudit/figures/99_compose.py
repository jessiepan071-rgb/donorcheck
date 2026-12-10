"""Assemble figures/v6 with the figtaste layout layer: every panel SVG placed in its slot, letters and titles in the title band,
then the audit (text outside its panel or the page, text on text, text on marks). Usage: 99_compose.py [fig names]"""
import sys
sys.path.insert(0, '/Volumes/ResearchData/Claude/figtaste'); sys.path.insert(0, '/Volumes/ResearchData/Claude/donoraudit/scripts/v6')
from layout import Figure
from lay6 import SLOTS, HEIGHTS, OWNER

V6 = '/Volumes/ResearchData/Claude/donoraudit/figures/v6'
TITLES = {
    'f1a': ('a', 'The audit: what the record states against what the reads show, for every pair of libraries'),
    'f1b': ('b', 'All 189 testable series: the record above each diagonal, the reads below'),
    'f1c': ('c', 'All 405 sampled series, by public year, sample type and outcome'),
    'f1d': ('d', 'A mislabelled benchmark inflates every method\'s error'),
    'f3a': ('a', '29 flagged series narrow to 13 that contradict their records'),
    'f3b': ('b', 'Every sample type contradicts its records'),
    'f3c': ('c', 'All 189 testable series by year: no trend from 2018 to 2026'),
    'f4a': ('a', 'Every confirmed contradicted pair, at one and at five million reads'),
    'f4b': ('b', 'GSE275070: two healthy subjects are one person'),
    'f4c': ('c', 'GSE235866: the corrected controls are not the patients'),
    'f4d': ('d', 'GSE331527: the edited clones come from another person'),
    'f4e': ('e', 'One fetus in two independent studies'),
    'f5a': ('a', 'Every matched cell-line library against all 40 reference genotypes'),
    'f5b': ('b', 'The MDA-MB-361 library expresses like MDA-MB-231'),
    'f5c': ('c', 'Four libraries are not the line they are named as'),
    'f6a': ('a', 'GSE123604: the deposited libraries by what their reads contain'),
    'f6b': ('b', 'Five methods, two truths: the deposited labels and the reads'),
    'f6c': ('c', 'The error of every estimate, method by method'),
    'f2a': ('a', 'All 1.39 million library pairs: opposite homozygotes separate one person from two'),
    'f2b': ('b', 'Nuclear and mitochondrial calls agree'),
    'f2c': ('c', 'Sex read from the same reads'),
    'f2d': ('d', 'Same-person calls are not parent and child'),
    'f2e': ('e', 'Calls recur on five million disjoint reads'),
    'f2f': ('f', 'Informative sites per pair: three tools, three depths'),
}
want = sys.argv[1:] or list(HEIGHTS)
for fig in want:
    names = [k for k in SLOTS if OWNER[k] == fig]
    F = Figure(fig, {k: SLOTS[k] for k in names}, HEIGHTS[fig], V6, V6 + '/panels')
    for name in names:
        letter, title = TITLES[name]; F.panel(name, letter, title)
    rep = F.build()
    iss = rep.get('issues', [])
    print(fig, rep['size'], f"{len(iss)} text issues"); [print('  ', str(i)[:160]) for i in iss[:12]]
