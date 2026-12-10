"""Genetics vs the linked papers for the GEO-wide series that kept a discrepancy after confirmation (post hoc, 2026-11-13).
Paper statements were extracted blind to the genetics (raw/paper_structure_geo.tsv, quotes checked verbatim); the classification
in data/geo_paper_reconcile.tsv was made by reading both. counted_F = series counted in the paper-informed layer (F)."""
import sys
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
import pandas as pd
from rdata.proj import Project
P = Project(__file__)
with P.run(__file__) as run:
    run.input('paper_structure_geo', path=str(P.root / 'raw/paper_structure_geo.tsv'), note='blind extraction of paper-stated donor structure')
    run.input('geo_paper_reconcile', path=str(P.root / 'data/geo_paper_reconcile.tsv'), note='curated classification')
    T = pd.read_csv(P.root / 'data/geo_paper_reconcile.tsv', sep='\t')
    S = pd.read_csv(P.root / 'raw/paper_structure_geo.tsv', sep='\t')[['gse', 'pmid', 'pmcid', 'full_text']]
    T = T.merge(S, on='gse', how='left')
    run.table('geo_paper_reconcile', T, note='per flagged GEO series: genetic finding, paper statement, class, counted in layer F')
    print(T['class'].value_counts().to_string()); print('counted F:', int(T.counted_F.sum()))
