"""What the discrepancies do to a study's design (additional analysis, 2026-11-13; defined after the endpoint results were seen).
For every evaluable series of the GEO-wide random sample and of the musculoskeletal record: stated donors vs genetically distinct
people among the analysed, non-pool, non-mixed samples whose donor structure the record states (explicit, label or design basis).
Genetic people = connected components of nuclear 'same' calls (mtDNA-only 'same' is not used: maternal relatives and cell lines
share mtDNA). A stated pair broken = stated same donor, called different people.
Reads cartprobe tables read-only; usage: 30_consequences.py [--tag after_sorted]"""
import sys
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
import duckdb, pandas as pd
from rdata.proj import Project

CP = '/Volumes/ResearchData/Claude/cartprobe/db/cartprobe.duckdb'
tag = sys.argv[sys.argv.index('--tag') + 1] if '--tag' in sys.argv else 'current'
P = Project(__file__)


def components(nodes, edges):
    parent = {n: n for n in nodes}
    def find(x):
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for a, b in edges:
        if a in parent and b in parent: parent[find(a)] = find(b)
    return {n: find(n) for n in nodes}


def per_series(con, pre):
    cl = con.execute(f"select gse, gsm, claim_donor, claim_basis, claim_pool from {pre}_claims").df()
    col = lambda t: set(con.execute(f"select column_name from information_schema.columns where table_name='{t}'").df().column_name)
    sm = con.execute(f"select gsm, gse, undeclared_mix{', excluded' if 'excluded' in col(pre + '_samples') else ''} from {pre}_samples").df()
    pr = con.execute(f"select gse_a, gsm_a, gse_b, gsm_b, claimed, identity, finding{', excluded' if 'excluded' in col(pre + '_pairs') else ''} from {pre}_pairs").df()
    if 'excluded' not in sm: sm['excluded'] = None
    if 'excluded' not in pr: pr['excluded'] = False
    se = con.execute(f"select gse, evaluable, identity_discrepancy from {pre}_series").df()
    s = sm.merge(cl[['gsm', 'claim_donor', 'claim_basis', 'claim_pool']], on='gsm', how='left')
    keep = s[(~s.claim_pool.fillna(False).astype(bool)) & (~s.undeclared_mix.fillna(False).astype(bool))
             & (s.excluded.isna() | (s.excluded.astype(str).isin(['', 'False', 'None', 'nan'])))
             & s.claim_basis.isin(['explicit', 'label', 'design']) & s.claim_donor.notna()]
    same = pr[(pr.gse_a == pr.gse_b) & (pr.identity == 'same') & (~pr.excluded.fillna(False).astype(bool))]
    broken = pr[(pr.gse_a == pr.gse_b) & (pr.finding == 'stated same, different people') & (~pr.excluded.fillna(False).astype(bool))]
    rows = []
    for g, d in keep.groupby('gse'):
        nodes = list(d.gsm); comp = components(nodes, zip(same[same.gse_a == g].gsm_a, same[same.gse_a == g].gsm_b))
        d = d.assign(person=d.gsm.map(comp))
        stated = d.claim_donor.nunique(); people = d.person.nunique()
        merged = sum(1 for _, x in d.groupby('person') if x.claim_donor.nunique() > 1)     # people carrying >1 stated donor label
        split = sum(1 for _, x in d.groupby('claim_donor') if x.person.nunique() > 1)      # stated donors spread over >1 person
        b = broken[(broken.gse_a == g) & broken.gsm_a.isin(nodes) & broken.gsm_b.isin(nodes)]
        rows.append(dict(gse=g, samples=len(d), stated_donors=stated, genetic_people_min=people, donor_labels_merged=merged,
                         donors_split=split, broken_stated_pairs=len(b)))
    out = pd.DataFrame(rows).merge(se, on='gse', how='left')
    out['set'] = pre
    return out


with P.run(__file__, params={'tag': tag, 'source': CP, 'same_edges': "identity == 'same' (nuclear)", 'claim_basis': 'explicit, label, design'}) as run:
    run.input('cartprobe_audit_tables', path=CP, note='audit_geo_* and audit_full_* tables (read-only)')
    con = duckdb.connect(CP, read_only=True)
    T = pd.concat([per_series(con, 'audit_geo'), per_series(con, 'audit_full')], ignore_index=True)
    T['tag'] = tag
    run.table(f'consequence_series_{tag}', T, note='per series: stated donors vs genetically distinct people (nuclear same-person components), merged labels, split donors, broken stated pairs')
    for s, d in T[T.evaluable.fillna(False).astype(bool)].groupby('set'):
        f = d[d.identity_discrepancy.fillna(False).astype(bool)]
        print(s, 'evaluable', len(d), '| with discrepancy', len(f), '| stated donors in those', int(f.stated_donors.sum()),
              '-> genetic people', int(f.genetic_people_min.sum()), '| merged-label people', int(f.donor_labels_merged.sum()),
              '| split donors', int(f.donors_split.sum()), '| broken pairs', int(f.broken_stated_pairs.sum()))
    print(T.sort_values('broken_stated_pairs', ascending=False).head(12).to_string(index=False))
