"""GSE123604 scored as deposited (plan notes/consequence_plan_2026-11-14.md, A3): the deposited count matrix, references = the two
libraries titled pure for each line, truth = the stated proportions, tests = the 32 libraries titled mixtures. Writes the inputs for
38_g123_methods.R, runs it, and stores the estimates. Usage: 37_g123_deposited.py <GSE123604 count matrix> <GEO family soft file>"""
import sys, subprocess
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
import pandas as pd
from rdata.proj import Project
CNT, SOFT = sys.argv[1:3]; P = Project(__file__)
KEY = {'tumor-mcf7': 'MCF7', 'cafs-hs_343.t': 'Hs 343.T', 'normal_breast-hmecs-htert': 'hTERT-HME1', 'lymphocytes-namalwa': 'Namalwa'}


def stated(soft):
    rows = []
    for b in open(soft).read().split('^SAMPLE = ')[1:]:
        g = b.split('\n')[0].strip(); t = next(l.split('= ', 1)[1] for l in b.splitlines() if l.startswith('!Sample_title'))
        for l in b.splitlines():
            if 'proportions:' in l:
                k, v = l.split('= ', 1)[1].split(' proportions: '); rows.append(dict(gsm=g, title=t, line=KEY[k], fraction=float(v) / 100))
    return pd.DataFrame(rows)


with P.run(__file__) as run:
    run.input('geo:GSE123604_counts', path=CNT, note='deposited per-gene count matrix (both runs per library)')
    run.input('geo:GSE123604_soft', path=SOFT, note='GEO family record: titles and stated proportions')
    ST = stated(SOFT); C = pd.read_csv(CNT, sep='\t', index_col=0); C = C.groupby(level=0).sum()
    t2g = dict(zip(ST.title, ST.gsm)); t2g['Lymphocytes-Namalwa_pure_2'] = t2g.get('Lymphocytes_Namalwa_pure_2')
    C.columns = [t2g[c] for c in C.columns]
    ex = C.reset_index().melt(id_vars=C.index.name or 'index', var_name='lib', value_name='count').rename(columns={C.index.name or 'index': 'gene'})
    ex = ex[ex['count'] > 0]
    pure = ST[(ST.fraction == 1)]
    role = pd.DataFrame([dict(lib=g, role='reference', line=pure.set_index('gsm').line.get(g)) if g in set(pure.gsm) else dict(lib=g, role='test', line=None)
                         for g in sorted(ST.gsm.unique())])
    run.table('g123_in_deposited_expr', ex, note='deposited counts, columns renamed to GSM by title')
    run.table('g123_in_deposited_role', role, note='references = libraries titled pure')
    run.table('g123_in_deposited_truth', ST.rename(columns={'gsm': 'lib'})[['lib', 'line', 'fraction']], note='stated proportions')
    run.table('g123_stated', ST, note='GEO titles and stated proportions')
subprocess.run(['Rscript', 'scripts/38_g123_methods.R', 'deposited'], check=True)
with P.run(__file__, params={'step': 'ingest method estimates'}) as run:
    run.table('g123_est_deposited', pd.read_csv('logs/g123_est_deposited.tsv', sep='\t'), note='method estimates, scored as deposited')
