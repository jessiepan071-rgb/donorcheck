"""Plan amendment 3 (notes/consequence_plan_2026-11-14.md, section E): Somalier and ntsm on the 106 library pairs of the random sample
whose discrepancy was confirmed on disjoint reads, at the first million spots of each library (Colab job tc_job.py disc, three batches of
whole series). Calls as in amendment 2: Somalier same person at relatedness >= 0.75, different at <= 0.25, otherwise unresolved, with and
without the 100-site minimum; ntsm its 'same' column at the default threshold. Endpoint: share of pairs whose call reproduces the audit's
genotype call. Usage: 45_tool_compare_disc.py <dir with tdc*/out/>"""
import sys, glob, json
from pathlib import Path
import pandas as pd
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata'); sys.path.insert(0, str(Path(__file__).parent))
from rdata.proj import Project
import figdata as F

D = Path(sys.argv[1]); P = Project(__file__)
CP = F.q(f"select gse, gsm_a, gsm_b, finding, first_sites from {F.GEO}_confirm_pairs where role = 'flagged' and grade like 'confirmed%'")
CP = CP[CP.gse.isin(F.q(f"select gse from {F.GEO}_series").gse)].copy()
CP['truth'] = CP.finding.map(lambda f: 'same' if 'same person' in f else 'different')
key = lambda a, b: tuple(sorted((a, b)))
CP['k'] = [key(a, b) for a, b in zip(CP.gsm_a, CP.gsm_b)]
som, nt, tm = [], [], []
for out in sorted(glob.glob(str(D / 'tdc*/out'))):
    s = pd.read_csv(f'{out}/somalier_disc.pairs.tsv', sep='\t'); s.columns = [c.lstrip('#') for c in s.columns]; som.append(s)
    n = pd.read_csv(f'{out}/ntsm_disc.tsv', sep='\t')
    n['sample1'] = n.sample1.map(lambda x: Path(x).stem); n['sample2'] = n.sample2.map(lambda x: Path(x).stem); nt.append(n)
    tm.append(pd.read_csv(f'{out}/disc_times.tsv', sep='\t'))
S = pd.concat(som); N = pd.concat(nt); TM = pd.concat(tm)
S['k'] = [key(a, b) for a, b in zip(S.sample_a, S.sample_b)]; N['k'] = [key(a, b) for a, b in zip(N.sample1, N.sample2)]
S = S.drop_duplicates('k').set_index('k'); N = N.drop_duplicates('k').set_index('k')
rows = []
for _, r in CP.iterrows():
    sr = S.loc[[r.k]].iloc[0] if r.k in S.index else None; nr = N.loc[[r.k]].iloc[0] if r.k in N.index else None
    rel = None if sr is None else float(sr.relatedness); n_s = None if sr is None else int(sr.n)
    som_nm = None if rel is None else ('same' if rel >= 0.75 else 'different' if rel <= 0.25 else None)
    som_min = som_nm if (n_s is not None and n_s >= 100) else None
    ntc = None if nr is None else ('same' if int(nr.same) == 1 else 'different')
    rows.append(dict(gse=r.gse, gsm_a=r.gsm_a, gsm_b=r.gsm_b, truth=r.truth, donorcheck_sites=int(r.first_sites),
                     somalier_relatedness=rel, somalier_sites=n_s, somalier_call=som_min, somalier_nomin_call=som_nm,
                     ntsm_score=None if nr is None else float(nr.score), ntsm_sites=None if nr is None else int(nr.n), ntsm_call=ntc))
R = pd.DataFrame(rows)
assert len(R) == 106 and R.somalier_relatedness.notna().all() and R.ntsm_call.notna().all(), 'every confirmed pair compared by both tools'
summ = []
for tool, col in (('Somalier', 'somalier_call'), ('Somalier, no site minimum', 'somalier_nomin_call'), ('ntsm', 'ntsm_call')):
    for truth in ('all', 'different', 'same'):
        d = R if truth == 'all' else R[R.truth == truth]
        summ.append(dict(tool=tool, truth=truth, pairs=len(d), called=int(d[col].notna().sum()), reproduced=int((d[col] == d.truth).sum())))
SU = pd.DataFrame(summ)
with P.run(__file__, params={'pairs': 106, 'depth': 1_000_000, 'somalier_same': 0.75, 'somalier_diff': 0.25, 'somalier_min_sites': 100}) as run:
    for out in sorted(g for g in glob.glob(str(D / 'tdc*')) if Path(g).is_dir()):
        run.input(f'colab:{Path(out).name}', path=str(Path(out) / 'colab_manifest.json'), note='tc_job.py disc batch')
    run.table('toolcmp_disc_pairs', R, note='Somalier and ntsm on the 106 confirmed discrepant pairs (amendment 3)')
    run.table('toolcmp_disc_summary', SU, note='pairs called and reproduced per tool and stated relation')
    run.table('toolcmp_disc_times', TM, note='seconds per library, disc batches')
print(SU.to_string(index=False))
print('median sites: donorcheck', R.donorcheck_sites.median(), 'Somalier', R.somalier_sites.median(), 'ntsm', R.ntsm_sites.median())
