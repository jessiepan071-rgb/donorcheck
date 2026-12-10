"""Tool comparison (plan notes/consequence_plan_2026-11-14.md, amendment 2, section C): donorcheck, Somalier and ntsm against the
record's stated relation of every within-series pair, at 250k, 500k and 1M reads.
Calls: donorcheck identity same / different (its unchanged rules; 'same (mtDNA only)', 'conflict' and 'unresolved' = not called);
Somalier same at relatedness >= 0.75, different at <= 0.25, otherwise or with n < 100 shared sites not called; ntsm its own 'same'
call with its default thresholds, not called when it reports too little coverage.
Usage: 44_tool_compare.py <dir with dc_<d>.pairs.tsv, somalier_<d>.pairs.tsv, ntsm_<d>.tsv, times_<batch>.tsv, somalier_times_<batch>.tsv> <libs.tsv>"""
import sys
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata'); sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
from pathlib import Path
import numpy as np, pandas as pd
from rdata.proj import Project
import figdata as F
D, LIBS = Path(sys.argv[1]), sys.argv[2]; P = Project(__file__)
DEPTHS = [250000, 500000, 1000000]
lib = pd.read_csv(LIBS, sep='\t')
cl = F.q("select gsm, claim_donor from audit_geo_claims")
lib = lib.merge(cl, left_on='sample', right_on='gsm', how='left')
truth = []
for g, d in lib.groupby('gse'):
    s = list(d.itertuples())
    for i in range(len(s)):
        for j in range(i + 1, len(s)):
            a, b = sorted((s[i].sample, s[j].sample))
            truth.append(dict(gse=g, protocol=s[i].protocol, a=a, b=b, truth='same' if s[i].claim_donor == s[j].claim_donor else 'different'))
T = pd.DataFrame(truth)


def key(x, y):
    return tuple(sorted((str(x), str(y))))


SITES = {}                                                       # (tool, depth) -> {pair: shared informative sites}


def calls_dc(dp):
    p = pd.read_csv(D / f'dc_{dp}.pairs.tsv', sep='\t')
    SITES[('donorcheck', dp)] = {key(r.sample_a, r.sample_b): r.nuc_sites for r in p.itertuples()}
    return {key(r.sample_a, r.sample_b): (r.identity if r.identity in ('same', 'different') else 'none') for r in p.itertuples()}


def calls_som(dp, minimum=100):
    f = D / f'somalier_{dp}.pairs.tsv'
    if not f.exists(): return {}
    p = pd.read_csv(f, sep='\t'); p.columns = [c.lstrip('#') for c in p.columns]
    SITES[('Somalier', dp)] = {key(r.sample_a, r.sample_b): r.n for r in p.itertuples()}
    out = {}
    for r in p.itertuples():
        c = 'none' if r.n < max(minimum, 1) else ('same' if r.relatedness >= 0.75 else 'different' if r.relatedness <= 0.25 else 'none')
        out[key(r.sample_a, r.sample_b)] = c
    return out


def calls_som_nomin(dp):                                         # additional analysis, not in the plan: no shared-site minimum
    return calls_som(dp, minimum=0)


def calls_ntsm(dp):
    f = D / f'ntsm_{dp}.tsv'
    if not f.exists() or f.stat().st_size == 0: return {}
    p = pd.read_csv(f, sep='\t')
    cols = {c.lower(): c for c in p.columns}
    s1, s2 = cols.get('sample1', p.columns[0]), cols.get('sample2', p.columns[1])
    out = {}
    for _, r in p.iterrows():
        a, b = Path(str(r[s1])).name.replace('.txt', ''), Path(str(r[s2])).name.replace('.txt', '')
        low = any(str(r[c]).strip() not in ('', '0', 'nan', 'False') for k, c in cols.items() if 'low' in k and 'cov' in k)
        same = str(r[cols['same']]).strip() in ('1', 'True', 'true') if 'same' in cols else None
        out[key(a, b)] = 'none' if (low or same is None) else ('same' if same else 'different')
    SITES[('ntsm', dp)] = {key(Path(str(r[s1])).name.replace('.txt', ''), Path(str(r[s2])).name.replace('.txt', '')): r['n'] for _, r in p.iterrows()}
    return out


rows, per = [], []
for dp in DEPTHS:
    for tool, fn in (('donorcheck', calls_dc), ('Somalier', calls_som), ('ntsm', calls_ntsm), ('Somalier, no site minimum', calls_som_nomin)):
        C = fn(dp)
        if not C: continue
        t = T.copy(); t['call'] = [C.get((r.a, r.b), 'none') for r in t.itertuples()]
        t['called'] = t.call != 'none'; t['agree'] = t.called & (t.call == t.truth)
        sk = SITES.get((tool.split(',')[0], dp), {}); t['shared_sites'] = [sk.get((r.a, r.b), np.nan) for r in t.itertuples()]
        per.append(t.assign(tool=tool, depth=dp))
        for prot, d in [('all', t)] + list(t.groupby('protocol')):
            rows.append(dict(tool=tool, depth=dp, protocol=prot, pairs=len(d), called=int(d.called.sum()), called_share=d.called.mean(),
                             agree=int(d.agree.sum()), agree_share=(d.agree.sum() / d.called.sum()) if d.called.sum() else np.nan,
                             same_pairs=int((d.truth == 'same').sum()), same_called=int((d.called & (d.truth == 'same')).sum()),
                             same_agree=int((d.agree & (d.truth == 'same')).sum()), median_sites=float(d.shared_sites.median()),
                             min_sites=float(d.shared_sites.min()), max_sites=float(d.shared_sites.max())))
R = pd.DataFrame(rows); PP = pd.concat(per)
tx = pd.concat([pd.read_csv(f, sep='\t') for f in D.glob('times_*.tsv')])            # donorcheck (mapping + fingerprint) and ntsm (counting)
ts = pd.concat([pd.read_csv(f, sep='\t') for f in D.glob('somalier_times_*.tsv')])   # Somalier: mapping + extraction
tm = pd.concat([tx.assign(tool='donorcheck', seconds=tx.donorcheck_s)[['sample', 'depth', 'tool', 'seconds']],
                tx.assign(tool='ntsm', seconds=tx.ntsm_s)[['sample', 'depth', 'tool', 'seconds']],
                ts[ts.ok.astype(str) == 'True'].assign(tool='Somalier', seconds=ts.map_s + ts.somalier_extract_s)[['sample', 'depth', 'tool', 'seconds']]])
print(tm.groupby(['tool', 'depth']).seconds.median().unstack().round(1).to_string())
with P.run(__file__, params={'somalier': 'same >= 0.75, different <= 0.25, n >= 100 (plan); no site minimum as an additional analysis', 'ntsm': 'default thresholds'}) as run:
    run.table('toolcmp_summary', R, note='per tool x depth x protocol: pairs, called, agreement with the record')
    run.table('toolcmp_pairs', PP, note='every within-series pair: truth (record) and each tool call')
    run.table('toolcmp_times', tm, note='seconds per library and depth on one 8-vCPU machine; donorcheck and Somalier include mapping')
    print(R[R.protocol == 'all'].to_string(index=False))
    print(R[(R.depth == 1000000) & (R.protocol != 'all')][['tool', 'protocol', 'pairs', 'called_share', 'agree_share']].to_string(index=False))
