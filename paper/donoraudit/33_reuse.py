"""How far the audited series have travelled (additional analysis, 2026-11-13, defined after the endpoint results were seen).
For every evaluable series (random GEO sample at the confirmed layer; musculoskeletal record), Europe PMC is searched for the accession
in titles, abstracts and open full texts. Papers linked to the series in GEO (its own publications) are removed; where GEO links none, the earliest
indexed mention is taken as the series' own paper. The rest are reuses.
Open full texts only: the counts are lower bounds. Usage: 33_reuse.py"""
import os, sys, json, subprocess, time, urllib.parse
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
from pathlib import Path
import pandas as pd
from rdata.proj import Project
sys.path.insert(0, str(Path(__file__).parent)); import figdata as F

P = Project(__file__)
KEY = subprocess.run(['apikeys', 'get', 'NCBI_API_KEY'], capture_output=True, text=True).stdout.strip()


def get(url, need=None, tries=8):
    for t in range(tries):
        r = subprocess.run(['ncurl', '-s', '--max-time', '60', url], capture_output=True, text=True)
        if r.returncode == 0 and r.stdout.strip().startswith('{'):
            d = json.loads(r.stdout)
            if need is None or need in d: return d
        time.sleep(5 * (t + 1))
    raise RuntimeError(f'no JSON from {url[:80]}')


def own_pmids_all(gses):
    """PubMed IDs linked to each series in GEO (GDS uid of GSEnnn is 200000000 + nnn); esummary in batches of 100."""
    out = {}
    for i in range(0, len(gses), 100):
        b = gses[i:i + 100]; ids = ','.join(str(200000000 + int(g[3:])) for g in b)
        r = get(f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id={ids}&retmode=json&api_key={KEY}')['result']
        for u in r['uids']:
            acc = r[u].get('accession', 'GSE' + str(int(u) - 200000000))
            out[acc] = {str(x) for x in r[u].get('pubmedids', [])}
    missing = [g for g in gses if g not in out]
    if missing: raise RuntimeError(f'GEO summaries missing for {missing[:5]}')
    return out


CACHE = Path(os.environ.get('REUSE_CACHE', '/tmp/donoraudit_reuse_cache.jsonl'))


def mentions(gse):
    if CACHE.exists():
        for line in CACHE.read_text().splitlines():
            r = json.loads(line)
            if r['gse'] == gse: return [tuple(x) for x in r['m']]
    out, cursor = [], '*'
    while True:
        d = get('https://www.ebi.ac.uk/europepmc/webservices/rest/search?' + urllib.parse.urlencode(
            dict(query=f'"{gse}"', format='json', pageSize=1000, resultType='lite', cursorMark=cursor)), need='resultList')
        out += [(str(x.get('pmid', '')), x.get('pubYear'), x.get('source')) for x in d['resultList']['result']]
        nxt = d.get('nextCursorMark')
        if not nxt or nxt == cursor or not d['resultList']['result']: break
        if len(d['resultList']['result']) < 1000: break
        cursor = nxt
    with open(CACHE, 'a') as fh: fh.write(json.dumps({'gse': gse, 'm': out}) + '\n')
    return out


with P.run(__file__, params={'source': 'Europe PMC REST (titles, abstracts, open full texts)', 'own': 'GEO-linked PubMed IDs removed'}) as run:
    ev_geo = F.q(f"select gse_a as gse from {F.GEO}_series_by_layer where \"D + confirmed on deeper reads\" is not null")
    disc_geo = set(F.q(f"select gse_a from {F.GEO}_series_by_layer where \"D + confirmed on deeper reads\"").gse_a)
    msk = F.q(f"select gse, evaluable, identity_discrepancy from {F.MSK}_series where evaluable")
    todo = [('geo', g) for g in ev_geo.gse] + [('msk', g) for g in msk.gse]
    own = own_pmids_all(sorted({g for _, g in todo})); print('GEO links read', len(own), flush=True)
    def one(sg):
        st, g = sg; m = mentions(g); o = set(own[g]); presumed = ''
        if not o:                                           # no paper linked in GEO: the earliest indexed mention is taken as the series' own paper
            first = sorted((int(y or 9999), p) for p, y, s in m if p)
            if first: presumed = first[0][1]; o = {presumed}
        reuse = [(p, y) for p, y, s in m if p and p not in o]
        return dict(papers=[(p, y) for p, y in reuse], set=st, gse=g, own_pmids=';'.join(sorted(own[g])), presumed_own=presumed, hits=len(m), reuses=len(reuse),
                    reuse_pmids=';'.join(sorted(p for p, _ in reuse)), first_reuse_year=min((int(y) for _, y in reuse if y), default=None))
    rows = []
    with ThreadPoolExecutor(3) as ex:
        for k, r in enumerate(ex.map(one, todo), 1):
            rows.append(r)
            if k % 25 == 0: print(k, 'of', len(todo), flush=True)
    PP = pd.DataFrame([dict(set=r['set'], gse=r['gse'], pmid=pm, year=int(y) if y else None) for r in rows for pm, y in r['papers']])
    T = pd.DataFrame([{k: v for k, v in r.items() if k != 'papers'} for r in rows])
    T['discrepancy'] = [(g in disc_geo) if s == 'geo' else bool(msk.set_index('gse').identity_discrepancy.get(g, False)) for s, g in zip(T['set'], T.gse)]
    PP['discrepancy'] = PP.gse.map(dict(zip(T.gse, T.discrepancy)))
    run.table('reuse_papers', PP, note='one row per later paper citing an evaluable series by accession (own papers removed)')
    run.table('reuse_series', T, note='Europe PMC mentions of each evaluable series accession, own GEO-linked papers removed (lower bound)')
    print(T.groupby(['set', 'discrepancy']).agg(series=('gse', 'size'), reused=('reuses', lambda x: (x > 0).sum()), papers=('reuses', 'sum')).to_string())
    print(T[T.discrepancy & (T.reuses > 0)][['set', 'gse', 'reuses', 'first_reuse_year']].to_string(index=False))
