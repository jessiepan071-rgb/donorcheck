"""Fetch the full GEO family records (SOFT, text) of every series in the random sample, to classify each library's protocol
(additional analysis requested in review, 2026-11-14). Usage: 41_platform_fetch.py <series list> <out dir>"""
import sys, subprocess, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
L, OUT = sys.argv[1], Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
gses = [l.strip() for l in open(L) if l.strip()]
def one(g):
    f = OUT / f'{g}.soft.txt'
    if f.exists() and f.stat().st_size > 2000: return g, 'cached'
    for t in range(5):
        r = subprocess.run(['ncurl', '-s', '-m', '120', '-o', str(f), f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=gsm&form=text&view=brief'])
        if r.returncode == 0 and f.exists() and f.stat().st_size > 2000 and b'^SAMPLE' in f.read_bytes()[:5000]: return g, 'ok'
        time.sleep(5 * (t + 1))
    return g, 'failed'
with ThreadPoolExecutor(10) as ex:
    res = list(ex.map(one, gses))
print(sum(s != 'failed' for _, s in res), 'of', len(res), 'fetched;', [g for g, s in res if s == 'failed'][:10])
