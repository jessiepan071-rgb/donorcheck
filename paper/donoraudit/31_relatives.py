"""Same person or first-degree relative? (additional analysis, 2026-11-13, defined after the endpoint results were seen.)
Parent-offspring pairs share an allele at every site, so like a single person they show no opposite homozygotes. They differ from one
person at sites where one library is heterozygous and the other homozygous. For every within-series pair called the same person (GEO
random sample and musculoskeletal record), and for reference sets (different people; pairs at intermediate opposite-homozygote rates of
1-5%, the range of siblings and second-degree relatives), this computes the het/hom discordance:
  sites covered >= 15 reads in both libraries, at least one library heterozygous (alt fraction 0.2-0.8);
  discordant = one heterozygous and the other homozygous (alt fraction <= 0.02 or >= 0.98).
Reads fingerprints (npz) and pair calls from cartprobe read-only. Usage: 31_relatives.py [--tag current]"""
import sys
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
from pathlib import Path
import duckdb, numpy as np, pandas as pd
from rdata.proj import Project

CP = Path('/Volumes/ResearchData/Claude/cartprobe'); DB = CP / 'db/cartprobe.duckdb'
DIRS = [CP / 'raw/audit/geo/fp', CP / 'raw/audit/fpfull', CP / 'raw/audit/geo/fp_sorted', CP / 'raw/audit/fp_sorted']
tag = sys.argv[sys.argv.index('--tag') + 1] if '--tag' in sys.argv else 'current'
GEOP = sys.argv[sys.argv.index('--geo') + 1] if '--geo' in sys.argv else 'audit_geo'
MSKP = sys.argv[sys.argv.index('--msk') + 1] if '--msk' in sys.argv else 'audit_full'
DP, HET_LO, HET_HI, HOM = 15, 0.2, 0.8, 0.02
P = Project(__file__)
_cache = {}


def fp(gsm):
    if gsm not in _cache:
        f = next((d / f'{gsm}.npz' for d in DIRS if (d / f'{gsm}.npz').exists()), None)
        if f is None: _cache[gsm] = None
        else:
            z = np.load(f); _cache[gsm] = (z['nuc_idx'], z['nuc_ref'], z['nuc_alt'])
    return _cache[gsm]


def discord(a, b):
    A, B = fp(a), fp(b)
    if A is None or B is None: return dict(sites_het=0, discordant=0, het_hom=np.nan)
    ia, ra, aa = A; ib, rb, ab = B
    common, xa, xb = np.intersect1d(ia, ib, return_indices=True)
    da, db_ = ra[xa] + aa[xa], rb[xb] + ab[xb]; ok = (da >= DP) & (db_ >= DP)
    fa, fb = aa[xa][ok] / da[ok], ab[xb][ok] / db_[ok]
    ha, hb = (fa >= HET_LO) & (fa <= HET_HI), (fb >= HET_LO) & (fb <= HET_HI)
    oa, ob = (fa <= HOM) | (fa >= 1 - HOM), (fb <= HOM) | (fb >= 1 - HOM)
    n = int((ha | hb).sum()); d = int(((ha & ob) | (hb & oa)).sum())
    return dict(sites_het=n, discordant=d, het_hom=d / n if n else np.nan)


with P.run(__file__, params=dict(tag=tag, depth=DP, het=[HET_LO, HET_HI], hom=HOM)) as run:
    run.input('cartprobe_pairs', path=str(DB), note='audit_geo_pairs, audit_full_pairs (read-only)')
    con = duckdb.connect(str(DB), read_only=True)
    rows = []
    for pre, s in ((GEOP, "geo"), (MSKP, "msk")):
        pr = con.execute(f"select gse_a, gsm_a, gse_b, gsm_b, claimed, opp_rate, nuc_sites, identity, finding from {pre}_pairs").df()
        within = pr[pr.gse_a == pr.gse_b]
        same = within[within.identity == 'same'].assign(ref='called same person')
        inter = within[(within.opp_rate >= 0.01) & (within.opp_rate < 0.05) & (within.nuc_sites >= 300)].assign(ref='rate 1-5% (relatives range)')
        diff = within[(within.identity == 'different') & (within.opp_rate >= 0.05)].sample(n=min(400, len(within)), random_state=20261113).assign(ref='different people (rate >= 5%)')
        for _, r in pd.concat([same, inter, diff]).iterrows():
            rows.append(dict(set=s, gse=r.gse_a, gsm_a=r.gsm_a, gsm_b=r.gsm_b, claimed=r.claimed, opp_rate=r.opp_rate, nuc_sites=r.nuc_sites,
                             identity=r.identity, finding=r.finding, ref=r.ref, **discord(r.gsm_a, r.gsm_b)))
    T = pd.DataFrame(rows)
    run.table(f'relatives_hethom_{tag}', T, note='het/hom discordance for same-person calls and reference sets (parent-offspring check)')
    print(T.groupby(['set', 'ref']).het_hom.describe(percentiles=[.05, .5, .95]).round(3).to_string())
    f = T[T.finding.fillna('').str.contains('stated different, same person')]
    print('\nflagged "stated different, same person" pairs:'); print(f[['set', 'gse', 'gsm_a', 'gsm_b', 'opp_rate', 'sites_het', 'het_hom']].to_string(index=False))
