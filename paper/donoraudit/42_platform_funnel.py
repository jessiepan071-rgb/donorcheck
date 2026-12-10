"""Funnel and protocols (plan notes/consequence_plan_2026-11-14.md, amendment 2, section E).
Protocol class of every library from its GEO sample record (extract and library-construction protocols, description, title,
characteristics); a series takes the class of most of its libraries. Funnel from the frame to testable series with the reason a
series is not testable. Per class: libraries, median panel sites at 1M reads, share of within-series stated pairs resolved.
Usage: 42_platform_funnel.py <dir of GEO sample records (GSEnnn.soft.txt)>"""
import sys, re
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata'); sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
from pathlib import Path
import pandas as pd
from rdata.proj import Project
import figdata as F
D = Path(sys.argv[1]); P = Project(__file__)
CLASSES = [('single-nucleus', r'single[- ]?nucle|snrna|\bnuclei\b|nuclear suspension|isolated nuclei'),
           ("10x 5'", r"(chromium|10x|10 x genomics).{0,80}5['’′]|5['’′].{0,40}(chromium|10x|v\(d\)j|vdj)|single cell 5|5 prime|5'-?(end )?(gene expression|ge\b)"),
           ("10x 3'", r"chromium|10x genomics|10 x genomics|\b10x\b|single cell 3|gemcode|cell ?ranger"),
           ('full-length (plate)', r'smart-?seq|smarter|fluidigm|\bc1\b|full[- ]length|quartz-?seq|flash-?seq'),
           ('other droplet or well', r'drop-?seq|indrop|seq-?well|rhapsody|cel-?seq|mars-?seq|microwell|split-?seq|sci-?rna|parse biosciences|evercode|scale bio|pipseq|fluent bio|icell8|singleron|gexscope|dnbelab|\bc4\b|hive\b|nanowell'),
           ('bulk RNA-seq', r'truseq|nebnext|rna library prep|poly\(?a\)?|rrna depletion|ribo-?zero|stranded mrna|kapa|total rna was|rneasy|trizol')]


def records(f):
    out, cur = {}, None
    for line in open(f, errors='ignore'):
        if line.startswith('^SAMPLE'): cur = line.split('=', 1)[1].strip(); out[cur] = []
        elif cur and line.startswith('!Sample_') and any(k in line for k in ('extract_protocol', 'library_construction', 'description', 'title', 'characteristics', 'source_name', 'data_processing')):
            out[cur].append(line.split('=', 1)[1].strip() if '=' in line else '')
    return {g: ' '.join(v).lower() for g, v in out.items()}


def klass(t):
    for k, rx in CLASSES:
        if re.search(rx, t): return k
    return 'not stated'


with P.run(__file__, params={'classes': [k for k, _ in CLASSES]}) as run:
    run.input('geo_sample_records', url=str(D), note='GEO sample records (brief text) of the random sample')
    rows = []
    for f in sorted(D.glob('GSE*.soft.txt')):
        for g, t in records(f).items(): rows.append(dict(gse=f.name.split('.')[0], gsm=g, protocol=klass(t)))
    PC = pd.DataFrame(rows).drop_duplicates('gsm')
    S = F.q(f"select gse, gsm, library, panel_dp8 from {F.GEO}_samples")
    S = S.merge(PC[['gsm', 'protocol']], on='gsm', how='left').fillna({'protocol': 'not stated'})
    ser_cls = S.groupby('gse').protocol.agg(lambda x: x.value_counts().index[0])
    Pr = F.q(f"select gse_a, gse_b, gsm_a, gsm_b, basis_a, basis_b, identity, nuclear, excluded from {F.GEO}_pairs where gse_a = gse_b")
    stated = Pr.basis_a.isin(['explicit', 'label', 'design']) & Pr.basis_b.isin(['explicit', 'label', 'design']) & ~Pr.excluded.fillna(False).astype(bool)
    Pr['stated'] = stated; Pr['resolved'] = Pr.identity.isin(['same', 'different'])
    Pr['protocol'] = Pr.gse_a.map(ser_cls)
    SE = F.q(f"select gse, evaluable, excluded_series from {F.GEO}_series")
    has_stated = Pr[Pr.stated].groupby('gse_a').size()
    L = F.q(f"select gse_a, \"D + confirmed on deeper reads\" as d from {F.GEO}_series_by_layer")
    testable_D = set(L[L.d.notna()].gse_a)
    def reason(r):
        if r.excluded_series: return 'excluded (not a human experiment)'
        if r.gse in testable_D: return 'testable'
        if r.evaluable: return 'removed by record review or genotype quality control'
        if r.gse not in has_stated.index: return 'no stated relation between libraries'
        return 'no stated pair resolvable at one million reads'
    SE['status'] = SE.apply(reason, axis=1); SE['protocol'] = SE.gse.map(ser_cls)
    funnel = SE.status.value_counts().rename_axis('status').reset_index(name='series')
    lib = S[S.library.isin(['single', 'mixed'])].groupby('protocol').agg(libraries=('gsm', 'size'), median_sites=('panel_dp8', 'median')).reset_index()
    pr = Pr[Pr.stated].groupby('protocol').agg(stated_pairs=('resolved', 'size'), resolved_share=('resolved', 'mean')).reset_index()
    ser = SE.groupby('protocol').agg(series=('gse', 'size'), testable=('status', lambda s: (s == 'testable').sum())).reset_index()
    BYP = ser.merge(lib, on='protocol', how='outer').merge(pr, on='protocol', how='outer')
    run.table('platform_samples', S[['gse', 'gsm', 'protocol', 'library', 'panel_dp8']], note='protocol class of every library of the random sample')
    run.table('funnel_series', SE[['gse', 'status', 'protocol']], note='status of every sampled series from the funnel')
    run.table('platform_summary', BYP, note='per protocol class: series, testable, libraries, median panel sites at 1M reads, stated pairs and share resolved')
    print(funnel.to_string(index=False)); print(BYP.to_string(index=False))
