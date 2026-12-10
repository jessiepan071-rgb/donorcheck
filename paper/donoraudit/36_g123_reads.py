"""GSE123604: bring the Colab read pass into the project (plan notes/consequence_plan_2026-11-14.md, A1).
Per run: salmon transcript counts -> gene counts (GENCODE v46 transcript-to-gene map, transcript version ignored), panel fingerprint (npz).
Every run must report status ok and the spot count listed in SRA. Usage: 36_g123_reads.py TX2GENE FETCHED_DIR [FETCHED_DIR ...]"""
import sys, json, shutil
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
from pathlib import Path
import pandas as pd
from rdata.proj import Project
TX, DIRS = sys.argv[1], [Path(d) for d in sys.argv[2:]]
P = Project(__file__); FP = P.root / 'raw/g123/fp'; FP.mkdir(parents=True, exist_ok=True)
t2g = pd.read_csv(TX, sep='\t', header=None, names=['tx', 'gene', 'type']).drop_duplicates('tx').set_index('tx').gene
with P.run(__file__, params={'tx2gene': 'GENCODE v46 (transcript version ignored)'}) as run:
    man, cnt, quant, fp = {}, [], {}, {}
    for d in DIRS:                      # a run's salmon pass and its fingerprint may come from different batches (standard machines: salmon only)
        out = d / 'out' if (d / 'out').exists() else d
        cm = d / 'colab_manifest.json'
        if cm.exists(): run.input(f'colab:{d.name}', path=str(cm), note='Colab job manifest (machine, script hash, outputs)')
        for f in sorted(out.glob('manifest_SRR*.json')):
            m = json.load(open(f)); r = m['run']; prev = man.get(r, {})
            man[r] = {**prev, **{k: v for k, v in m.items() if v is not None and k != 'status'}, 'batch_' + ('fp' if m.get('mode') == 'fp-only' else 'salmon'): d.name}
        for q in out.glob('quant/SRR*.sf.gz'): quant[q.name.split('.')[0]] = q
        for z in out.glob('fp/SRR*.npz'): fp[z.stem] = z
    for r, m in man.items():
        m['status'] = 'ok' if r in quant and r in fp else 'incomplete: ' + ('' if r in quant else 'no salmon ') + ('' if r in fp else 'no fingerprint')
        if m['status'] != 'ok': continue
        q = pd.read_csv(quant[r], sep='\t'); q['gene'] = q.Name.str.split('.').str[0].map(t2g)
        m['salmon_reads_unmapped_tx2gene'] = float(q.loc[q.gene.isna(), 'NumReads'].sum())
        g = q.dropna(subset=['gene']).groupby('gene').NumReads.sum()
        cnt.append(pd.DataFrame(dict(run=r, gsm=m['gsm'], gene=g.index, count=g.values)))
        shutil.copy(fp[r], FP / f'{r}.npz')
    man = list(man.values())
    M = pd.DataFrame([{k: (json.dumps(v) if isinstance(v, (dict, list)) else v) for k, v in m.items()} for m in man])
    bad = M[(M.status != 'ok') | (M.spots_seen != M.spots_n) | (M.spots_n != M.spots_listed)]
    print(len(M), 'runs;', len(bad), 'not complete')
    if len(bad): print(bad[['run', 'gsm', 'status']])
    run.table('g123_reads_runs', M, note='one row per SRA run of GSE123604: spots, salmon mapping, timings')
    run.parquet('g123_reads_genecounts', pd.concat(cnt), note='salmon gene counts per run (GENCODE v44 index, v46 gene names)')
    run.input('g123_fp_dir', url=str(FP), note='panel fingerprints of every run (about 4M hash-selected reads)')
