"""GSE199280 (anterior cruciate ligament repair): the injured-versus-healthy contrast as stated and as the reads show
(additional analysis; plan notes/consequence_plan_2026-11-14.md, section B, written before this was run).
Deposited 10x matrices -> cells with >= 200 genes and < 20% mitochondrial counts -> pseudobulk per library (all cells; COL1A1+ cells)
-> rdata table gse199280_pseudobulk; edgeR is run by 35b_gse199280_edger.R on that table.
Usage: 35_gse199280_contrast.py <dir with GSM*_matrix.mtx.gz, *_features.tsv.gz, *_barcodes.tsv.gz>"""
import sys, glob, gzip
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
from pathlib import Path
import numpy as np, pandas as pd
from scipy import sparse
from rdata.proj import Project
D = Path(sys.argv[1]); P = Project(__file__)
LIB = {'GSM5968653': ('healthy', 'Healthy donor 1'), 'GSM5968654': ('healthy', 'Healthy donor 2'), 'GSM5968655': ('healthy', 'Healthy donor 3'),
       'GSM5968656': ('injured', 'Injured, 1 week'), 'GSM5968657': ('injured', 'Injured, 2 weeks'), 'GSM5968658': ('injured', 'Injured, 6 months')}
with P.run(__file__, params={'min_genes': 200, 'max_mito': 0.2, 'fibro_marker': 'COL1A1>0'}) as run:
    rows, cells = [], []
    for g in sorted(LIB):
        mtx = glob.glob(str(D / f'{g}_*_matrix.mtx.gz'))[0]; run.input(f'geo:{g}', path=mtx, note='deposited 10x matrix')
        feat = pd.read_csv(mtx.replace('matrix.mtx', 'features.tsv'), sep='\t', header=None)
        m = pd.read_csv(mtx, sep=' ', comment='%', header=None, skiprows=1, engine='c', dtype={0: np.int32, 1: np.int32, 2: np.float32})
        with gzip.open(mtx, 'rt') as f:
            for line in f:
                if not line.startswith('%'): ng, nc, _ = map(int, line.split()); break
        m = m.iloc[1:] if m.iloc[0, 0] == ng and m.iloc[0, 1] == nc else m
        X = sparse.csc_matrix((m[2].values, (m[0].values - 1, m[1].values - 1)), shape=(ng, nc))
        sym = feat[1].astype(str).values
        mito = np.isin(np.arange(ng), np.where(pd.Series(sym).str.upper().str.startswith('MT-'))[0])
        tot = np.asarray(X.sum(0)).ravel(); ngen = np.asarray((X > 0).sum(0)).ravel(); mt = np.asarray(X[mito].sum(0)).ravel() / np.maximum(tot, 1)
        keep = (ngen >= 200) & (mt < 0.2); Xk = X[:, keep]
        col1 = np.where(sym == 'COL1A1')[0][0]; fib = np.asarray(Xk[col1].todense()).ravel() > 0
        pb_all = np.asarray(Xk.sum(1)).ravel(); pb_fib = np.asarray(Xk[:, fib].sum(1)).ravel()
        for s, a, b in zip(sym, pb_all, pb_fib): rows.append((g, s, a, b))
        cells.append(dict(gsm=g, condition=LIB[g][0], label=LIB[g][1], barcodes=nc, cells_kept=int(keep.sum()), fibroblast_like=int(fib.sum()),
                          median_genes=float(np.median(ngen[keep]))))
        print(cells[-1], flush=True)
    PB = pd.DataFrame(rows, columns=['gsm', 'gene', 'all_cells', 'col1a1_cells']).groupby(['gsm', 'gene'], as_index=False).sum()
    run.table('gse199280_pseudobulk', PB, note='pseudobulk counts per library (all kept cells; COL1A1+ cells)')
    run.table('gse199280_cells', pd.DataFrame(cells), note='cells per library after QC')
