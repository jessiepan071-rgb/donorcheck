"""GSE123604 downstream: how the two later benchmarks that reused this deposit met its labels (post hoc, 2026-11-23).

A. Amblard et al. 2025 (Genome Biol 26:429) built the in-silico dataset BrCL1 from four RNA reference profiles of this deposit
   (Zenodo 10.5281/zenodo.14024478, file BrCL1_rna.rds: columns cafs, lymphocytes, normal, tumor).
   1. Which deposited columns: correlation of each profile with the mean of the two deposited count-matrix columns titled pure
      for that type.
   2. What each profile contains: non-negative least squares on the read-defined line profiles (g123_in_reads_refs) over the
      3,000 genes most variable between the four lines (linear CPM), weights rescaled to sum to one.
   3. Profile-profile log-CPM correlation of the four BrCL1 profiles vs the four read-defined lines on the same genes.
B. Bhattacharya et al. 2021 (Nucleic Acids Res 49:e48, DeCompress) scored reference-free methods on this deposit (their Fig. 3C)
   against a baseline drawn from 1,000 random proportion matrices. We rebuild that baseline from the deposited and from the
   read-defined truth: uniform draws normalised to sum to one, or Dirichlet(1); all 40 libraries or the 32 mixtures; MSE
   as the mean squared difference, raw or after the best permutation of components (their mse.error with rand=TRUE).
Usage: 39_g123_reuse.py"""
import sys, subprocess, itertools, tempfile
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata'); sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
import numpy as np, pandas as pd
from scipy.optimize import nnls
from rdata.proj import Project
import g123lib as L

P = Project(__file__)
RDS = P.root / 'raw/g123/reuse/BrCL1_rna.rds'
DEP = L.CP / 'raw/audit/geo/records/GSE123604_all_samples_per_gene_counts.txt.gz'
TYPE2LINE = {'cafs': 'Hs 343.T', 'lymphocytes': 'Namalwa', 'normal': 'hTERT-HME1', 'tumor': 'MCF7'}
TYPE2KEY = {'cafs': 'caf', 'lymphocytes': 'namalwa', 'normal': 'hmec', 'tumor': 'mcf7'}
NTOP = 3000

with P.connect(read_only=True) as con:
    REF = con.execute("select * from g123_in_reads_refs").df().pivot(index='gene', columns='line', values='cpm')[L.LINES]
    DT = con.execute("select lib, line, fraction from g123_in_deposited_truth").df()
    RT = con.execute("select lib, line, fraction from g123_in_reads_truth").df()
    ROLE = dict(con.execute("select lib, role from g123_in_deposited_role").fetchall())

with P.run(__file__, params={'ntop': NTOP, 'null_draws': 1000, 'seed': 20261123}) as run:
    run.input('zenodo:14024478/BrCL1_rna.rds', path=str(RDS), url='https://zenodo.org/records/15835454/files/BrCL1_rna.rds',
              note='Amblard et al. 2025 BrCL1 RNA references')
    run.input('GSE123604_all_samples_per_gene_counts', path=str(DEP), note='deposited count matrix')
    with tempfile.TemporaryDirectory() as td:
        tsv = f'{td}/brcl1.tsv'
        subprocess.run(['Rscript', '-e', f'x<-readRDS("{RDS}"); write.table(x,"{tsv}",sep="\\t",quote=FALSE,col.names=NA)'], check=True)
        B = pd.read_csv(tsv, sep='\t', index_col=0)
    X = pd.read_csv(DEP, sep='\t', index_col=0).select_dtypes('number')

    # A1. which deposited columns
    g = B.index.intersection(X.index); bc = B.loc[g] / B.loc[g].sum() * 1e6; xc = X.loc[g] / X.loc[g].sum() * 1e6
    selx = np.log2(xc + 1).var(axis=1).sort_values(ascending=False).index[:NTOP]
    pure = [c for c in xc.columns if 'pure' in c.lower()]
    src = {}
    for t, k in TYPE2KEY.items():
        cols = [c for c in pure if k in c.lower()]
        src[t] = (', '.join(cols), float(np.corrcoef(np.log2(xc.loc[selx, cols].mean(axis=1) + 1), np.log2(bc.loc[selx, t] + 1))[0, 1]))
    # A2. content of each profile
    g = B.index.intersection(REF.index); bb = B.loc[g] / B.loc[g].sum() * 1e6; rr = REF.loc[g] / REF.loc[g].sum() * 1e6
    lv = np.log2(rr + 1); sel = lv.var(axis=1).sort_values(ascending=False).index[:NTOP]
    rows = []
    for t in bb.columns:
        w, _ = nnls(rr.loc[sel].values, bb.loc[sel, t].values); w = w / w.sum()
        fit_r = float(np.corrcoef(np.log2(bb.loc[sel, t] + 1), np.log2(rr.loc[sel].values @ w + 1))[0, 1])
        for line, x in zip(L.LINES, w):
            rows.append(dict(profile=t, stated_line=TYPE2LINE[t], line=line, fraction=float(x), fit_r=fit_r,
                             deposited_columns=src[t][0], r_mean_deposited_columns=src[t][1], genes=len(sel)))
    A = pd.DataFrame(rows)
    run.table('g123_reuse_brcl1', A, note='Amblard 2025 BrCL1 RNA references: source columns and read-defined content (NNLS, expression fractions)')
    print(A.pivot(index='profile', columns='line', values='fraction').round(2).to_string())
    print(A.drop_duplicates('profile')[['profile', 'fit_r', 'deposited_columns', 'r_mean_deposited_columns']].to_string(index=False))
    # A3. similarity between profiles
    cb = np.log2(bb.loc[sel] + 1).corr(); cl = lv.loc[sel].corr()
    pr = []
    for a, b in itertools.combinations(bb.columns, 2):
        pr.append(dict(profile_a=a, profile_b=b, r_brcl1=float(cb.loc[a, b]), line_a=TYPE2LINE[a], line_b=TYPE2LINE[b],
                       r_lines=float(cl.loc[TYPE2LINE[a], TYPE2LINE[b]])))
    C = pd.DataFrame(pr); run.table('g123_reuse_brcl1_corr', C, note='log-CPM correlation between BrCL1 profiles vs between the read-defined lines they are named for')
    print(C.round(3).to_string(index=False))

    # B. random-proportion baseline of DeCompress Fig. 3C
    rng = np.random.default_rng(20261123); perms = list(itertools.permutations(range(4)))
    def piv(d): return d.pivot(index='lib', columns='line', values='fraction')[L.LINES]
    out = []
    for truth, T in [('deposited', piv(DT)), ('reads', piv(RT))]:
        for subset in ['all', 'mixtures']:
            M = T.values if subset == 'all' else T.loc[[l for l in T.index if ROLE.get(l) == 'test']].values
            for gen in ['uniform', 'dirichlet']:
                raw, best = [], []
                for _ in range(1000):
                    R = rng.random(M.shape) if gen == 'uniform' else rng.dirichlet(np.ones(4), M.shape[0])
                    R = R / R.sum(1, keepdims=True)
                    raw.append(np.mean((R - M) ** 2)); best.append(min(np.mean((R[:, p] - M) ** 2) for p in perms))
                out.append(dict(truth=truth, subset=subset, libraries=M.shape[0], generator=gen,
                                null_mse_median=float(np.median(raw)), null_mse_bestperm_median=float(np.median(best))))
    N = pd.DataFrame(out); run.table('g123_reuse_null', N, note='random-proportion MSE baseline (DeCompress Fig. 3C red line) under deposited and read-defined truth')
    print(N.round(4).to_string(index=False))
