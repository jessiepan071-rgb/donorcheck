"""GSE123604: what each library contains, read from its own reads (plan notes/consequence_plan_2026-11-14.md, A1-A2, A4).
1. Each run against the complete-run CCLE references and against the other run of its library (are the two runs one sample?).
2. Library = both runs. Components: MCF7, Hs 343.T and Namalwa from CCLE; hTERT-HME1 (no CCLE run) from libraries that match no reference.
   A first unweighted fit finds the libraries that are a single component (>= 95% one line).
3. Final model for an RNA mixture (g123lib.fit_mixture): alt fraction = sum_k w_k E_ks F_ks / sum_k w_k E_ks, with F (alt fraction) and E
   (site depth per panel read, i.e. relative expression at the site) taken from the single-component libraries of this experiment.
   Each single-component library is fitted with references built from the other libraries of its line (leave one out).
4. Validation: in-silico mixtures at the 32 stated proportion vectors, built from one single-component library per line by binomial
   thinning, fitted with references from the other library of each line.
5. Inputs for the 'reads' scoring of 38_g123_methods.R, the 'reads_titles' sensitivity scoring, and the deposit-consistency table.
Usage: 37b_g123_composition.py <GSE123604 deposited count matrix>"""
import sys, subprocess
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata'); sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
import numpy as np, pandas as pd
from rdata.proj import Project
import g123lib as L
P = Project(__file__); FP = P.root / 'raw/g123/fp'; rng = np.random.default_rng(20261114)
with P.connect(read_only=True) as con:
    RUNS = con.execute("select run, gsm from g123_reads_runs where status = 'ok'").df()
    ST = con.execute("select * from g123_stated").df()
    GC = con.execute("select * from g123_reads_genecounts").df()
title = ST.drop_duplicates('gsm').set_index('gsm').title
stated = ST.pivot(index='gsm', columns='line', values='fraction')[L.LINES]

with P.run(__file__, params={'single_component': 0.95, 'min_dp': 8, 'seed': 20261114}) as run:
    R = {k: L.counts([p]) for k, p in L.REFS.items()}
    rp = {r: L.counts([FP / f'{r}.npz']) for r in RUNS.run}
    # 1. runs: nearest reference and agreement with the partner run
    ri = []
    for g, d in RUNS.groupby('gsm'):
        rs = sorted(d.run)
        for r in rs:
            rates = {k: L.opp_rate(rp[r], R[k]) for k in R}
            best = min(rates, key=lambda k: rates[k][0] if np.isfinite(rates[k][0]) else 9)
            other = [x for x in rs if x != r]
            pr, ps = L.opp_rate(rp[r], rp[other[0]]) if other else (np.nan, 0)
            ri.append(dict(gsm=g, title=title[g], run=r, het_frac=L.het_frac(rp[r]), nearest_ccle=best, rate_nearest=rates[best][0],
                           sites_nearest=rates[best][1], partner_run=other[0] if other else None, rate_partner=pr, sites_partner=ps))
    RI = pd.DataFrame(ri); run.table('g123_runs_identity', RI, note='each run vs CCLE references and vs the other run of its library')
    print(RI.groupby('gsm').rate_partner.max().describe().to_string())
    lib = {g: L.counts([FP / f'{r}.npz' for r in d.run]) for g, d in RUNS.groupby('gsm')}
    gsms = sorted(lib)
    # 2. hTERT-HME1 candidates and the first, unweighted fit
    noref = [g for g in gsms if min(L.opp_rate(lib[g], R[k])[0] for k in R) > 0.02]
    print('libraries matching no CCLE reference:', noref)
    R0 = dict(R); R0['hTERT-HME1'] = L.counts([FP / f'{r}.npz' for r in RUNS[RUNS.gsm.isin(noref)].run])
    def prof(C):
        F = np.vstack([C[k][1] / np.maximum(C[k][0] + C[k][1], 1) for k in L.LINES]); D = np.vstack([C[k][0] + C[k][1] for k in L.LINES])
        E = (D + 0.5) / D.sum(1, keepdims=True) * D.shape[1]; F[D < 8] = np.nan; return F, E, D
    F0, _, D0 = prof(R0)
    w0 = {g: L.fit_mixture(lib[g], F0, np.ones_like(F0), refdp=D0, min_refdp=8)[0] for g in gsms}
    single = {g: L.LINES[int(np.argmax(w))] for g, w in w0.items() if w.max() >= 0.95}
    print('single-component libraries:', {g: (title[g], k) for g, k in single.items()})
    # 3. final, expression-weighted fit with this experiment's own single-component libraries as references
    def comp_refs(exclude=()):
        out = {}
        for k in L.LINES:
            gs = [g for g, kk in single.items() if kk == k and g not in exclude]
            out[k] = L.counts([FP / f'{r}.npz' for r in RUNS[RUNS.gsm.isin(gs)].run]) if gs else R0[k]   # no single-line library: the first-pass reference
        return out
    rows = []
    FA, EA, DA = prof(comp_refs())
    for g in gsms:
        if g in single and sum(1 for kk in single.values() if kk == single[g]) > 1:
            F, E, D = prof(comp_refs(exclude=(g,)))
        else:
            F, E, D = FA, EA, DA
        w, n = L.fit_mixture(lib[g], F, E, refdp=D, min_refdp=8)
        for k, x in zip(L.LINES, w):
            rows.append(dict(gsm=g, title=title[g], line=k, fraction=float(x), stated=float(stated.loc[g, k]), sites=n,
                             single_component=single.get(g) == k, unweighted=float(w0[g][L.LINES.index(k)])))
    CO = pd.DataFrame(rows); run.table('g123_composition', CO, note='read-defined composition of every library (RNA fractions)')
    # 4. validation: in-silico mixtures from held-out single-component libraries
    by_line = {k: sorted(g for g, kk in single.items() if kk == k) for k in L.LINES}
    if True:
        refv, held = {}, {}
        for k, v in by_line.items():
            if len(v) >= 2: refv[k], held[k] = lib[v[0]], lib[v[1]]
            else:                                   # amendment 1: split the CCLE counts into a reference half and a held-out half
                cr, ca = R[k] if k in R else R0[k]; hr_, ha_ = rng.binomial(cr.astype(int), 0.5), rng.binomial(ca.astype(int), 0.5)
                refv[k], held[k] = (cr - hr_, ca - ha_), (hr_.astype(float), ha_.astype(float))
        Fv, Ev, Dv = prof(refv)
        depth = np.median([(lib[g][0] + lib[g][1]).sum() for g in gsms])
        vec = stated[~stated.index.isin(stated.index[(stated == 1).any(axis=1)])].drop_duplicates().values
        val = []
        for v in vec:
            r = np.zeros(L.NP); a = np.zeros(L.NP)
            for k, wk in zip(L.LINES, v):
                hr, ha = held[k]; f = min(1.0, wk * depth / max((hr + ha).sum(), 1))
                r += rng.binomial(hr.astype(int), f); a += rng.binomial(ha.astype(int), f)
            w, n = L.fit_mixture((r, a), Fv, Ev, refdp=Dv, min_refdp=8)
            val += [dict(vector=i, line=k, true=t, fitted=float(x), sites=n) for i, (k, t, x) in enumerate(zip(L.LINES, v, w))]
        VA = pd.DataFrame(val); VA['vector'] = np.repeat(np.arange(len(vec)), 4)
        run.table('g123_validation', VA, note='in-silico mixtures of held-out single-line libraries (Hs 343.T: held-out half of its CCLE counts) at the stated vectors')
        print('validation RMSE (pp):', round(100 * np.sqrt(((VA.true - VA.fitted) ** 2).mean()), 2), 'r', round(np.corrcoef(VA.true, VA.fitted)[0, 1], 4))
    # 5. inputs for the method scorings
    lc = GC.groupby(['gsm', 'gene'], as_index=False)['count'].sum().rename(columns={'gsm': 'lib'})
    lc['count'] = lc['count'].round().astype(int); lc = lc[lc['count'] > 0]
    W = CO.pivot_table(index='gsm', columns='line', values='fraction')[L.LINES]
    dominant = {g: L.LINES[int(np.argmax(W.loc[g].values))] for g in gsms if g not in single and W.loc[g].max() >= 0.75}
    lack = [k for k in L.LINES if k not in single.values()]
    dom = {g: k for g, k in dominant.items() if k in lack}
    print('reference by subtraction for', lack, 'from', {g: (title[g], round(float(W.loc[g].max()), 3)) for g in dom})
    X = lc.pivot_table(index='gene', columns='lib', values='count', fill_value=0); X = X / X.sum() * 1e6
    REF = {k: X[[g for g, kk in single.items() if kk == k]].mean(axis=1) for k in L.LINES if k in single.values()}
    for k in lack:                                  # amendment 1: subtract the measured contributions of the other lines
        parts = []
        for g in [g for g, kk in dom.items() if kk == k]:
            y = X[g].copy()
            for j in L.LINES:
                if j != k: y = y - W.loc[g, j] * REF[j]
            parts.append((y / W.loc[g, k]).clip(lower=0))
        REF[k] = pd.concat(parts, axis=1).mean(axis=1)
    RF = pd.concat([pd.DataFrame(dict(gene=v.index, line=k, cpm=v.values)) for k, v in REF.items()])
    run.table('g123_in_reads_refs', RF, note='reference profiles (CPM) for the reads scoring; Hs 343.T by subtraction (amendment 1)')
    used = set(single) | set(dom)
    role = pd.DataFrame([dict(lib=g, role='reference', line=single.get(g, dom.get(g))) if g in used else dict(lib=g, role='test', line=None) for g in gsms])
    run.table('g123_in_reads_expr', lc, note='re-quantified gene counts per library (two runs)')
    run.table('g123_in_reads_role', role, note='references = single-line libraries by reads, and the Hs 343.T-dominated libraries (amendment 1)')
    run.table('g123_in_reads_truth', CO.rename(columns={'gsm': 'lib'})[['lib', 'line', 'fraction']], note='read-defined composition')
    pure_t = ST[ST.fraction == 1].set_index('gsm').line
    role_t = pd.DataFrame([dict(lib=g, role='reference', line=pure_t[g]) if g in pure_t.index else dict(lib=g, role='test', line=None) for g in gsms])
    run.table('g123_in_reads_titles_expr', lc, note='re-quantified gene counts per library')
    run.table('g123_in_reads_titles_role', role_t, note='references = libraries titled pure')
    run.table('g123_in_reads_titles_truth', ST.rename(columns={'gsm': 'lib'})[['lib', 'line', 'fraction']], note='stated proportions')
    # deposit consistency: deposited matrix columns against the re-quantified libraries
    with P.connect(read_only=True) as con: dep = con.execute("select * from g123_in_deposited_expr").df()
    A = dep.pivot_table(index='gene', columns='lib', values='count', fill_value=0); B = lc.pivot_table(index='gene', columns='lib', values='count', fill_value=0)
    genes = A.index.intersection(B.index); A, B = A.loc[genes], B.loc[genes]
    la, lb = np.log2(A / A.sum() * 1e6 + 1), np.log2(B / B.sum() * 1e6 + 1)
    keep = (la.mean(axis=1) >= 3) & (lb.mean(axis=1) >= 3)                    # expressed in both quantifications
    la, lb = la[keep], lb[keep]; la, lb = la.sub(la.mean(axis=1), axis=0), lb.sub(lb.mean(axis=1), axis=0)   # centred per gene within each matrix
    top = la.var(axis=1).sort_values(ascending=False).index[:2000]
    Cm = np.corrcoef(la.loc[top].T.values, lb.loc[top].T.values)[:la.shape[1], la.shape[1]:]
    DC = pd.DataFrame([dict(deposited_column=c, title=title[c], r_own_library=Cm[i, list(lb.columns).index(c)] if c in lb.columns else np.nan,
                            best_library=lb.columns[int(np.argmax(Cm[i]))], r_best=float(Cm[i].max())) for i, c in enumerate(la.columns)])
    run.table('g123_deposit_consistency', DC, note='deposited count columns vs re-quantified libraries (log CPM centred per gene within each matrix, 2,000 most variable genes)')
    print(DC.to_string(index=False))
for sc in ('reads', 'reads_titles'):
    subprocess.run(['Rscript', 'scripts/38_g123_methods.R', sc], check=True)
with P.run(__file__, params={'step': 'ingest method estimates'}) as run:
    for sc in ('reads', 'reads_titles'):
        run.table(f'g123_est_{sc}', pd.read_csv(f'logs/g123_est_{sc}.tsv', sep='\t'), note=f'method estimates, scoring {sc}')
