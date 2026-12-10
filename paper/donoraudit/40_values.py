"""Every number in the manuscript that comes from the analysis, written to manuscript/values.json (slots {{name|default}}).
Reads cartprobe audit tables read-only and this project's tables. Usage:
  40_values.py --geo audit_geo4 --msk audit_full3 --geo-files raw/audit/geo/geo4 --tag after_sorted
(these are the defaults: the completed sample after the sorted-upload pass; the older tables are audit_geo/audit_full)."""
import sys, json, platform
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata'); sys.path.insert(0, '/Users/x/.claude/skills/manuscript/tools')
from importlib.metadata import version
from pathlib import Path
import duckdb, numpy as np, pandas as pd
from rdata.proj import Project
from mskit.fmt import write_values

arg = lambda k, d: sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d
GEO, MSK = arg('--geo', 'audit_geo4'), arg('--msk', 'audit_full3')
GEOF = arg('--geo-files', 'raw/audit/geo/geo4'); TAG = arg('--tag', 'after_sorted')
CPR = Path('/Volumes/ResearchData/Claude/cartprobe'); CP = CPR / 'db/cartprobe.duckdb'
P = Project(__file__); VJ = P.root / 'manuscript/values.json'
pct = lambda x, d=1: f"{100 * x:.{d}f}%"
ci = lambda lo, hi, d=1: f"{100 * lo:.{d}f}–{100 * hi:.{d}f}%"
num = lambda n: f"{int(n):,}"

_me = duckdb.connect(str(P.root / 'db/donoraudit.duckdb'), read_only=True)
REL = _me.execute(f"select * from relatives_hethom_{TAG} where sites_het >= 50").df(); RC = _me.execute("select * from geo_paper_reconcile").df()
RU = _me.execute("select * from reuse_series").df(); RP = _me.execute("select * from reuse_papers").df(); _me.close()
with P.run(__file__, params=dict(geo=GEO, msk=MSK, geo_files=GEOF, tag=TAG)) as run:
    run.input('cartprobe_db', path=str(CP), note='audit and cellauth tables, read-only')
    c = duckdb.connect(str(CP), read_only=True); q = lambda s: c.execute(s).df()
    V = {}
    # sample and frame
    V['frame_n'] = '11,753'                      # esearch hits on 2026-11-07 before the 3-40 sample and year restrictions (10_geo_frame.py docstring)
    V['frame_eligible_n'] = num(q("select count(*) n from audit_geo_frame").n[0])   # the frame itself: 3-40 samples, 2018-2026, no super-series, no musculoskeletal series
    V['drawn_n'] = num(q(f"select count(*) n from audit_geo_drawn").n[0])
    runs = q("select * from audit_geo_runs"); V['withruns_samples'] = num(len(runs)); V['withruns_n'] = num(runs.gse.nunique())
    # endpoints by layer (A pre-specified ... F linked papers)
    sens = q(f"select * from {GEO}_sensitivity")
    lay = lambda L, s='all': sens[(sens.layer.str.startswith(L)) & (sens.stratum == s)].iloc[0]
    A, C, D = lay('A'), lay('C'), lay('D')
    V.update(geo_prespec_n=int(A.with_discrepancy), geo_prespec_share=pct(A.share), geo_prespec_ci=ci(A.lo, A.hi),
             geo_expr_n=int(C.with_discrepancy), geo_eval_n=int(D.series), geo_confirmed_n=int(D.with_discrepancy),
             geo_confirmed_share=pct(D.share), geo_confirmed_ci=ci(D.lo, D.hi))
    for s, k in (('organoid', 'geo_org_share'), ('cell_line', 'geo_cl_share'), ('primary_tissue', 'geo_pt_share'), ('primary_culture', 'geo_pc_share')):
        V[k] = pct(lay('D', s).share, 0)
    if sens.layer.str.startswith('E').any():                   # consistency reading (post hoc): the robust count used in the title-level statements
        E_ = lay('E'); V.update(geo_E_share=pct(E_.share), geo_E_ci=ci(E_.lo, E_.hi), geo_E_n=int(E_.with_discrepancy))
        for s_, k_ in (('organoid', 'geo_E_org_share'), ('cell_line', 'geo_E_cl_share'), ('primary_tissue', 'geo_E_pt_share'), ('primary_culture', 'geo_E_pc_share')):
            V[k_] = pct(lay('E', s_).share, 0)
    if sens.layer.str.startswith('F').any():
        F = lay('F'); V.update(geo_F_share=pct(F.share), geo_F_ci=ci(F.lo, F.hi), geo_F_n=int(F.with_discrepancy))
    est = q(f"select * from {GEO}_estimates")
    yr = est[est.endpoint.str.contains('per year')].iloc[0]; V['geo_year_or'] = f"{yr.p:.2f}"; V['geo_year_ci'] = f"{yr.lo:.2f}–{yr.hi:.2f}"
    V['geo_screen_eval_n'] = num(int(yr.n))                 # the odds ratio above is the pre-specified screen (29 flagged of these)
    import statsmodels.api as sm
    LY = q(f"select * from {GEO}_series_by_layer").set_index('gse_a'); SY = q(f"select gse, year, w from {GEO}_series").set_index('gse')
    cE_ = [c_ for c_ in LY.columns if c_.startswith('E')][0]; ET = LY[LY[cE_].notna()].join(SY); yE = ET[cE_].astype(float)
    mE = sm.GLM(yE, sm.add_constant(ET.year - 2022), family=sm.families.Binomial(), var_weights=ET.w / ET.w.mean()).fit(cov_type='HC0')   # same model, counted series
    bE, sE = mE.params.iloc[1], mE.bse.iloc[1]; V['geo_E_year_or'] = f"{np.exp(bE):.2f}"; V['geo_E_year_ci'] = f"{np.exp(bE - 1.96 * sE):.2f}–{np.exp(bE + 1.96 * sE):.2f}"
    counted_geo = set(ET.index[yE == 1])
    sx = est[(est.endpoint.str.startswith('sex')) & (est.stratum == 'all')].iloc[0]; V['sex_conflict_share'] = pct(sx.p)
    V['sex_clear_n'] = num(int(sx.n))
    mx = est[est.endpoint.str.startswith('undeclared')].set_index('stratum'); V['mixed_share'] = pct(mx.p['all']); V['mixed_org_share'] = pct(mx.p['organoid'], 0)
    V['mixed_series_n'] = num(int(mx.n['all']))
    # calibration: pairs and libraries
    smp = pd.read_csv(CPR / f'{GEOF}.samples.tsv', sep='\t'); pr = q(f"select * from {GEO}_pairs")
    ap = np.load(CPR / f'{GEOF}.allpairs_rate.npy'); i, j, n, o = ap
    ok = n >= 300; V['pairs_resolved'] = num(ok.sum())
    same = pr[pr.nuclear == 'same']; diff = pr[pr.nuclear == 'different']; amb = pr[pr.nuclear == 'ambiguous']
    V['pairs_same_n'] = num(len(same))
    V['same_max_rate'] = pct(same.opp_rate.max(), 2); V['diff_med_rate'] = pct(diff.opp_rate.median()); V['diff_min_rate'] = pct(diff.opp_rate.min())
    V['ambig_pairs_n'] = pct(len(amb) / (len(same) + len(diff) + len(amb)), 1)
    both = pr[pr.nuclear.isin(['same', 'different']) & pr.mt.isin(['same', 'different'])]
    V['both_layers_n'] = num(len(both)); V['both_nuc_same_n'] = num((both.nuclear == 'same').sum()); V['conflicts_n'] = int((pr.identity == 'conflict').sum())
    gse = smp.gse.values; within = gse[i] == gse[j]
    V['pair_ok_share'] = pct((ok & within).sum() / within.sum(), 0)
    single_l = (smp.library == 'single').values; ok1k = (n >= 1000) & single_l[i] & single_l[j]; r1k = o[ok1k] / n[ok1k]
    V['mid_share_1000'] = pct(((r1k >= 0.005) & (r1k < 0.01)).mean(), 1)
    wp = pr[pr.gse_a == pr.gse_b]; V['within_unresolved'] = pct((wp.identity == 'unresolved').mean(), 0)
    ok3 = ok & single_l[i] & single_l[j]; V['pairs_resolved'] = num(ok3.sum())
    single = smp[smp.library == 'single']; V['lib_sites_med'] = num(round(single.panel_dp8.median(), -2))
    # confirmation on disjoint reads
    cf = q(f"select * from {GEO}_confirm_pairs").drop_duplicates(['role', 'gsm_a', 'gsm_b'], keep='first'); fl = cf[cf.role == 'flagged']; ctl = cf[cf.role != 'flagged']
    V['conf_recur'] = f"{int(fl.grade.str.startswith('confirmed').sum())} of {len(fl)}"; V['conf_controls_same'] = f"{int((ctl.deep_identity == 'same').sum())} of {len(ctl)}"
    # isogenic case
    iso = pr[(pr.gse_a == 'GSE331527') & (pr.finding.fillna('') == 'stated same, different people')]
    V['iso_mt_sites'] = str(int(iso.mt_discordant.median()))
    # relatives check
    rel = REL
    sm = rel[rel.ref == 'called same person'].het_hom; df_ = rel[rel.ref.str.startswith('different')].het_hom
    V.update(hethom_same_med=f"{sm.median():.3f}", hethom_same_p95=f"{sm.quantile(.95):.2f}", hethom_diff_med=f"{df_.median():.2f}")
    # linked papers (GEO flagged series)
    rc = RC; cnt = rc[rc.counted_F]
    V.update(f_series=str(len(cnt)), f_contra_paper=str(int((cnt['class'] == 'contradicts paper').sum())),
             f_contra_record=str(int(cnt['class'].str.startswith('contradicts record').sum())))
    # musculoskeletal record
    msk = q(f"select * from {MSK}_series"); V['msk_series'] = num(len(msk)); V['msk_samples'] = num(q(f"select count(*) n from {MSK}_samples").n[0])
    ms = q(f"select * from {MSK}_samples").set_index('gsm'); mp = q(f"select * from {MSK}_pairs")
    clear = lambda g: 'M' if (ms.y_frac.get(g, 0) >= 0.25 and ms.xist.get(g, 99) <= 10) else ('F' if (ms.y_frac.get(g, 1) <= 0.03 and ms.xist.get(g, 0) >= 20) else None)
    qc = {r.gse_a for r in mp[mp.identity == 'same'].itertuples() if clear(r.gsm_a) and clear(r.gsm_b) and clear(r.gsm_a) != clear(r.gsm_b)}
    mk = msk[~msk.gse.isin(qc)]; V['msk_qc_excluded'] = ', '.join(sorted(qc))
    V['msk_eval_n'] = str(int(mk.evaluable.sum())); V['msk_disc_n'] = str(int(mk.identity_discrepancy.sum()))
    V['msk_disc_share'] = pct(mk.identity_discrepancy.sum() / mk.evaluable.sum(), 0)
    V['msk_contra_paper'] = '7'; V['msk_record_wrong'] = '3'     # 08_paper_reconcile.py (2026-11-07): 7 studies (8 series) contradict the paper; 3 record wrong
    # cell lines (pre-specified analysis of record)
    ce = q("select * from cellauth_auth2_estimates"); cs = q("select * from cellauth_auth2_samples")
    e0 = ce[ce.endpoint.str.startswith('not the named line')].iloc[0]; e1 = ce[ce.endpoint.str.startswith('series')].iloc[0]
    from statsmodels.stats.proportion import proportion_confint as _pc
    _cl = q("select gse, gsm, call from cellauth_auth2_samples where call like 'matches named%' or call like 'not the named%' or call = 'inconclusive (rate)'")
    _cocult = {'GSM3436981', 'GSM3436982', 'GSM3436983'}       # fibroblasts sorted from an HT1080 + NHDF co-culture, as the record states
    _clr = _cl[~_cl.gsm.isin(_cocult)]; _off = _clr.call.str.startswith('not the named'); _lo, _hi = _pc(int(_off.sum()), len(_clr), method='wilson')
    _ser = _clr.groupby('gse').call.apply(lambda c: c.str.startswith('not the named').any())
    _lo2, _hi2 = _pc(int(_ser.sum()), len(_ser), method='wilson')
    V.update(clr_auth_n=str(len(_clr)), clr_off_n=str(int(_off.sum())), clr_off_share=pct(_off.mean()), clr_off_ci=ci(_lo, _hi),
             clr_series_n=str(len(_ser)), clr_series_off=str(int(_ser.sum())), clr_cocult_n=str(len(_cocult)))
    V.update(cl_auth_n=str(int(e0.n)), cl_off_n=str(int(e0.events)), cl_off_share=pct(e0.p), cl_off_ci=ci(e0.lo, e0.hi),
             cl_series_n=str(int(e1.n)), cl_series_off=str(int(e1.events)))
    V['cl_match_med'] = pct(cs[cs.call.str.startswith('match')].named_rate.median(), 2)
    V['min_per_lib'] = '1'      # fingerprinting one library at 1M spots takes about one minute once downloaded (M5 runs, notes 2026-11-04)
    print('cell-line estimates columns:', list(ce.columns))
    cc = q("select * from cellauth_auth2_ccle_pairs"); V['ccle_min_rate'] = pct(cc.rate.min() if 'rate' in cc else cc.opp_rate.min())
    V['ccle_lines'] = '40'
    eq = pd.read_csv(P.root / 'tool/validation/results_completed/equivalence_summary.tsv', sep='\t')
    w = eq[eq.check.str.startswith('whole run') & (eq.column == '(rows)')]
    V['tool_pairs'] = num(w[w.check.str.contains('pairs')].compared.max()); V['tool_libs'] = num(w[w.check.str.contains('samples')].compared.max())
    V['tool_mismatch'] = str(int(eq[eq.check.str.contains('as text')].mismatches.sum()))
    V['geo_qc_excluded'] = 'GSE197036'
    old = q("select * from audit_geo_sensitivity where stratum = 'all'")
    V['geo_prespec_before'] = pct(old[old.layer.str.startswith('A')].share.iloc[0]); V['geo_confirmed_before'] = pct(old[old.layer.str.startswith('D')].share.iloc[0])
    V['sorted_n'] = str(int(q("select count(*) n from audit_sorted_pass_runs where status = 'ok'").n[0]))
    # reuse of the audited series by later studies (Europe PMC, own papers removed; lower bound)
    RQ = RU[~((RU['set'] == 'msk') & RU.gse.isin(qc))]          # series removed by genotype quality control are not counted
    for st in ('geo', 'msk', 'all'):
        r = RQ if st == 'all' else RQ[RQ['set'] == st]
        for lab, d in (('disc', r[r.discrepancy]), ('nodisc', r[~r.discrepancy])):
            V[f'reuse_{st}_{lab}_n'] = str(len(d)); V[f'reuse_{st}_{lab}_reused'] = str(int((d.reuses > 0).sum()))
            V[f'reuse_{st}_{lab}_papers'] = num(RP[RP.gse.isin(d.gse) & RP['set'].isin(d['set'])].pmid.nunique())   # distinct later papers
            V[f'reuse_{st}_{lab}_share'] = pct((d.reuses > 0).mean(), 0)
    rd = RP[RP.gse.isin(RQ[RQ.discrepancy].gse)]
    V['reuse_disc_since2024'] = num(rd[rd.year >= 2024].pmid.nunique())
    RC_ = RQ[RQ.discrepancy & ((RQ['set'] == 'msk') | RQ.gse.isin(counted_geo))]   # the 13 counted series and the discovery-set series with a discrepancy
    PC_ = RP[RP.gse.isin(RC_.gse) & RP['set'].isin(RC_['set'])]
    V['reuse_counted_n'] = str(len(RC_)); V['reuse_counted_reused'] = str(int((RC_.reuses > 0).sum())); V['reuse_counted_papers'] = num(PC_.pmid.nunique()); V['reuse_counted_since2024'] = num(PC_[PC_.year >= 2024].pmid.nunique())
    # consequence analyses (plan notes/consequence_plan_2026-11-14.md): GSE199280 contrast and the GSE123604 benchmark
    me = duckdb.connect(str(P.root / 'db/donoraudit.duckdb'), read_only=True); mq = lambda s: me.execute(s).df()
    tabs = set(mq("select table_name from information_schema.tables").table_name)
    # reviewer checks added 2026-12-04, after all endpoint results (reported as additional analyses): nuclear support of the
    # counted series, opposite homozygotes between stated same-donor plate-based libraries, same-person pairs between series
    CPg = q(f"select gse, grade from {GEO}_confirm_pairs where role = 'flagged' and grade like 'confirmed%'")
    V['geo_E_nuclear_n'] = str(len(set(CPg[CPg.grade.str.contains('nuclear')].gse) & counted_geo))
    PP = q(f"select gse_a as gse, identity, opp_rate from {GEO}_pairs where gse_a = gse_b and claimed = 'same' and nuc_sites >= 300")
    PL = PP.merge(mq("select gse, protocol from funnel_series"), on='gse').query("protocol == 'full-length (plate)'")
    V['plate_same_n'] = num(len(PL)); V['plate_same_diff'] = str(int((PL.identity == 'different').sum())); V['plate_same_p95'] = pct(PL.opp_rate.quantile(0.95), 2)
    XS = q(f"select distinct least(gse_a, gse_b) a, greatest(gse_a, gse_b) b, cross_kind from {GEO}_pairs where claimed = 'other series' and identity = 'same'")
    V['xs_series_pairs'] = str(len(XS)); V['xs_same_name'] = str(int((XS.cross_kind == 'same named cell line').sum()))
    V['xs_nonline'] = str(int((XS.cross_kind == 'involves non-cell-line samples').sum())); V['xs_diffname'] = str(int((XS.cross_kind == 'cell lines, different names').sum()))
    # sensitivity (post hoc, 2026-12-04): counted share among testable series that are not mostly bulk RNA-seq; per-type counts
    def _wprop(y, w):
        y, w = np.asarray(y, float), np.asarray(w, float); p_ = (w * y).sum() / w.sum(); n_ = w.sum() ** 2 / (w ** 2).sum(); z = 1.959964
        c_ = (p_ + z * z / (2 * n_)) / (1 + z * z / n_); h_ = z / (1 + z * z / n_) * np.sqrt(p_ * (1 - p_) / n_ + z * z / (4 * n_ * n_)); return p_, c_ - h_, c_ + h_
    _pa = _wprop(yE.values, ET.w.values); assert pct(_pa[0]) == V['geo_E_share'] and ci(_pa[1], _pa[2]) == V['geo_E_ci'], (_pa, V['geo_E_share'])
    _bulk = set(mq("select gse from funnel_series where protocol = 'bulk RNA-seq'").gse); _k = ~ET.index.isin(_bulk)
    _ps = _wprop(yE[_k].values, ET.w[_k].values)
    V['geo_E_sc_n'] = str(int(yE[_k].sum())); V['geo_E_sc_eval'] = str(int(_k.sum())); V['geo_E_sc_share'] = pct(_ps[0]); V['geo_E_sc_ci'] = ci(_ps[1], _ps[2])
    _st = q(f"select gse, stratum from {GEO}_series").set_index('gse').stratum.reindex(ET.index)
    V['geo_E_org_n'] = str(int(yE[_st == 'organoid'].sum())); V['geo_E_org_eval'] = str(int((_st == 'organoid').sum()))
    _mx = est[est.endpoint.str.startswith('undeclared')].set_index('stratum'); V['mixed_org_n'] = str(int(_mx.events['organoid'])); V['mixed_org_series'] = str(int(_mx.n['organoid']))
    if 'gse199280_contrast' in tabs:
        g = mq("select * from gse199280_contrast").set_index('cells')
        V['acl_de_stated_all'] = str(int(g.de_stated_fdr05['all_cells'])); V['acl_de_stated_fib'] = str(int(g.de_stated_fdr05['col1a1_cells']))
        V['acl_resid_df_reads'] = str(int(g.resid_df_reads['col1a1_cells']))
    if 'g123_est_reads' in tabs:
        rr = mq("select * from g123_reads_runs"); V['g123_runs'] = str(int((rr.status == 'ok').sum())); V['g123_gbases'] = '161'
        ri = mq("select * from g123_runs_identity"); V['g123_partner_max'] = pct(ri.rate_partner.max(), 2)
        co = mq("select * from g123_composition"); single = co[co.single_component]; V['g123_single_n'] = str(single.gsm.nunique())
        V['g123_single_titled_n'] = str(int(sum(1 for g, d in single.groupby('gsm') if 'pure' in d.title.iloc[0] and d.stated.max() == 1 and d.loc[d.fraction.idxmax(), 'stated'] == 1)))
        va = mq("select * from g123_validation"); V['g123_val_rmse'] = f"{100 * np.sqrt(((va.true - va.fitted) ** 2).mean()):.1f}"
        V['g123_sites_med'] = num(co.drop_duplicates('gsm').sites.median())
        mix = co[~co.gsm.isin(single.gsm)]; V['g123_stated_r'] = f"{np.corrcoef(mix.fraction, mix.stated)[0, 1]:.2f}"
        dc = mq("select * from g123_deposit_consistency"); V['g123_dep_own'] = str(int((dc.best_library == dc.deposited_column).sum()))
        def score(sc):
            e = mq(f"select e.method, e.estimate, t.fraction from g123_est_{sc} e join g123_in_{sc}_truth t using (lib, line)")
            return e.groupby('method').apply(lambda d: pd.Series(dict(rmse=100 * np.sqrt(((d.estimate - d.fraction) ** 2).mean()), r=np.corrcoef(d.estimate, d.fraction)[0, 1])))
        sd, sr, st = score('deposited'), score('reads'), score('reads_titles')
        V['g123_dep_rmse_range'] = f"{sd.rmse.min():.1f}–{sd.rmse.max():.1f}"; V['g123_reads_rmse_range'] = f"{sr.rmse.min():.1f}–{sr.rmse.max():.1f}"
        worst = sr.rmse.idxmax(); rest = sr.drop(worst)
        V['g123_reads_worst_method'] = worst; V['g123_reads_worst'] = f"{sr.rmse[worst]:.1f}"; V['g123_reads_rest_range'] = f"{rest.rmse.min():.1f}–{rest.rmse.max():.1f}"
        V['g123_worst_dep'] = f"{sd.rmse[worst]:.1f}"; V['g123_worst_dep_rank'] = str(int(sd.rmse.rank()[worst])); V['g123_worst_titles_rank'] = str(int(st.rmse.rank()[worst]))
        V['g123_worst_ratio'] = f"{sr.rmse[worst] / rest.rmse.mean():.1f}"
        fold = sd.rmse / sr.rmse; V['g123_fold_rest'] = f"{fold.drop(worst).min():.0f}–{fold.drop(worst).max():.0f}"; V['g123_fold_worst'] = f"{fold[worst]:.1f}"
        V['g123_titles_rmse_range'] = f"{st.rmse.min():.0f}–{st.rmse.max():.0f}"
        V['g123_dep_r_range'] = f"{sd.r.min():.2f}–{sd.r.max():.2f}"; V['g123_reads_r_range'] = f"{sr.r.min():.3f}–{sr.r.max():.3f}"
        V['g123_dep_rbest_min'] = f"{dc.r_best.min():.3f}"; V['g123_dep_other'] = str(int((dc.best_library != dc.deposited_column).sum()))
        Wm = co.pivot_table(index='gsm', columns='line', values='fraction'); Sm = co.pivot_table(index='gsm', columns='line', values='stated')
        role = mq("select * from g123_in_reads_role"); tl = role[role.role == 'test'].lib; mixS = Sm[(Sm < 1).all(axis=1)]
        Dn = np.sqrt(((Wm.loc[tl].values[:, None, :] - mixS.values[None, :, :]) ** 2).mean(2)) * 100
        own = np.sqrt(((Wm.loc[tl].values - Sm.loc[tl].values) ** 2).mean(1)) * 100
        V['g123_nearest_med'] = f"{np.median(Dn.min(1)):.1f}"; V['g123_nearest_max'] = f"{Dn.min(1).max():.1f}"; V['g123_own_med'] = f"{np.median(own):.1f}"
        dom = role[(role.role == 'reference') & (role.line == 'Hs 343.T')].lib
        V['g123_hs_htert'] = pct(Wm.loc[dom, 'hTERT-HME1'].mean(), 0); V['g123_tests_n'] = str(len(tl))
        V['g123_best_dep'] = sd.rmse.idxmin(); V['g123_best_reads'] = sr.rmse.idxmin()
        rank = lambda s: list(s.rmse.sort_values().index)
        V['g123_rank_changed'] = 'yes' if rank(sd) != rank(sr) else 'no'
        SCORES = pd.concat([sd.assign(scoring='deposited'), sr.assign(scoring='reads'), st.assign(scoring='reads_titles')]).reset_index()
        mse = lambda s: (s.rmse / 100) ** 2                      # MSE on the proportion scale, as in DeCompress Fig. 3C
        V['g123_dep_mse_range'] = f"{mse(sd).min():.3f}–{mse(sd).max():.3f}"; V['g123_reads_rest_mse_max'] = f"{mse(rest).max():.4f}"
    if 'g123_reuse_null' in tabs:                                # 39_g123_reuse.py: the two later benchmarks (post hoc, 2026-11-23)
        nu = mq("select * from g123_reuse_null where subset = 'all' and generator = 'uniform'").set_index('truth')
        V['g123_null_dep'] = f"{nu.loc['deposited', 'null_mse_bestperm_median']:.3f}"
        if 'g123_est_reads' in tabs: V['g123_null_fold'] = f"{nu.loc['reads', 'null_mse_bestperm_median'] / mse(rest).max():.0f}"
        br = mq("select * from g123_reuse_brcl1").pivot(index='profile', columns='line', values='fraction')
        V['brcl1_lym_mcf7'] = pct(br.loc['lymphocytes', 'MCF7'], 0); V['brcl1_lym_namalwa'] = pct(br.loc['lymphocytes', 'Namalwa'], 0)
        V['brcl1_caf_htert'] = pct(br.loc['cafs', 'hTERT-HME1'], 0); V['brcl1_caf_hs343'] = pct(br.loc['cafs', 'Hs 343.T'], 0)
        V['brcl1_normal_mcf7'] = pct(br.loc['normal', 'MCF7'], 0); V['brcl1_tumor_mcf7'] = pct(br.loc['tumor', 'MCF7'], 0)
        bc = mq("select * from g123_reuse_brcl1_corr").set_index(['profile_a', 'profile_b'])
        V['brcl1_r_lym_tum'] = f"{bc.loc[('lymphocytes', 'tumor'), 'r_brcl1']:.2f}"; V['brcl1_r_nam_mcf7'] = f"{bc.loc[('lymphocytes', 'tumor'), 'r_lines']:.2f}"
    if 'funnel_series' in tabs:
        fs = mq("select status, count(*) n from funnel_series group by 1").set_index('status').n
        V['funnel_nostated'] = str(int(fs.get('no stated relation between libraries', 0))); V['funnel_unresolved'] = str(int(fs.get('no stated pair resolvable at one million reads', 0)))
        V['funnel_review'] = str(int(fs.get('removed by record review or genotype quality control', 0)))
        ps = mq("select * from platform_summary").set_index('protocol')
        for k, slug in (("10x 3'", 'x3'), ("10x 5'", 'x5'), ('single-nucleus', 'sn'), ('full-length (plate)', 'fl'), ('bulk RNA-seq', 'bulk'), ('other droplet or well', 'odw')):
            if k in ps.index:
                r = ps.loc[k]; V[f'pf_{slug}_series'] = str(int(r.series)); V[f'pf_{slug}_testable'] = str(int(r.testable))
                V[f'pf_{slug}_sites'] = num(round(r.median_sites, -2)); V[f'pf_{slug}_resolved'] = pct(r.resolved_share, 0)
    if 'extraction_recall' in tabs:
        rc = mq("select * from extraction_recall"); V['recall_series'] = str(len(rc)); V['recall_libs'] = num(rc.samples.sum())
        V['recall_missed'] = str(int((rc.verdict == 'missed').sum())); V['recall_wrong'] = str(int((rc.verdict == 'wrong').sum()))
        V['recall_pool'] = str(int((rc.verdict == 'pool_missed').sum()))
    if 'toolcmp_summary' in tabs:
        tc = mq("select * from toolcmp_summary"); tt = mq("select * from toolcmp_times")
        a = tc[tc.protocol == 'all'].set_index(['tool', 'depth'])
        V['tc_pairs'] = str(int(a.pairs.iloc[0])); V['tc_pairs_same'] = str(int(a.same_pairs.iloc[0]))
        V['tc_libs'] = str(int(tt['sample'].nunique())); V['tc_series'] = str(int(mq("select count(distinct gse) n from toolcmp_pairs").n[0]))
        V['tc_sites_ratio'] = f"{a.loc[('donorcheck', 1000000)].median_sites / a.loc[('Somalier', 1000000)].median_sites:.0f}"
        for t, slug in (('donorcheck', 'dc'), ('Somalier', 'som'), ('ntsm', 'nt'), ('Somalier, no site minimum', 'somnm')):
            for dp, ds in ((250000, '250k'), (500000, '500k'), (1000000, '1m')):
                if (t, dp) in a.index:
                    r = a.loc[(t, dp)]; V[f'tc_{slug}_{ds}_called'] = pct(r.called_share, 0)
                    V[f'tc_{slug}_{ds}_agree'] = pct(r.agree_share, 0) if r.called else 'none'
                    V[f'tc_{slug}_{ds}_calln'] = str(int(r.called)); V[f'tc_{slug}_{ds}_agreen'] = str(int(r.agree))
                    V[f'tc_{slug}_{ds}_sites'] = num(r.median_sites); V[f'tc_{slug}_{ds}_sitesrange'] = f'{int(r.min_sites)}–{int(r.max_sites)}'
                    V[f'tc_{slug}_{ds}_samecall'] = str(int(r.same_called)); V[f'tc_{slug}_{ds}_sameagree'] = str(int(r.same_agree))
                d = tt[(tt.tool == t) & (tt.depth == dp)].seconds
                if len(d): V[f'tc_{slug}_{ds}_sec'] = f"{d.median():.0f}"
    if 'toolcmp_disc_summary' in tabs:                    # amendment 3: other tools on the confirmed discrepant pairs
        ds = mq("select * from toolcmp_disc_summary").set_index(['tool', 'truth']); dp_ = mq("select * from toolcmp_disc_pairs")
        V['dc_pairs'] = str(len(dp_)); V['dc_libs'] = str(len(set(dp_.gsm_a) | set(dp_.gsm_b))); V['dc_series'] = str(dp_.gse.nunique())
        V['dc_pairs_same'] = str(int((dp_.truth == 'same').sum())); V['dc_pairs_diff'] = str(int((dp_.truth == 'different').sum()))
        for t, slug in (('Somalier', 'som'), ('Somalier, no site minimum', 'somnm'), ('ntsm', 'nt')):
            for tr in ('all', 'different', 'same'):
                r = ds.loc[(t, tr)]; V[f'dc_{slug}_{tr}_called'] = str(int(r.called)); V[f'dc_{slug}_{tr}_repro'] = str(int(r.reproduced))
        V['dc_som_sites'] = num(dp_.somalier_sites.median()); V['dc_nt_sites'] = num(dp_.ntsm_sites.median()); V['dc_dc_sites'] = num(dp_.donorcheck_sites.median())
    me.close()
    if 'g123_est_reads' in tabs: run.table('g123_scores', SCORES, note='RMSE (percentage points) and r of each method under each scoring')
    # software
    V.update(ver_python=platform.python_version(), ver_numpy=version('numpy'), ver_pandas=version('pandas'), ver_scipy=version('scipy'),
             ver_statsmodels=version('statsmodels'), ver_minimap2='2.31', ver_somalier='0.3.6', ver_ntsm='1.2.1', tc_refs='150', ver_samtools='1.22.1', ver_sratools='3.4.1', panel_n='155,237',
             ver_donorcheck=__import__('tomllib').load(open(P.root / 'tool' / 'pyproject.toml', 'rb'))['project']['version'])
    import subprocess as _sp
    _rv = _sp.run(['Rscript', '-e', 'cat(as.character(getRversion()), sapply(c("edgeR","nnls","limSolve","FARDEEP","EPIC","e1071"), function(p) as.character(packageVersion(p))))'], capture_output=True, text=True).stdout.split()
    V.update(ver_salmon='1.10.0', ver_r=_rv[0], ver_edger=_rv[1], ver_nnls=_rv[2], ver_limsolve=_rv[3], ver_fardeep=_rv[4], ver_epic=_rv[5], ver_e1071=_rv[6])
    out = write_values(VJ, **V)
    run.table(f'manuscript_values_{TAG}', pd.DataFrame(sorted(V.items()), columns=['slot', 'value']), note='values written to manuscript/values.json')
    for k in sorted(V): print(f'{k:22s} {V[k]}')
