"""Additional file 2 (one workbook): every series and run analysed, per-series identity reports, flagged pairs with first-pass and
confirmation calls, cell-line authentication and the GSE123604 identities. Column names are written for readers."""
import sys
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
from pathlib import Path
import pandas as pd
from rdata.proj import Project
sys.path.insert(0, str(Path(__file__).parent)); import figdata as F

P = Project(__file__); OUT = P.root / 'manuscript/additional'; OUT.mkdir(parents=True, exist_ok=True)
with P.run(__file__) as run:
    run.input('cartprobe_db', path=str(F.CPDB), note='audit_geo4_*, audit_full3_*, cellauth_* (read-only)')
    readme = pd.DataFrame({'sheet': ['geo_series', 'geo_libraries', 'msk_series', 'msk_libraries', 'flagged_pairs', 'confirmation', 'cell_lines', 'GSE123604',
                                     'GSE123604_composition', 'GSE123604_runs', 'GSE123604_matrix', 'GSE123604_methods', 'GSE199280_contrast',
                                     'extraction_recall', 'funnel', 'protocols', 'tool_comparison', 'tool_comparison_discrepant'],
                           'content': ['Random sample of human single-cell GEO series: public year, majority sample type, survey weight, discrepancy at each layer (A pre-specified to F linked publications; blank = not evaluable at that layer)',
                                       'Every library of the random sample: SRA run, stated donor and sex, sex from the reads, library class (single person, mixed, uncalibrated), panel sites covered',
                                       'Musculoskeletal record: series-level findings',
                                       'Musculoskeletal record: every library',
                                       'Every library pair whose genotypes contradict the stated structure (both sets), with distance, shared sites and mitochondrial discordance',
                                       'Flagged pairs and same-person controls re-called on spots 1,000,001-6,000,000 of the same runs',
                                       'Cell-line libraries: named line, reference line, rate to the named line and to the nearest other line, call',
                                       'Deconvolution benchmark GSE123604: the commercial cell line whose genotype was found in each library (commercial cell-line genotypes; no genotype of any individual person is given)',
                                       'GSE123604: composition stated by each library\'s title and composition read from its reads (fractions of RNA)',
                                       'GSE123604: each sequencing run against reference genotypes and against the other run of its library',
                                       'GSE123604: deposited count-matrix columns against the re-quantified libraries (Pearson r of log expression)',
                                       'GSE123604: error of five deconvolution methods under each scoring',
                                       'GSE199280: injured versus healthy as stated and with the person called from the reads as the unit',
                                       'Second reading of 30 randomly drawn testable series without a flag: missed, wrong or pool relations',
                                       'Every sampled series: the step at which it left the funnel and its protocol class',
                                       'Per protocol class: series, testable series, calibrated libraries, median panel sites at 1M reads, stated pairs and share resolved',
                                       'donorcheck, Somalier and ntsm on 29 libraries at 250,000, 500,000 and 1,000,000 reads: every stated pair, its call and shared sites per tool',
                                       'Somalier and ntsm on the library pairs whose discrepancy was confirmed on disjoint reads: audit call, Somalier relatedness and sites, ntsm score and call']})
    L = F.q(f"select * from {F.GEO}_series_by_layer").rename(columns={'gse_a': 'series'})
    R = F.q(f"select gse as series, year, stratum as sample_type, w as survey_weight, samples, analysed, evaluable, excluded_series from {F.GEO}_series")
    geo_series = R.merge(L, on='series', how='left')
    geo_lib = F.q(f"select gse as series, gsm as sample, run, claim_donor as stated_donor, claim_sex as stated_sex, obs_sex as sex_from_reads, y_frac as y_share, xist as xist_reads, library as library_class, base_rate as baseline_rate, panel_dp8 as panel_sites_8x, n_mapped as reads_mapped from {F.GEO}_samples")
    def anon(df):                                           # stated donors as codes within each series (labels in GEO can carry names)
        df['stated_donor'] = df.groupby('series').stated_donor.transform(lambda s: s.map({v: f'donor {k + 1}' for k, v in enumerate(pd.unique(s.dropna()))}))
        return df
    geo_lib = anon(geo_lib)
    msk_series = F.q(f"select * from {F.MSK}_series")
    msk_lib = F.q(f"select gse as series, gsm as sample, run, claim_donor as stated_donor, claim_sex as stated_sex, obs_sex as sex_from_reads, y_frac as y_share, xist as xist_reads, library as library_class, base_rate as baseline_rate, panel_dp8 as panel_sites_8x from {F.MSK}_samples")
    msk_lib = anon(msk_lib)
    cols = "gse_a as series, gsm_a as sample_a, gsm_b as sample_b, claimed as stated_relation, nuc_sites as shared_sites, opposite_hom as opposite_homozygotes, opp_rate as opposite_homozygote_rate, p_same, nuclear as nuclear_call, mt_discordant as mtdna_discordant_positions, mt as mtdna_call, identity as combined_call, finding"
    fp = pd.concat([F.q(f"select 'random GEO sample' as set_, {cols} from {F.GEO}_pairs where finding in ('stated different, same person', 'stated same, different people')"),
                    F.q(f"select 'musculoskeletal record' as set_, {cols} from {F.MSK}_pairs where finding in ('stated different, same person', 'stated same, different people')")]).rename(columns={'set_': 'set'})
    conf = F.q(f"select * from {F.GEO}_confirm_pairs").drop_duplicates(['role', 'gsm_a', 'gsm_b'])
    cl = F.q("select gse as series, gsm as sample, claim_name as named_line, ccle_ref as reference_line, named_sites as shared_sites_named, named_rate as rate_to_named_line, other_best as nearest_other_line, other_rate as rate_to_nearest_other, call from cellauth_auth2_samples")
    g123 = F.q("select gsm as sample, title, het_frac as heterozygous_fraction, best as closest_reference, best_rate as rate_to_closest, call from cellauth_gse123604_libraries")
    comp = F.mine("select gsm as sample, title, line, stated as stated_fraction, fraction as fraction_from_reads, single_component as single_line_library, sites as sites_used from g123_composition order by sample, line")
    runs = F.mine("select gsm as sample, title, run, het_frac as heterozygous_fraction, nearest_ccle as nearest_reference, rate_nearest as rate_to_nearest, partner_run as other_run_of_library, rate_partner as rate_to_other_run from g123_runs_identity order by sample, run")
    scores = F.mine("select scoring, method, rmse as rmse_percentage_points, r as pearson_r from g123_scores order by scoring, rmse")
    scores['scoring'] = scores.scoring.map({'deposited': 'as deposited (deposited matrix, titles, stated proportions)', 'reads': 'as the reads show (re-quantified, single-line references, composition from reads)', 'reads_titles': 're-quantified reads with deposited titles and proportions'})
    dep = F.mine("select deposited_column as sample, title, r_own_library as r_with_own_reads, best_library as best_matching_library, r_best from g123_deposit_consistency order by sample")
    acl = F.mine("select * from gse199280_contrast")
    recall = F.mine("select gse as series, samples as libraries, verdict, libraries_affected, detail from extraction_recall order by series")
    funnel = F.mine("select gse as series, status, protocol from funnel_series order by series")
    funnel['status'] = funnel.status.replace({'removed by record review or genotype quality control': 'testable pairs lost at record review, genotype quality control or restriction to expression libraries'})
    plat = F.mine("select protocol, series, testable, libraries as calibrated_libraries, median_sites as median_panel_sites_1M_reads, stated_pairs, resolved_share from platform_summary")
    tcp = F.mine("select * from toolcmp_pairs order by tool, depth")
    tcd = F.mine("select * from toolcmp_disc_pairs order by gse, gsm_a, gsm_b")
    tcd['ntsm_score'] = tcd.ntsm_score.astype(object).mask(tcd.ntsm_score > 1e300, 'Inf')   # ntsm's overflow value; written as text so that Excel can read the sheet
    f = OUT / 'Additional_file_2.xlsx'
    with pd.ExcelWriter(f) as xw:
        for name, df in [('README', readme), ('geo_series', geo_series), ('geo_libraries', geo_lib), ('msk_series', msk_series), ('msk_libraries', msk_lib),
                         ('flagged_pairs', fp), ('confirmation', conf), ('cell_lines', cl), ('GSE123604', g123),
                         ('GSE123604_composition', comp), ('GSE123604_runs', runs), ('GSE123604_matrix', dep), ('GSE123604_methods', scores), ('GSE199280_contrast', acl),
                         ('extraction_recall', recall), ('funnel', funnel), ('protocols', plat), ('tool_comparison', tcp), ('tool_comparison_discrepant', tcd)]:
            df.to_excel(xw, sheet_name=name, index=False)
    run.input('additional_file_2_written', path=str(f), note='reader workbook written by this run')
    print(f, {k: len(v) for k, v in [('geo_series', geo_series), ('geo_lib', geo_lib), ('flagged', fp), ('conf', conf), ('cl', cl)]})
