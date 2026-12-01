"""Multiplicity table (results -> sonuclar/gtex_gse/coklu_test.csv and .json).
Collects every p-value reported in the paper from the result files and labels each test as
  - confirmatory (pre-specified for H1-H5; Holm adjustment within this family), or
  - exploratory / sensitivity (Benjamini-Hochberg FDR across this family).
Usage: python -I scripts/fdr_tablosu.py <root>
"""
import sys, json
import numpy as np, pandas as pd
root = sys.argv[1]; S = f'{root}/sonuclar'
rep = json.load(open(f'{S}/gtex_gse/replication.json'))['replication']
pan = json.load(open(f'{S}/gtex_gse/panels.json'))
ek = json.load(open(f'{S}/gtex_gse/ek_analizler.json'))
ko = json.load(open(f'{S}/gtex_gse/kompozisyon_ters_aktarim.json'))
so = json.load(open(f'{S}/gtex_gse/son_analizler.json'))
yo = json.load(open(f'{S}/yontemsel/yontemsel.json'))
import os
ka = json.load(open(f'{S}/gtex_gse/kovaryat_antiga.json')) if os.path.exists(f'{S}/gtex_gse/kovaryat_antiga.json') else None
rows = []
def add(fam, hyp, name, est, p): rows.append(dict(family=fam, hypothesis=hyp, analysis=name, estimate=est, p=float(p)))
C, E = 'confirmatory', 'exploratory'
# H1 (primary statistic: rho of t, cov model, two nulls)
add(C, 'H1', 'Gene-level replication rho (cov), within-individual null', rep['cov']['rho']['observed'], rep['cov']['rho']['perm_GSE_within_ind']['p'])
add(C, 'H1', 'Gene-level replication rho (cov), across-donor null', rep['cov']['rho']['observed'], rep['cov']['rho']['perm_GTEx_donors']['p'])
# H3 primary k = 30
t30 = pan['panel_size']['30']['transfer']
add(C, 'H3', 'Transfer k=30, within-individual rho', t30['within_rho_mean'], t30['perm_within_rho']['p'])
# H5 primary: batch-adjusted k = 30 transfer
b30 = pan['batch']['30']['adjusted_cov_RIN_batch']['transfer']
add(C, 'H5', 'Transfer k=30 after cov+RIN+batch adjustment', b30['within_rho_mean'], b30['perm_within_rho']['p'])
# exploratory: replication secondary statistics
for adj in ['cov', 'cov_RIN']:
    for key, v in rep[adj].items():
        if adj == 'cov' and key == 'rho': continue
        for null, lab in [('perm_GSE_within_ind', 'within-individual null'), ('perm_GTEx_donors', 'across-donor null')]:
            add(E, 'H1 (secondary)', f'Replication {key} ({adj}), {lab}', v['observed'], v[null]['p'])
for k in ['5', '10', '20']:
    t = pan['panel_size'][k]['transfer']; add(E, 'H3 (sensitivity)', f'Transfer k={k}', t['within_rho_mean'], t['perm_within_rho']['p'])
for k, v in so['larger_k'].items():
    add(E, 'H3 (sensitivity)', f'Transfer k={k}', v['transfer']['within_rho_mean'], v['transfer']['perm_within_rho']['p'])
b10 = pan['batch']['10']['adjusted_cov_RIN_batch']['transfer']
add(E, 'H5 (sensitivity)', 'Transfer k=10 after cov+RIN+batch adjustment', b10['within_rho_mean'], b10['perm_within_rho']['p'])
for k, v in ek['A_random_gene_sets'].items():
    add(E, 'Random gene sets', f'Selected k={k} vs random sets, within-individual rho', v['observed_within_rho'], v['p_within_rho'])
    add(E, 'Random gene sets', f'Selected k={k} vs random sets, GTEx CV RMSE', v['observed_gtex_cv_RMSE'], v['p_gtex_cv_RMSE'])
for k, v in ek['B_histone_excluded'].items():
    add(E, 'Histone-excluded (post hoc)', f'Transfer k={k} without histone genes', v['transfer']['within_rho_mean'], v['transfer']['perm_within_rho']['p'])
for k in ['20', '30']:
    v = ek['C_gse_pmi_le_gtex_max'][k]; add(E, 'Time-range subset', f'Transfer k={k}, PMI <= 22.68 h', v['within_rho_mean'], v['perm_within_rho']['p'])
    v = ek['D_vein_site'][k]; add(E, 'Vein site', f'Femoral effect on k={k} score', v['score_femoral_coef'], v['score_femoral_p'])
rt = ko['reverse_transfer']; add(E, 'Reverse transfer', 'GSE163207 panel applied to GTEx', rt['gse_panel_to_gtex_rho'], rt['perm_p'])
cp = ko['composition']; add(E, 'Composition', 'Myeloid-lymphoid axis vs GTEx ischemic time', cp['gtex_axis_vs_time_rho'], cp['gtex_axis_vs_time_p'])
g = so['gtex_cv_proxy_models']; add(E, 'Degradation proxies', 'GTEx CV RMSE gain of panel over proxies', g['rmse_gain_panel_over_proxies'], g['p_two_sided'])
for k, v in so['gse_panel_partial'].items():
    add(E, 'Degradation proxies', f'k={k} within-individual rho after GSE163207 proxies (incl. PC1)', v['within_rho_after_proxies'], v['p'])
    add(E, 'Degradation proxies', f'k={k} within-individual rho after GSE163207 proxies (excl. PC1)', v['within_rho_after_proxies_noPC1'], v['p_noPC1'])
for c, v in so['gtex_proxy_spearman_with_time'].items():
    add(E, 'Degradation proxies', f'GTEx {c} vs ischemic time', v['rho'], v['p'])
h = so['histone_alternative']['gtex']
for n in ['reticulocyte', 'immature_granulocyte', 'proliferation', 'histone']:
    add(E, 'Histone alternative', f'GTEx {n} score vs ischemic time', h[n]['rho_time'], h[n]['p_time'])
for n in ['reticulocyte', 'immature_granulocyte', 'proliferation']:
    add(E, 'Histone alternative', f'GTEx {n} score vs histone score', h[n]['rho_histone'], h[n]['p_histone'])
add(E, 'Histone alternative', 'GTEx histone score vs time given marker scores', h['histone_partial_time_given_markers']['rho'], h['histone_partial_time_given_markers']['p'])
add(E, 'Histone alternative', 'GTEx histone score vs time given markers, cov, RIN', h['histone_partial_time_given_markers_cov_RIN']['rho'], h['histone_partial_time_given_markers_cov_RIN']['p'])
add(E, 'Histone alternative', 'GTEx histone score by Hardy type (Kruskal-Wallis)', None, h['histone_by_hardy_kruskal_p'])
add(E, 'Histone alternative', 'GTEx histone score vs RIN', h['histone_vs_RIN']['rho'], h['histone_vs_RIN']['p'])
add(E, 'Methodological study', 'Full-data selection vs within-person permutation null (k=30)', yo['fulldata_selection_LOIO']['30']['RMSE'], yo['fulldata_selection_perm_null_k30']['p'])
add(E, 'Methodological study', 'Within-person model vs permutation null (k=10)', yo['within_person_model']['10']['RMSE'], yo['within_person_model']['perm_null_k10']['p'])
if ka:
    add(E, 'Covariate baseline', 'Panel gain over covariates incl. batch (GTEx CV RMSE)', ka['gain_panel_over_covariates_with_batch']['rmse_gain'], ka['gain_panel_over_covariates_with_batch']['p_two_sided'])
    add(E, 'Covariate baseline', 'Panel gain over covariates excl. batch (GTEx CV RMSE)', ka['gain_panel_over_covariates_no_batch']['rmse_gain'], ka['gain_panel_over_covariates_no_batch']['p_two_sided'])
    add(E, 'Published 30 transcripts', 'Antiga 30 fixed panel vs random 30-gene sets (GTEx CV RMSE)', ka['cv']['antiga30_fixed']['RMSE'], ka['random30']['p_antiga_better_than_random_RMSE'])
    add(E, 'Published 30 transcripts', 'Selected panel vs Antiga 30 (GTEx CV RMSE gain)', ka['gain_selected_panel_over_antiga30']['rmse_gain'], ka['gain_selected_panel_over_antiga30']['p_two_sided'])
df = pd.DataFrame(rows)
def holm(p):
    o = np.argsort(p); m = len(p); adj = np.empty(m); run = 0
    for r, i in enumerate(o): run = max(run, (m - r) * p[i]); adj[i] = min(1, run)
    return adj
def bh(p):
    o = np.argsort(p)[::-1]; m = len(p); adj = np.empty(m); run = 1
    for r, i in enumerate(o): run = min(run, p[i] * m / (m - r)); adj[i] = run
    return adj
df['p_adj'] = np.nan; df['method'] = ''
for fam, fn, lab in [(C, holm, 'Holm'), (E, bh, 'BH-FDR')]:
    m = df.family == fam; df.loc[m, 'p_adj'] = fn(df.loc[m, 'p'].to_numpy()); df.loc[m, 'method'] = lab
df['p_adj'] = df.p_adj.round(4)
df.to_csv(f'{S}/gtex_gse/coklu_test.csv', index=False)
summ = dict(n_confirmatory=int((df.family == C).sum()), n_exploratory=int((df.family == E).sum()),
            n_exploratory_raw_lt_005=int(((df.family == E) & (df.p < .05)).sum()),
            n_exploratory_q_lt_005=int(((df.family == E) & (df.p_adj < .05)).sum()),
            n_confirmatory_holm_lt_005=int(((df.family == C) & (df.p_adj < .05)).sum()))
json.dump(dict(summary=summ, rows=df.to_dict('records')), open(f'{S}/gtex_gse/coklu_test.json', 'w'), indent=1)
print(summ); print(df.to_string())
