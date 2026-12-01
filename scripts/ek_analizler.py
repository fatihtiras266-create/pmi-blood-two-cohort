"""Additional analyses requested after review (results -> sonuclar/gtex_gse/ek_analizler.json).

Reuses data and helpers of scripts/gtex_gse_analiz.py (same shared genes, log2 CPM, panel model).
  A. Random gene-set null: random k-gene sets (k = 20, 30) from the 13,664 shared genes, ridge fit on all
     GTEx, frozen transfer to GSE163207 -> within-individual rho; GTEx 10-fold CV RMSE for fixed random sets.
  B. Histone-excluded panels (k = 5, 10, 20, 30): GTEx CV, transfer, label-permutation null with
     panel reselection (histone genes excluded in each permutation).
  C. GSE163207 restricted to PMI <= max GTEx ischemic time (22.68 h): transfer of the unadjusted panels
     (z-scoring within the subset), within-individual rho, LOIO calibration; permutation null for k = 20, 30.
  D. Vein site (GSE163207 only; GTEx open-access data has no draw-site variable): panel score
     ~ PMI + individual FE + femoral indicator; gene-level replication with vein as an extra covariate.
  E. Bootstrap CI (individuals resampled, 1,000) for LOIO-calibrated RMSE, LOIO mean baseline RMSE
     and their difference, k = 20, 30 (LOIO predictions held fixed).
Usage: python -I scripts/ek_analizler.py <root> [NPERM]
"""
import sys, os, re, json, importlib.util
import numpy as np, pandas as pd
from scipy.stats import spearmanr, t as tdist
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold

root = sys.argv[1]; NP = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
sys.argv = [sys.argv[0], root, str(NP), str(NP)]
spec = importlib.util.spec_from_file_location('ga', f'{root}/scripts/gtex_gse_analiz.py')
ga = importlib.util.module_from_spec(spec); spec.loader.exec_module(ga)
XT, XG, y, ypm, ind, uind, eval_ind, sym = ga.XT, ga.XG, ga.y, ga.ypm, ga.ind, ga.uind, ga.eval_ind, ga.sym
log = ga.log; R = {}
hist = np.array([bool(re.match(r'^(H1-|H2AC|H2BC|H3C|H4C|H2AW|H2BW|H1F|HIST)', str(s))) for s in sym])
R['n_histone_genes_in_shared'] = int(hist.sum())
def pval(null, v): return round((int((np.asarray(null) >= v).sum()) + 1) / (len(null) + 1), 4)
def within_mean(p, rows=None, inds=None):
    rows = np.arange(len(ypm)) if rows is None else rows
    inds = eval_ind if inds is None else inds
    return float(np.mean([spearmanr(ypm[rows][ind[rows] == i], p[ind[rows] == i])[0] for i in inds]))

# ---------- A. random gene-set null ----------
def ridge_fixed(g, X, yy):
    mu, sd = X[:, g].mean(0), X[:, g].std(0) + 1e-9
    return mu, sd, RidgeCV(alphas=ga.ALPHAS).fit((X[:, g] - mu) / sd, yy)
def cv_fixed(g, reps=1):
    out = []
    for rep in range(reps):
        pred = np.zeros(len(y))
        for tr, te in KFold(10, shuffle=True, random_state=rep).split(XT):
            mu, sd, m = ridge_fixed(g, XT[tr], y[tr]); pred[te] = m.predict((XT[te][:, g] - mu) / sd)
        out.append(np.sqrt(np.mean((pred - y) ** 2)))
    return float(np.mean(out))
A = {}; rng = np.random.default_rng(11); G = XT.shape[1]
for k in [20, 30]:
    obs = json.load(open(f'{root}/sonuclar/gtex_gse/panels.json'))['panel_size'][str(k)]
    wr, rm = [], []
    for b in range(NP):
        g = rng.choice(G, k, replace=False); _, _, m = ridge_fixed(g, XT, y)
        wr.append(within_mean(ga.zscore_gse(g) @ m.coef_))
        if b < 200: rm.append(cv_fixed(g))
    v = obs['transfer']['within_rho_mean']; r0 = obs['gtex_cv']['RMSE']
    A[k] = dict(n_sets=NP, observed_within_rho=v, null_within_rho_mean=round(float(np.mean(wr)), 3),
                null_within_rho_q975=round(float(np.quantile(wr, .975)), 3), null_within_rho_max=round(float(np.max(wr)), 3),
                p_within_rho=pval(wr, v), frac_random_sets_within_rho_gt0=round(float(np.mean(np.array(wr) > 0)), 3),
                n_sets_cv=len(rm), observed_gtex_cv_RMSE=r0, null_gtex_cv_RMSE_mean=round(float(np.mean(rm)), 3),
                null_gtex_cv_RMSE_q025=round(float(np.quantile(rm, .025)), 3), null_gtex_cv_RMSE_min=round(float(np.min(rm)), 3),
                p_gtex_cv_RMSE=round((int((np.array(rm) <= r0).sum()) + 1) / (len(rm) + 1), 4))
    log('A', k, A[k])
R['A_random_gene_sets'] = A

# ---------- B. histone-excluded panels ----------
B = {}
for k in [5, 10, 20, 30]:
    cv = ga.gtex_cv(k, exclude=hist); P = ga.fit_panel(XT, y, k, exclude=hist); tr = ga.transfer(P)
    rng = np.random.default_rng(21); null = []
    for b in range(NP):
        Pp = ga.fit_panel(XT, rng.permutation(y), k, exclude=hist); null.append(within_mean(ga.zscore_gse(Pp['g']) @ Pp['m'].coef_))
    tr['perm_within_rho'] = dict(n=NP, null_mean=round(float(np.mean(null)), 3), null_q975=round(float(np.quantile(null, .975)), 3),
                                 p=pval(null, tr['within_rho_mean']))
    full = set(ga.fit_panel(XT, y, k)['g'])
    B[k] = dict(gtex_cv=cv, transfer=tr, n_overlap_with_unexcluded=int(len(full & set(P['g']))),
                n_histone_in_unexcluded=int(hist[list(full)].sum()), genes=[str(sym[i]) for i in P['g']])
    log('B', k, cv['RMSE'], tr['within_rho_mean'], tr['LOIOcal_RMSE'], tr['perm_within_rho']['p'])
R['B_histone_excluded'] = B

# ---------- C. GSE163207 restricted to PMI <= 22.68 h ----------
ymax = float(y.max()); rows = np.where(ypm <= ymax + 1e-9)[0]
sub_eval = [i for i in uind if (ind[rows] == i).sum() >= 5]
def transfer_sub(g, coef, icpt):
    Xs = XG[rows][:, g]; ys = ypm[rows]; isub = ind[rows]
    p = (Xs - Xs.mean(0)) / (Xs.std(0) + 1e-9) @ coef + icpt
    within = {i: round(float(spearmanr(ys[isub == i], p[isub == i])[0]), 2) for i in sub_eval}
    cal = np.zeros(len(ys)); base = np.zeros(len(ys))
    for i in np.unique(isub):
        te = isub == i; trm = ~te
        mu, sd = Xs[trm].mean(0), Xs[trm].std(0) + 1e-9; pz = (Xs - mu) / sd @ coef + icpt
        ab, *_ = np.linalg.lstsq(np.column_stack([np.ones(trm.sum()), pz[trm]]), ys[trm], rcond=None)
        cal[te] = ab[0] + ab[1] * pz[te]; base[te] = ys[trm].mean()
    return dict(within_rho_mean=round(float(np.mean(list(within.values()))), 3), within_rho=within,
                pooled_rho=round(float(spearmanr(p, ys)[0]), 3),
                uncal_RMSE=round(float(np.sqrt(np.mean((p - ys) ** 2))), 2), uncal_bias=round(float(np.mean(p - ys)), 2),
                LOIOcal_RMSE=round(float(np.sqrt(np.mean((cal - ys) ** 2))), 2), LOIOcal_MAE=round(float(np.mean(np.abs(cal - ys))), 2),
                LOIO_mean_baseline_RMSE=round(float(np.sqrt(np.mean((base - ys) ** 2))), 2),
                LOIO_mean_baseline_MAE=round(float(np.mean(np.abs(base - ys))), 2))
C = dict(pmi_cutoff_h=round(ymax, 2), n_samples=int(len(rows)), n_individuals=int(len(np.unique(ind[rows]))),
         eval_individuals=sub_eval, samples_per_individual={i: int((ind[rows] == i).sum()) for i in uind},
         pmi_range=[round(float(ypm[rows].min()), 2), round(float(ypm[rows].max()), 2)])
for k in [5, 10, 20, 30]:
    P = ga.fit_panel(XT, y, k); C[k] = transfer_sub(P['g'], P['m'].coef_, P['m'].intercept_)
    if k in (20, 30):
        rng = np.random.default_rng(31); null = []
        for b in range(NP):
            Pp = ga.fit_panel(XT, rng.permutation(y), k); null.append(transfer_sub(Pp['g'], Pp['m'].coef_, 0.0)['within_rho_mean'])
        C[k]['perm_within_rho'] = dict(n=NP, null_mean=round(float(np.mean(null)), 3), p=pval(null, C[k]['within_rho_mean']))
    log('C', k, C[k]['within_rho_mean'], C[k]['LOIOcal_RMSE'], C[k]['LOIO_mean_baseline_RMSE'])
R['C_gse_pmi_le_gtex_max'] = C

# ---------- D. vein site (GSE163207) ----------
info = pd.read_csv(f'{root}/veri/sample_info_geo.csv').set_index('geo_accession')
src = info.loc[ga.gse.sample_id, 'source_name_ch1'].str.lower().to_numpy()
fem = np.array(['femoral' in s for s in src], float)
D = dict(n_femoral=int(fem.sum()), n_subclavian=int((1 - fem).sum()),
         femoral_per_individual={i: [int(fem[ind == i].sum()), int((ind == i).sum())] for i in uind})
Xd = np.column_stack([np.ones(len(ypm)), ga.ind_dum, ypm])
ab, *_ = np.linalg.lstsq(Xd, fem, rcond=None)
D['pmi_vs_femoral_partial_r'] = round(float(np.corrcoef(*[ga.resid(v[:, None], ga.ind_dum)[0][:, 0] for v in (ypm, fem)])[0, 1]), 3)
def ols(yv, X):
    b, *_ = np.linalg.lstsq(X, yv, rcond=None); r = yv - X @ b; df = len(yv) - np.linalg.matrix_rank(X)
    se = np.sqrt(np.diag(np.linalg.pinv(X.T @ X)) * (r @ r) / df); return b, se, df
for k in [20, 30]:
    P = ga.fit_panel(XT, y, k); s = ga.zscore_gse(P['g']) @ P['m'].coef_ + P['m'].intercept_
    X = np.column_stack([np.ones(len(ypm)), ga.ind_dum, ypm, fem]); b, se, df = ols(s, X)
    X0 = np.column_stack([np.ones(len(ypm)), ga.ind_dum, ypm]); b0, se0, _ = ols(s, X0)
    sr, _ = ga.resid(s[:, None], fem[:, None]); sr = sr[:, 0]
    D[k] = dict(score_pmi_coef=round(float(b[-2]), 3), score_pmi_coef_without_vein=round(float(b0[-1]), 3),
                score_pmi_p=float(f'{2 * tdist.sf(abs(b[-2] / se[-2]), df):.3g}'),
                score_femoral_coef=round(float(b[-1]), 3), score_femoral_se=round(float(se[-1]), 3),
                score_femoral_p=round(float(2 * tdist.sf(abs(b[-1] / se[-1]), df)), 4),
                within_rho_mean_vein_removed=round(within_mean(sr), 3),
                within_rho_mean_original=round(within_mean(s), 3))
    log('D', k, D[k])
tT = ga.tstats(XT, y, ga.COVS['cov']); tG0 = ga.tstats(XG, ypm, ga.ind_dum)
tGv = ga.tstats(XG, ypm, np.column_stack([ga.ind_dum, fem]))
D['replication_rho_original'] = round(ga.srho(tT, tG0), 4); D['replication_rho_vein_adjusted'] = round(ga.srho(tT, tGv), 4)
D['conc_topGTEx_50_vein_adjusted'] = ga.concord(tT, tGv, 50); D['conc_topGSE_50_vein_adjusted'] = ga.concord(tGv, tT, 50)
tF = ga.tstats(XG, fem, np.column_stack([ga.ind_dum, ypm]))
D['n_genes_abs_t_vein_ge_3.5'] = int((np.abs(tF) >= 3.5).sum())
P30 = ga.fit_panel(XT, y, 30)
D['panel30_vein_t'] = {str(sym[g]): round(float(tF[g]), 2) for g in P30['g']}
D['panel30_n_abs_vein_t_ge_2'] = int((np.abs(tF[P30['g']]) >= 2).sum())
log('D rep', D['replication_rho_original'], D['replication_rho_vein_adjusted'])
R['D_vein_site'] = D

# ---------- E. bootstrap CI for LOIO-calibrated RMSE ----------
E = {}
for k in [20, 30]:
    P = ga.fit_panel(XT, y, k); coef, icpt = P['m'].coef_, P['m'].intercept_
    cal = np.zeros(len(ypm)); base = np.zeros(len(ypm))
    for i in uind:
        te = ind == i; trm = ~te; pz = ga.zscore_gse(P['g'], np.where(trm)[0]) @ coef + icpt
        ab, *_ = np.linalg.lstsq(np.column_stack([np.ones(trm.sum()), pz[trm]]), ypm[trm], rcond=None)
        cal[te] = ab[0] + ab[1] * pz[te]; base[te] = ypm[trm].mean()
    ec, eb = (cal - ypm) ** 2, (base - ypm) ** 2
    rng = np.random.default_rng(41); bc, bb, bd = [], [], []
    for b in range(NP):
        pick = rng.choice(uind, len(uind), replace=True); ix = np.concatenate([np.where(ind == i)[0] for i in pick])
        c_, b_ = np.sqrt(ec[ix].mean()), np.sqrt(eb[ix].mean()); bc.append(c_); bb.append(b_); bd.append(b_ - c_)
    q = lambda a: [round(float(np.quantile(a, .025)), 2), round(float(np.quantile(a, .975)), 2)]
    E[k] = dict(LOIOcal_RMSE=round(float(np.sqrt(ec.mean())), 2), LOIOcal_RMSE_CI95=q(bc),
                baseline_RMSE=round(float(np.sqrt(eb.mean())), 2), baseline_RMSE_CI95=q(bb),
                diff_baseline_minus_cal=round(float(np.sqrt(eb.mean()) - np.sqrt(ec.mean())), 2), diff_CI95=q(bd),
                frac_boot_diff_gt0=round(float(np.mean(np.array(bd) > 0)), 3),
                per_individual_cal_RMSE={i: round(float(np.sqrt(ec[ind == i].mean())), 2) for i in uind},
                per_individual_baseline_RMSE={i: round(float(np.sqrt(eb[ind == i].mean())), 2) for i in uind})
    log('E', k, E[k]['LOIOcal_RMSE'], E[k]['LOIOcal_RMSE_CI95'], E[k]['diff_CI95'])
R['E_calibration_bootstrap'] = E
json.dump(R, open(f'{root}/sonuclar/gtex_gse/ek_analizler.json', 'w'), indent=1, default=str)
log('done')
