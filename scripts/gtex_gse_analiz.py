"""GTEx whole blood (n=352, cross-sectional) vs GSE163207 (7 individuals, 54 serial samples).

Sections (results -> sonuclar/gtex_gse/*.json):
  1. Gene-level replication: per-gene PMI t-statistics (GTEx: ischemic_hours + SEX + AGE + DTHHRDY + SMCENTER
     [+ SMRIN]; GSE163207: PMI + individual fixed effects). Spearman rho between t vectors and sign concordance
     among top-N genes. Inference without gene-independence assumptions:
       - permutation nulls (1,000 each): PMI shuffled within individual in GSE163207; ischemic time shuffled
         across donors in GTEx (permuted x then residualised on covariates);
       - bootstrap CI (1,000): GSE163207 individuals and GTEx donors resampled with replacement.
  2-4. Panels of k = 5, 10, 20, 30 genes ranked by |Pearson r| with ischemic time inside GTEx training folds,
     z-scored with training statistics, ridge (RidgeCV) fit. GTEx 10-fold CV x 5 repeats: RMSE, MAE, rho, R2.
     Transfer: panel selected and fit on all GTEx, applied to GSE163207 genes z-scored within GSE163207
     (label-free); within-individual Spearman rho (individuals with >= 5 samples), pooled rho, uncalibrated
     RMSE/MAE, and LOIO-calibrated RMSE/MAE (z-score statistics and linear calibration learned without the
     held-out individual). Transfer permutation p: GTEx labels shuffled 1,000 times, panel reselected each time.
  5. Batch/confounding: (a) selection on covariate-residualised data (cov, cov+RIN, cov+RIN+SMGEBTCH, center only)
     and transfer; (b) GTEx CV grouped by expression batch (SMGEBTCH) and leave-one-center-out;
     (c) Hardy type 2 and 4 subgroups and cross-subgroup transfer; (d) SMCENTER adjustment.
  6. Final panel gene table.
"""
import sys, os, json, time
import numpy as np, pandas as pd
from scipy.stats import rankdata, spearmanr
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold, GroupKFold

root = sys.argv[1]
NPERM = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
NBOOT = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
out_dir = f'{root}/sonuclar/gtex_gse'; os.makedirs(out_dir, exist_ok=True)
T0 = time.time()
def log(*a): print(f'[{time.time() - T0:7.1f}s]', *a, flush=True)

# ---------------- data ----------------
gse = pd.read_csv(f'{root}/veri/pmi_counts_ensembl.csv')
gtx = pd.read_csv(f'{root}/veri/gtex/gtex_pmi_counts.csv')
ann = pd.read_csv(f'{root}/veri/gtex/gtex_gene_annotation.csv').set_index('ensembl')
gse_genes = [c for c in gse.columns if c.startswith('ENSG')]
gtx_genes = [c for c in gtx.columns if c.startswith('ENSG')]
Cg = gse[gse_genes].to_numpy(float); Ct = gtx[gtx_genes].to_numpy(float)
gse_pass = np.array(gse_genes)[((Cg >= 10).sum(0) >= np.ceil(0.10 * len(gse)))]
shared = sorted(set(gse_pass) & set(gtx_genes))
log('shared genes', len(shared))
def logcpm(C, cols, keep):
    lib = C.sum(1, keepdims=True); L = np.log2(C / lib * 1e6 + 1)
    ix = pd.Index(cols).get_indexer(keep); return L[:, ix]
XG = logcpm(Cg, gse_genes, shared)          # GSE163207, 54 x G
XT = logcpm(Ct, gtx_genes, shared)          # GTEx, 352 x G
ypm = gse.pmi_hours.to_numpy(float); ind = gse.individual_id.to_numpy()
y = gtx.ischemic_hours.to_numpy(float)
uind = np.unique(ind); eval_ind = [i for i in uind if (ind == i).sum() >= 5]
sym = np.array([ann.gene_symbol.get(g, g) for g in shared])

def dummies(s, drop_first=True):
    return pd.get_dummies(pd.Series(s).astype(str), drop_first=drop_first).to_numpy(float)
cov_base = np.column_stack([dummies(gtx.SEX), dummies(gtx.AGE), dummies(gtx.DTHHRDY), dummies(gtx.SMCENTER)])
rin = gtx.SMRIN.to_numpy(float)[:, None]
batch = dummies(gtx.SMGEBTCH)
COVS = {'cov': cov_base, 'cov_RIN': np.column_stack([cov_base, rin]),
        'cov_RIN_batch': np.column_stack([cov_base, rin, batch]), 'center': dummies(gtx.SMCENTER)}

# ---------------- helpers ----------------
def resid(M, C):
    """Residualise columns of M on [1, C] by least squares; returns residuals and design rank."""
    D = np.column_stack([np.ones(len(M)), C]) if C is not None and C.size else np.ones((len(M), 1))
    B, *_ = np.linalg.lstsq(D, M, rcond=None)
    return M - D @ B, np.linalg.matrix_rank(D)
def tstats(Y, x, C):
    Yr, rk = resid(Y, C); xr, _ = resid(x[:, None], C); xr = xr[:, 0]
    sxx = xr @ xr; b = Yr.T @ xr / sxx
    rss = (Yr ** 2).sum(0) - b ** 2 * sxx; df = len(x) - rk - 1
    return b / np.sqrt(rss / df / sxx)
def srho(a, b): return float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])
def concord(tA, tB, N):
    top = np.argsort(-np.abs(tA))[:N]; return float(np.mean(np.sign(tA[top]) == np.sign(tB[top])))
NS = [50, 200, 1000]
def rep_stats(tT, tG):
    d = {'rho': srho(tT, tG)}
    for N in NS:
        d[f'conc_topGTEx_{N}'] = concord(tT, tG, N); d[f'conc_topGSE_{N}'] = concord(tG, tT, N)
    return d
ind_dum = dummies(ind)

# ---------------- 1. gene-level replication ----------------
def section1():
    tG = tstats(XG, ypm, ind_dum)
    res = {}
    for name, C in [('cov', COVS['cov']), ('cov_RIN', COVS['cov_RIN'])]:
        tT = tstats(XT, y, C)
        obs = rep_stats(tT, tG)
        rng = np.random.default_rng(1)
        nullG, nullT = [], []
        for b in range(NPERM):
            yp = ypm.copy()
            for i in uind:
                ix = np.where(ind == i)[0]; yp[ix] = rng.permutation(ypm[ix])
            nullG.append(rep_stats(tT, tstats(XG, yp, ind_dum)))
            nullT.append(rep_stats(tstats(XT, rng.permutation(y), C), tG))
        nullG = pd.DataFrame(nullG); nullT = pd.DataFrame(nullT)
        rng = np.random.default_rng(2); boots = []
        for b in range(NBOOT):
            pick = rng.choice(uind, len(uind), replace=True)
            ix = np.concatenate([np.where(ind == i)[0] for i in pick])
            lab = np.concatenate([[k] * (ind == i).sum() for k, i in enumerate(pick)])
            tGb = tstats(XG[ix], ypm[ix], dummies(lab))
            jx = rng.integers(0, len(y), len(y))
            tTb = tstats(XT[jx], y[jx], C[jx])
            boots.append(rep_stats(tTb, tGb))
        boots = pd.DataFrame(boots)
        r = {}
        for key, v in obs.items():
            r[key] = dict(observed=round(v, 4),
                          perm_GSE_within_ind=dict(null_mean=round(nullG[key].mean(), 4), null_q975=round(nullG[key].quantile(.975), 4),
                                                   null_max=round(nullG[key].max(), 4), p=round((int((nullG[key] >= v).sum()) + 1) / (NPERM + 1), 4)),
                          perm_GTEx_donors=dict(null_mean=round(nullT[key].mean(), 4), null_q975=round(nullT[key].quantile(.975), 4),
                                                null_max=round(nullT[key].max(), 4), p=round((int((nullT[key] >= v).sum()) + 1) / (NPERM + 1), 4)),
                          bootstrap95=[round(boots[key].quantile(.025), 4), round(boots[key].quantile(.975), 4)])
        res[name] = r
        log('section1', name, 'rho', round(obs['rho'], 3))
        if name == 'cov': res['_tG'], res['_tT'] = tG, tT
    return res

# ---------------- 2-4. panels ----------------
ALPHAS = np.logspace(-1, 3, 15)
def corr_cols(X, v):
    Xc = X - X.mean(0); vc = v - v.mean()
    return (Xc.T @ vc) / np.sqrt((Xc ** 2).sum(0) * (vc ** 2).sum() + 1e-12)
def fit_panel(X, yy, k, C=None, exclude=None):
    """Select top-k genes by |r| (on covariate-residualised data if C given), z-score, ridge.
    Returns dict with gene indices, scaling, model, and the covariate fits needed to residualise new GTEx data."""
    if C is not None:
        D = np.column_stack([np.ones(len(X)), C]); BX, *_ = np.linalg.lstsq(D, X, rcond=None); By, *_ = np.linalg.lstsq(D, yy, rcond=None)
        Xu, yu = X - D @ BX, yy - D @ By
    else:
        Xu, yu, BX, By = X, yy, None, None
    r = corr_cols(Xu, yu)
    if exclude is not None: r = np.where(exclude, 0, r)
    g = np.argsort(-np.abs(r))[:k]
    mu, sd = Xu[:, g].mean(0), Xu[:, g].std(0) + 1e-9
    m = RidgeCV(alphas=ALPHAS).fit((Xu[:, g] - mu) / sd, yu)
    return dict(g=g, mu=mu, sd=sd, m=m, BX=None if BX is None else BX[:, g], By=By, r=r[g])
def predict_gtex(P, X, C=None):
    """Prediction of y (or of the covariate-residualised y if the panel was fit with C)."""
    Xg = X[:, P['g']]
    if P['BX'] is not None:
        D = np.column_stack([np.ones(len(X)), C]); Xg = Xg - D @ P['BX']
    return P['m'].predict((Xg - P['mu']) / P['sd'])
def target(P, yy, C=None):
    if P['By'] is None: return yy
    D = np.column_stack([np.ones(len(yy)), C]); return yy - D @ P['By']
def metrics(pred, obs):
    e = pred - obs
    return dict(RMSE=float(np.sqrt(np.mean(e ** 2))), MAE=float(np.mean(np.abs(e))), rho=float(spearmanr(pred, obs)[0]),
                R2=float(1 - np.sum(e ** 2) / np.sum((obs - obs.mean()) ** 2)))
def gtex_cv(k, C=None, splitter='kfold', groups=None, repeats=5, idx=None, exclude=None):
    idx = np.arange(len(y)) if idx is None else idx
    X, yy = XT[idx], y[idx]; CC = None if C is None else C[idx]
    runs = []
    for rep in range(repeats if splitter == 'kfold' else 1):
        pred = np.zeros(len(yy)); tgt = np.zeros(len(yy)); base = np.zeros(len(yy))
        if splitter == 'kfold': splits = KFold(10, shuffle=True, random_state=rep).split(X)
        else: splits = GroupKFold(splitter).split(X, yy, groups[idx])
        for tr, te in splits:
            Ctr = None if CC is None else CC[tr]; Cte = None if CC is None else CC[te]
            if Ctr is not None:  # drop covariate columns constant in training (e.g. unseen batches)
                keepc = Ctr.std(0) > 0; Ctr, Cte = Ctr[:, keepc], Cte[:, keepc]
            P = fit_panel(X[tr], yy[tr], k, Ctr, exclude)
            pred[te] = predict_gtex(P, X[te], Cte); tgt[te] = target(P, yy[te], Cte)
            base[te] = target(P, np.full(len(te), yy[tr].mean()), Cte) if P['By'] is None else 0.0
        mm = metrics(pred, tgt); mm['baseline_RMSE'] = float(np.sqrt(np.mean((base - tgt) ** 2))); runs.append(mm)
    df = pd.DataFrame(runs); return {c: round(float(df[c].mean()), 3) for c in df.columns}
def zscore_gse(g, rows_fit=None):
    rows_fit = np.arange(len(ypm)) if rows_fit is None else rows_fit
    mu, sd = XG[rows_fit][:, g].mean(0), XG[rows_fit][:, g].std(0) + 1e-9
    return (XG[:, g] - mu) / sd
def transfer(P):
    coef, icpt = P['m'].coef_, P['m'].intercept_
    p = zscore_gse(P['g']) @ coef + icpt
    within = {i: float(spearmanr(ypm[ind == i], p[ind == i])[0]) for i in eval_ind}
    unc = metrics(p, ypm)
    cal = np.zeros(len(ypm)); base = np.zeros(len(ypm))
    for i in uind:
        te = ind == i; tr = ~te
        pz = zscore_gse(P['g'], np.where(tr)[0]) @ coef + icpt     # z-stats without the held-out individual
        A = np.column_stack([np.ones(tr.sum()), pz[tr]]); ab, *_ = np.linalg.lstsq(A, ypm[tr], rcond=None)
        cal[te] = ab[0] + ab[1] * pz[te]; base[te] = ypm[tr].mean()
    c = metrics(cal, ypm)
    return dict(within_rho_mean=round(float(np.mean(list(within.values()))), 3), within_rho={k: round(v, 2) for k, v in within.items()},
                pooled_rho=round(unc['rho'], 3), uncal_RMSE=round(unc['RMSE'], 2), uncal_MAE=round(unc['MAE'], 2),
                uncal_bias=round(float(np.mean(p - ypm)), 2),
                LOIOcal_RMSE=round(c['RMSE'], 2), LOIOcal_MAE=round(c['MAE'], 2), LOIOcal_rho=round(c['rho'], 3),
                LOIO_mean_baseline_RMSE=round(float(np.sqrt(np.mean((base - ypm) ** 2))), 2),
                LOIO_mean_baseline_MAE=round(float(np.mean(np.abs(base - ypm))), 2))
def transfer_perm(k, C=None, n=NPERM, seed=3):
    rng = np.random.default_rng(seed); vals = []
    for b in range(n):
        yp = rng.permutation(y); P = fit_panel(XT, yp, k, C)
        p = zscore_gse(P['g']) @ P['m'].coef_
        vals.append(np.mean([spearmanr(ypm[ind == i], p[ind == i])[0] for i in eval_ind]))
    return np.array(vals)

def main():
    R = {'n_shared_genes': len(shared), 'n_gtex': len(y), 'n_gse': len(ypm), 'eval_individuals': eval_ind}
    S1 = section1(); tG, tT = S1.pop('_tG'), S1.pop('_tT'); R['replication'] = S1
    json.dump(R, open(f'{out_dir}/replication.json', 'w'), indent=1)

    # panel size table
    KS = [5, 10, 20, 30]; tab = {}
    for k in KS:
        cv = gtex_cv(k); P = fit_panel(XT, y, k); tr = transfer(P)
        null = transfer_perm(k)
        tr['perm_within_rho'] = dict(n=len(null), null_mean=round(float(null.mean()), 3), null_q975=round(float(np.quantile(null, .975)), 3),
                                     null_max=round(float(null.max()), 3), p=round((int((null >= tr['within_rho_mean']).sum()) + 1) / (len(null) + 1), 4))
        tab[k] = dict(gtex_cv=cv, transfer=tr); log('k', k, cv['RMSE'], cv['rho'], tr['within_rho_mean'], tr['LOIOcal_RMSE'], tr['perm_within_rho']['p'])
    R['panel_size'] = tab
    json.dump(R, open(f'{out_dir}/panels.json', 'w'), indent=1)

    # 5. batch / confounding, k = 30 (and 10)
    B = {}
    for k in [10, 30]:
        bk = {}
        for name in ['center', 'cov', 'cov_RIN', 'cov_RIN_batch']:
            C = COVS[name]
            cv = gtex_cv(k, C); P = fit_panel(XT, y, k, C); tr = transfer(P)
            bk[f'adjusted_{name}'] = dict(gtex_cv_partial=cv, transfer=tr, n_overlap_with_unadjusted=int(len(set(P['g']) & set(fit_panel(XT, y, k)['g']))))
            log('adj', k, name, cv['rho'], tr['within_rho_mean'])
        null = transfer_perm(k, COVS['cov_RIN_batch'], n=NPERM, seed=4)
        v = bk['adjusted_cov_RIN_batch']['transfer']['within_rho_mean']
        bk['adjusted_cov_RIN_batch']['transfer']['perm_within_rho'] = dict(n=len(null), null_mean=round(float(null.mean()), 3),
            null_max=round(float(null.max()), 3), p=round((int((null >= v).sum()) + 1) / (len(null) + 1), 4))
        bk['grouped_cv_by_SMGEBTCH_10fold'] = gtex_cv(k, splitter=10, groups=gtx.SMGEBTCH.to_numpy())
        bk['leave_one_center_out'] = gtex_cv(k, splitter=3, groups=gtx.SMCENTER.to_numpy())
        for h in [2, 4]:
            ix = np.where(gtx.DTHHRDY.to_numpy() == h)[0]
            bk[f'hardy{h}_within_cv'] = dict(n=len(ix), **gtex_cv(k, idx=ix))
        for a, b_ in [(2, 4), (4, 2)]:
            ia = np.where(gtx.DTHHRDY.to_numpy() == a)[0]; ib = np.where(gtx.DTHHRDY.to_numpy() == b_)[0]
            P = fit_panel(XT[ia], y[ia], k); mm = metrics(predict_gtex(P, XT[ib]), y[ib])
            mm['baseline_RMSE'] = float(np.sqrt(np.mean((y[ia].mean() - y[ib]) ** 2)))
            bk[f'train_hardy{a}_test_hardy{b_}'] = {kk: round(v, 3) for kk, v in mm.items()} | dict(n_train=len(ia), n_test=len(ib))
            bk[f'train_hardy{a}_transfer_GSE'] = transfer(P)
        B[k] = bk
    R['batch'] = B
    json.dump(R, open(f'{out_dir}/panels.json', 'w'), indent=1)

    # 6. final panel tables (k = 30, unadjusted and cov+RIN+batch adjusted)
    antiga = {o['ensembl'][0]: o['published'] for o in json.load(open(f'{root}/veri/antiga30_gene_map.json'))}
    import re; hist = np.array([bool(re.match(r'^(H1-|H2AC|H2BC|H3C|H4C|H2AW|H2BW|H1F|HIST)', str(s))) for s in sym])
    rows = []
    for label, C in [('unadjusted', None), ('cov_RIN_batch', COVS['cov_RIN_batch'])]:
        P = fit_panel(XT, y, 30, C)
        for j, gi in enumerate(P['g']):
            rows.append(dict(panel=label, ensembl=shared[gi], symbol=sym[gi], gtex_r=round(float(P['r'][j]), 3),
                             gtex_direction='up' if P['r'][j] > 0 else 'down', gtex_t_cov=round(float(tT[gi]), 2),
                             gse_t=round(float(tG[gi]), 2), gse_direction='up' if tG[gi] > 0 else 'down',
                             same_sign=bool(np.sign(tG[gi]) == np.sign(P['r'][j])), histone=bool(hist[gi]),
                             ridge_coef=round(float(P['m'].coef_[j]), 3), in_antiga30=antiga.get(shared[gi], '')))
    pd.DataFrame(rows).to_csv(f'{out_dir}/final_panel_k30.csv', index=False)
    R['antiga30_in_shared'] = int(sum(g in set(shared) for g in antiga))
    json.dump(R, open(f'{out_dir}/panels.json', 'w'), indent=1)
    log('done')

if __name__ == '__main__':
    main()
