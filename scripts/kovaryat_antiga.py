"""Two last exploratory analyses (results -> sonuclar/gtex_gse/kovaryat_antiga.json). Same GTEx CV splits
(10-fold x 5, KFold random_state = repeat) and ridge model as the panel (scripts/gtex_gse_analiz.py).

  A. Covariate-only baseline for GTEx ischemic time: indicator variables for age bracket, sex, Hardy type,
     collection centre (SMCENTER) and expression batch (SMGEBTCH); also without batch. Covariates + k = 30 panel
     (panel genes selected inside the training fold, z-scored, ridge on genes + covariates).
     Donor bootstrap (NBOOT) of the RMSE gain of covariates + panel over covariates alone.
  B. Published 30 transcripts of Antiga et al. (2021) as a fixed panel in GTEx: no gene selection; z-scoring and
     ridge coefficients learned in the training fold. Compared with the GTEx-selected k = 30 panel and with
     200 random 30-gene sets from the 13,664 shared genes (fixed sets, same CV).
Usage: python -I scripts/kovaryat_antiga.py <root> [NBOOT]
"""
import sys, json, importlib.util
import numpy as np, pandas as pd
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold

root = sys.argv[1]; NB = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
sys.argv = [sys.argv[0], root, '1', '1']
spec = importlib.util.spec_from_file_location('ga', f'{root}/scripts/gtex_gse_analiz.py')
ga = importlib.util.module_from_spec(spec); spec.loader.exec_module(ga)
XT, y, gtx = ga.XT, ga.y, ga.gtx
def r4(x): return round(float(x), 4)
D = lambda s: pd.get_dummies(pd.Series(s).astype(str), drop_first=True).to_numpy(float)
COV = {'cov_batch': np.column_stack([D(gtx.AGE), D(gtx.SEX), D(gtx.DTHHRDY), D(gtx.SMCENTER), D(gtx.SMGEBTCH)]),
       'cov_no_batch': np.column_stack([D(gtx.AGE), D(gtx.SEX), D(gtx.DTHHRDY), D(gtx.SMCENTER)])}
amap = json.load(open(f'{root}/veri/antiga30_gene_map.json'))
aid = [o['ensembl'][0] for o in amap]
XA = ga.logcpm(ga.Ct, ga.gtx_genes, aid)                       # GTEx log2 CPM of the 30 published transcripts
n_in_shared = int(sum(a in set(ga.shared) for a in aid))

def ridge(Xtr, ytr, Xte, scale=True):
    if scale:
        mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-9; Xtr, Xte = (Xtr - mu) / sd, (Xte - mu) / sd
    return RidgeCV(alphas=ga.ALPHAS).fit(Xtr, ytr).predict(Xte)
def cv(models, reps=5):
    """models: name -> f(tr, te) returning predictions for te. Returns mean metrics and per-donor mean squared error."""
    res = {m: [] for m in models}; se = {m: np.zeros(len(y)) for m in models}
    for rep in range(reps):
        pred = {m: np.zeros(len(y)) for m in models}
        for tr, te in KFold(10, shuffle=True, random_state=rep).split(XT):
            for m, f in models.items(): pred[m][te] = f(tr, te)
        for m in models: res[m].append(ga.metrics(pred[m], y)); se[m] += (pred[m] - y) ** 2 / reps
    return {m: {c: r4(np.mean([d[c] for d in res[m]])) for c in ['RMSE', 'MAE', 'rho', 'R2']} for m in models}, se
def panel_plus(C):
    def f(tr, te):
        P = ga.fit_panel(XT[tr], y[tr], 30)
        G = np.column_stack([XT[:, P['g']], C]); return ridge(G[tr], y[tr], G[te])
    return f
models = {'covariates_with_batch': lambda tr, te: ridge(COV['cov_batch'][tr], y[tr], COV['cov_batch'][te], scale=False),
          'covariates_no_batch': lambda tr, te: ridge(COV['cov_no_batch'][tr], y[tr], COV['cov_no_batch'][te], scale=False),
          'panel_k30': lambda tr, te: ga.predict_gtex(ga.fit_panel(XT[tr], y[tr], 30), XT[te]),
          'covariates_with_batch_plus_panel': panel_plus(COV['cov_batch']),
          'covariates_no_batch_plus_panel': panel_plus(COV['cov_no_batch']),
          'antiga30_fixed': lambda tr, te: ridge(XA[tr], y[tr], XA[te])}
M, se = cv(models)
def gain(a, b, seed):
    rng = np.random.default_rng(seed); d = []
    for _ in range(NB):
        ix = rng.integers(0, len(y), len(y)); d.append(np.sqrt(se[a][ix].mean()) - np.sqrt(se[b][ix].mean()))
    d = np.array(d); obs = np.sqrt(se[a].mean()) - np.sqrt(se[b].mean())
    return dict(rmse_gain=r4(obs), CI95=[r4(np.quantile(d, .025)), r4(np.quantile(d, .975))],
                p_two_sided=round(min(1.0, (2 * min(int((d <= 0).sum()), int((d >= 0).sum())) + 1) / (NB + 1)), 4))
R = dict(cv=M, n_batch_levels=int(gtx.SMGEBTCH.nunique()), antiga_in_gtex=len(aid), antiga_in_shared=n_in_shared,
         gain_panel_over_covariates_with_batch=gain('covariates_with_batch', 'covariates_with_batch_plus_panel', 91),
         gain_panel_over_covariates_no_batch=gain('covariates_no_batch', 'covariates_no_batch_plus_panel', 92),
         gain_selected_panel_over_antiga30=gain('antiga30_fixed', 'panel_k30', 93))
ga.log('A/B cv', M)

# random 30-gene sets (fixed sets, same CV splits)
rng = np.random.default_rng(101); rr, rho = [], []
for b in range(200):
    g = rng.choice(XT.shape[1], 30, replace=False)
    m, _ = cv({'r': lambda tr, te: ridge(XT[tr][:, g], y[tr], XT[te][:, g])}); rr.append(m['r']['RMSE']); rho.append(m['r']['rho'])
rr, rho = np.array(rr), np.array(rho); a = M['antiga30_fixed']
R['random30'] = dict(n=200, RMSE_mean=r4(rr.mean()), RMSE_q025=r4(np.quantile(rr, .025)), RMSE_q975=r4(np.quantile(rr, .975)),
                     RMSE_min=r4(rr.min()), rho_mean=r4(rho.mean()), rho_q975=r4(np.quantile(rho, .975)), rho_max=r4(rho.max()),
                     antiga_RMSE_percentile=r4((rr <= a['RMSE']).mean() * 100), antiga_rho_percentile=r4((rho <= a['rho']).mean() * 100),
                     p_antiga_better_than_random_RMSE=round((int((rr <= a['RMSE']).sum()) + 1) / 201, 4))
ga.log('random30', R['random30'])
json.dump(R, open(f'{root}/sonuclar/gtex_gse/kovaryat_antiga.json', 'w'), indent=1)
ga.log('done')
