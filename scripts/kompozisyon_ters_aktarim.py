"""Local re-runs of analyses that were previously available only from the OpenScientist job, so that every number in
the paper comes from one pipeline (results -> sonuclar/gtex_gse/kompozisyon_ters_aktarim.json and fig_data.npz).

Reuses data and helpers of scripts/gtex_gse_analiz.py.
  1. Age coding sensitivity of the gene-level replication (age bracket as dummies [primary] vs ordinal code).
  2. Composition axis: mean z of 9 myeloid minus mean z of 10 lymphoid marker genes (z within cohort); association
     with time; k = 30 panel with marker genes excluded and selection on axis-residualised GTEx data (inside folds),
     transfer with GSE163207 features residualised on the GSE163207 axis.
  3. Reverse transfer: 30-gene panel selected by |r| inside LOIO folds of GSE163207 (z-scored, ridge) -> held-out
     within-individual rho; panel selected on all GSE163207 -> GTEx (genes z-scored within GTEx) Spearman rho;
     within-individual permutation null with reselection (NPERM).
  4. Data for the replication figure (t vectors, one 10-fold repeat of GTEx out-of-fold predictions, transfer scores).
Usage: python -I scripts/kompozisyon_ters_aktarim.py <root> [NPERM]
"""
import sys, json, importlib.util
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold

root = sys.argv[1]; NP = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
sys.argv = [sys.argv[0], root, str(NP), str(NP)]
spec = importlib.util.spec_from_file_location('ga', f'{root}/scripts/gtex_gse_analiz.py')
ga = importlib.util.module_from_spec(spec); spec.loader.exec_module(ga)
XT, XG, y, ypm, ind, uind, eval_ind, sym = ga.XT, ga.XG, ga.y, ga.ypm, ga.ind, ga.uind, ga.eval_ind, ga.sym
log = ga.log; R = {}
def pval(null, v): return round((int((np.asarray(null) >= v).sum()) + 1) / (len(null) + 1), 4)
def within(p, yy=ypm):
    return {i: float(spearmanr(yy[ind == i], p[ind == i])[0]) for i in eval_ind}

# 1. age coding
g = ga.gtx; tG = ga.tstats(XG, ypm, ga.ind_dum)
age_ord = g.AGE.astype('category').cat.codes.to_numpy(float)[:, None]
C_ord = np.column_stack([ga.dummies(g.SEX), age_ord, ga.dummies(g.DTHHRDY), ga.dummies(g.SMCENTER)])
tT = ga.tstats(XT, y, ga.COVS['cov']); tT_ord = ga.tstats(XT, y, C_ord)
R['age_coding'] = dict(rho_age_dummies=round(ga.srho(tT, tG), 4), rho_age_ordinal=round(ga.srho(tT_ord, tG), 4),
                       conc_topGTEx_50_age_ordinal=ga.concord(tT_ord, tG, 50))
log('1', R['age_coding'])

# 2. composition axis
myel = ['CSF3R', 'FCGR3B', 'S100A8', 'S100A9', 'CXCR2', 'CD14', 'LYZ', 'CSF1R', 'FCGR3A']
lym = ['CD3E', 'CD3D', 'CD2', 'CD79A', 'MS4A1', 'CD8A', 'IL7R', 'NKG7', 'CD247', 'LCK']
pos = {s: i for i, s in enumerate(sym)}
mi = [pos[s] for s in myel if s in pos]; li = [pos[s] for s in lym if s in pos]
def z(M): return (M - M.mean(0)) / (M.std(0) + 1e-9)
def axis(M): Z = z(M); return Z[:, mi].mean(1) - Z[:, li].mean(1)
aT, aG = axis(XT), axis(XG)
marker = np.zeros(XT.shape[1], bool); marker[mi + li] = True
P = ga.fit_panel(XT, y, 30, aT[:, None], exclude=marker)
cv = ga.gtex_cv(30, aT[:, None], exclude=marker)
XG_orig = ga.XG
ga.XG = ga.resid(XG, aG[:, None])[0]
tr = ga.transfer(P)
ga.XG = XG_orig
R['composition'] = dict(n_myeloid=len(mi), n_lymphoid=len(li),
    gtex_axis_vs_time_rho=round(float(spearmanr(aT, y)[0]), 3), gtex_axis_vs_time_p=round(float(spearmanr(aT, y)[1]), 3),
    gse_axis_within_rho_mean=round(float(np.mean(list(within(aG).values()))), 3),
    gse_myeloid_within_rho_mean=round(float(np.mean(list(within(z(XG)[:, mi].mean(1)).values()))), 3),
    gse_lymphoid_within_rho_mean=round(float(np.mean(list(within(z(XG)[:, li].mean(1)).values()))), 3),
    adjusted_panel_gtex_cv_partial=cv, adjusted_panel_transfer=dict(within_rho_mean=tr['within_rho_mean'], LOIOcal_RMSE=tr['LOIOcal_RMSE']),
    adjusted_panel_overlap_with_primary=int(len(set(P['g']) & set(ga.fit_panel(XT, y, 30)['g']))))
log('2', R['composition'])

# 3. reverse transfer
def gse_panel(rows, yy, k=30):
    Xs = XG[rows]; ys = yy[rows]
    Xc = Xs - Xs.mean(0); yc = ys - ys.mean()
    r = Xc.T @ yc / np.sqrt((Xc ** 2).sum(0) * (yc ** 2).sum() + 1e-12); gg = np.argsort(-np.abs(r))[:k]
    mu, sd = Xs[:, gg].mean(0), Xs[:, gg].std(0) + 1e-9
    return gg, mu, sd, RidgeCV(alphas=ga.ALPHAS).fit((Xs[:, gg] - mu) / sd, ys), r[gg]
pred = np.zeros(len(ypm))
for i in uind:
    trr = np.where(ind != i)[0]; te = ind == i
    gg, mu, sd, m, _ = gse_panel(trr, ypm); pred[te] = m.predict((XG[te][:, gg] - mu) / sd)
wl = within(pred)
gg, mu, sd, m, rg = gse_panel(np.arange(len(ypm)), ypm)
def to_gtex(gg, m): return float(spearmanr(z(XT[:, gg]) @ m.coef_, y)[0])
obs = to_gtex(gg, m)
rng = np.random.default_rng(51); null = []
for b in range(NP):
    yp = ypm.copy()
    for i in uind:
        ix = np.where(ind == i)[0]; yp[ix] = rng.permutation(ypm[ix])
    g2, _, _, m2, _ = gse_panel(np.arange(len(ypm)), yp); null.append(to_gtex(g2, m2))
R['reverse_transfer'] = dict(loio_within_rho_mean=round(float(np.mean(list(wl.values()))), 3),
    loio_within_rho={k: round(v, 2) for k, v in wl.items()}, loio_RMSE=round(float(np.sqrt(np.mean((pred - ypm) ** 2))), 2),
    gse_panel_to_gtex_rho=round(obs, 3), perm_null_mean=round(float(np.mean(null)), 3), perm_null_q975=round(float(np.quantile(null, .975)), 3),
    perm_p=pval(null, obs), n_down=int((rg < 0).sum()), n_up=int((rg > 0).sum()),
    overlap_with_gtex_panel=int(len(set(gg) & set(ga.fit_panel(XT, y, 30)['g']))), genes=[str(sym[j]) for j in gg])
log('3', R['reverse_transfer'])

# 4. figure data
P30 = ga.fit_panel(XT, y, 30); oof = np.zeros(len(y))
for trr, te in KFold(10, shuffle=True, random_state=0).split(XT):
    Pf = ga.fit_panel(XT[trr], y[trr], 30); oof[te] = ga.predict_gtex(Pf, XT[te])
score = ga.zscore_gse(P30['g']) @ P30['m'].coef_ + P30['m'].intercept_
R['figure_oof_repeat0'] = dict(RMSE=round(float(np.sqrt(np.mean((oof - y) ** 2))), 3), rho=round(float(spearmanr(oof, y)[0]), 3))
np.savez(f'{root}/sonuclar/gtex_gse/fig_data.npz', tT=tT, tG=tG, oof=oof, y=y, score=score, ypm=ypm, ind=ind.astype(str))
json.dump(R, open(f'{root}/sonuclar/gtex_gse/kompozisyon_ters_aktarim.json', 'w'), indent=1, default=str)
log('done', R['figure_oof_repeat0'])
