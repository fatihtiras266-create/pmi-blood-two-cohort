"""Methodological study on GSE163207 alone, re-run in the same pipeline as the two-cohort analysis
(results -> sonuclar/yontemsel/yontemsel.json).

Preprocessing identical to scripts/gtex_gse_analiz.py for GSE163207: Ensembl-ID counts (veri/pmi_counts_ensembl.csv),
log2(CPM + 1) with library size from all counted genes, expression filter >= 10 reads in >= 10% of samples.
One model for every row of the decomposition: z-scoring inside the training fold + elastic net (l1_ratio 0.3,
50-value lambda path; lambda by inner leave-one-training-individual-out CV for LOIO, inner random 10-fold for
sample-level CV). Gene selection = top-k by |Pearson r| with PMI on the samples given to the selector.

  1. Published 30 transcripts (Antiga et al. 2021; mapped by Ensembl ID) held fixed: 10 x random 5-fold CV, LOIO;
     individual bootstrap of RMSE minus LOIO mean baseline.
  2. Genes selected on all 54 samples, then LOIO (k = 5, 10, 30).
  3. Same as 2 with PMI permuted within individual before selection (k = 30; NPERM permutations).
  4. Genes selected inside each LOIO training fold (k = 5, 10, 30); per-individual bias for k = 10.
  5. In-fold selection under random sample-level 5-fold CV x 5 (k = 5, 10, 30).
  6. Between-individual share of gene variance (median over filtered genes).
  7. Within-person elapsed-time model: expression and PMI centred on each individual's mean; genes ranked by
     mean within-individual r over training individuals; LOIO; RMSE against the zero-change baseline;
     within-individual permutation null for k = 10.
Usage: python -I scripts/yontemsel_analiz.py <root> [NPERM]
"""
import sys, os, json, time, warnings
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from sklearn.linear_model import ElasticNetCV
from sklearn.model_selection import KFold, GroupKFold

root = sys.argv[1]; NPERM = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
out = f'{root}/sonuclar/yontemsel'; os.makedirs(out, exist_ok=True)
T0 = time.time()
def log(*a): print(f'[{time.time() - T0:7.1f}s]', *a, flush=True)

df = pd.read_csv(f'{root}/veri/pmi_counts_ensembl.csv')
genes = [c for c in df.columns if c.startswith('ENSG')]
C = df[genes].to_numpy(float)
L = np.log2(C / C.sum(1, keepdims=True) * 1e6 + 1)
keep = (C >= 10).sum(0) >= np.ceil(0.10 * len(df))
X = L[:, keep]; gkeep = np.array(genes)[keep]
y = df.pmi_hours.to_numpy(float); ind = df.individual_id.to_numpy(); uind = np.unique(ind)
amap = json.load(open(f'{root}/veri/antiga30_gene_map.json'))
aidx = pd.Index(genes).get_indexer([o['ensembl'][0] for o in amap]); assert (aidx >= 0).all()
XA = L[:, aidx]
log('filtered genes', X.shape[1], 'published genes found', len(aidx), 'of which pass filter', int(keep[aidx].sum()))
R = dict(n_filtered_genes=int(X.shape[1]), n_published_found=int(len(aidx)), n_published_pass_filter=int(keep[aidx].sum()))

def rmse(p, t): return float(np.sqrt(np.mean((p - t) ** 2)))
def enet(Xtr, ytr, cv):
    warnings.filterwarnings('ignore')
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-9
    m = ElasticNetCV(l1_ratio=0.3, n_alphas=50, cv=cv, max_iter=50000).fit((Xtr - mu) / sd, ytr)
    return lambda Xte: m.predict((Xte - mu) / sd)
def topk(Xs, ys, k):
    Xc = Xs - Xs.mean(0); yc = ys - ys.mean()
    r = Xc.T @ yc / np.sqrt((Xc ** 2).sum(0) * (yc ** 2).sum() + 1e-12); return np.argsort(-np.abs(r))[:k]
def inner_loio(tr): return list(GroupKFold(len(np.unique(ind[tr]))).split(tr, groups=ind[tr]))
def loio(Xf, yy, k=None, select='none'):
    """LOIO predictions. select: 'none' (fixed columns), 'infold' (top-k inside training fold)."""
    p = np.zeros(len(yy)); base = np.zeros(len(yy))
    for i in uind:
        te = np.where(ind == i)[0]; tr = np.where(ind != i)[0]
        cols = topk(Xf[tr], yy[tr], k) if select == 'infold' else slice(None)
        f = enet(Xf[tr][:, cols], yy[tr], inner_loio(tr)); p[te] = f(Xf[te][:, cols]); base[te] = yy[tr].mean()
    return p, base
def stats(p, base, yy=y):
    return dict(RMSE=round(rmse(p, yy), 2), baseline_RMSE=round(rmse(base, yy), 2), r=round(float(np.corrcoef(p, yy)[0, 1]), 2),
                R2=round(float(1 - np.sum((p - yy) ** 2) / np.sum((yy - yy.mean()) ** 2)), 2))
def boot_diff(p, base, n=1000, seed=1):
    rng = np.random.default_rng(seed); d = []
    for _ in range(n):
        ix = np.concatenate([np.where(ind == g)[0] for g in rng.choice(uind, len(uind), replace=True)])
        d.append(rmse(p[ix], y[ix]) - rmse(base[ix], y[ix]))
    return [round(float(np.percentile(d, 2.5)), 2), round(float(np.percentile(d, 97.5)), 2)]
def perm_within(seed):
    rng = np.random.default_rng(seed); yp = y.copy()
    for i in uind:
        ix = np.where(ind == i)[0]; yp[ix] = rng.permutation(y[ix])
    return yp

# 1. fixed published panel
reps = []
for rep in range(10):
    p = np.zeros(len(y))
    for tr, te in KFold(5, shuffle=True, random_state=rep).split(XA):
        p[te] = enet(XA[tr], y[tr], KFold(10, shuffle=True, random_state=100 + rep))(XA[te])
    reps.append(rmse(p, y))
pA, bA = loio(XA, y)
R['fixed_published_random5fold_x10'] = dict(RMSE_mean=round(float(np.mean(reps)), 2), RMSE_SD=round(float(np.std(reps, ddof=1)), 2),
                                            RMSE_range=[round(min(reps), 2), round(max(reps), 2)])
R['fixed_published_LOIO'] = stats(pA, bA) | dict(RMSE_minus_baseline=round(rmse(pA, y) - rmse(bA, y), 2), boot95_diff=boot_diff(pA, bA))
log('1', R['fixed_published_random5fold_x10'], R['fixed_published_LOIO'])

# 2. full-data selection then LOIO
R['fulldata_selection_LOIO'] = {}
for k in [5, 10, 30]:
    cols = topk(X, y, k); p, b = loio(X[:, cols], y)
    R['fulldata_selection_LOIO'][k] = stats(p, b)
log('2', R['fulldata_selection_LOIO'])

# 3. permutation null of full-data selection (k = 30)
def one(seed):
    yp = perm_within(seed); cols = topk(X, yp, 30); p, _ = loio(X[:, cols], yp); return rmse(p, yp)
null = np.array(Parallel(n_jobs=-1)(delayed(one)(s) for s in range(10000, 10000 + NPERM)))
obs = R['fulldata_selection_LOIO'][30]['RMSE']
R['fulldata_selection_perm_null_k30'] = dict(n=NPERM, null_mean=round(float(null.mean()), 2), null_p5=round(float(np.percentile(null, 5)), 2),
    null_min=round(float(null.min()), 2), null_max=round(float(null.max()), 2), n_le_obs=int((null <= obs).sum()),
    p=round((int((null <= obs).sum()) + 1) / (NPERM + 1), 4))
log('3', R['fulldata_selection_perm_null_k30'])

# 4. in-fold selection LOIO
R['infold_selection_LOIO'] = {}
for k in [5, 10, 30]:
    p, b = loio(X, y, k, 'infold'); R['infold_selection_LOIO'][k] = stats(p, b) | dict(boot95_diff=boot_diff(p, b))
    if k == 10:
        R['infold_k10_per_individual'] = {i: dict(bias=round(float((p - y)[ind == i].mean()), 1), RMSE=round(rmse(p[ind == i], y[ind == i]), 1),
                                                  within_r=round(float(np.corrcoef(p[ind == i], y[ind == i])[0, 1]), 2) if (ind == i).sum() > 3 else None)
                                          for i in uind}
log('4', R['infold_selection_LOIO'], R['infold_k10_per_individual'])

# 5. in-fold selection, random sample-level 5-fold x 5
R['infold_selection_random5fold_x5'] = {}
for k in [5, 10, 30]:
    rr, cc = [], []
    for rep in range(5):
        p = np.zeros(len(y))
        for tr, te in KFold(5, shuffle=True, random_state=rep).split(X):
            cols = topk(X[tr], y[tr], k); p[te] = enet(X[tr][:, cols], y[tr], KFold(10, shuffle=True, random_state=100 + rep))(X[te][:, cols])
        rr.append(rmse(p, y)); cc.append(float(np.corrcoef(p, y)[0, 1]))
    R['infold_selection_random5fold_x5'][k] = dict(RMSE=round(float(np.mean(rr)), 2), r=round(float(np.mean(cc)), 2))
log('5', R['infold_selection_random5fold_x5'])

# 6. between-individual variance share
D = pd.DataFrame(X); grp = D.groupby(ind)
between = ((grp.mean() - D.mean()) ** 2).mul(grp.size(), axis=0).sum() / len(D)
R['median_between_individual_variance_share'] = round(float(np.median(between / D.var(ddof=0))), 2)
log('6', R['median_between_individual_variance_share'])

# 7. within-person elapsed-time model
def centre(M):
    M = M.copy().astype(float)
    for i in uind: M[ind == i] -= M[ind == i].mean(0)
    return M
Xc = centre(X)
def within_loio(yy, k):
    yc = centre(yy[:, None])[:, 0]; p = np.zeros(len(yy))
    for i in uind:
        te = np.where(ind == i)[0]; tr = np.where(ind != i)[0]
        rs = []
        for j in np.unique(ind[tr]):
            ix = np.where(ind == j)[0]; xj = Xc[ix]; yj = yc[ix]
            rs.append((xj.T @ yj) / np.sqrt((xj ** 2).sum(0) * (yj ** 2).sum() + 1e-12))
        cols = np.argsort(-np.abs(np.mean(rs, 0)))[:k]
        p[te] = enet(Xc[tr][:, cols], yc[tr], inner_loio(tr))(Xc[te][:, cols])
    return rmse(p, yc), rmse(np.zeros(len(yc)), yc)
R['within_person_model'] = {}
for k in [5, 10, 30]:
    e, z = within_loio(y, k); R['within_person_model'][k] = dict(RMSE=round(e, 2), zero_change_baseline_RMSE=round(z, 2))
nullw = np.array(Parallel(n_jobs=-1)(delayed(lambda s: within_loio(perm_within(s), 10)[0])(s) for s in range(20000, 20000 + NPERM)))
ow = R['within_person_model'][10]['RMSE']
R['within_person_model']['perm_null_k10'] = dict(n=NPERM, null_mean=round(float(nullw.mean()), 2),
                                                 p=round((int((nullw <= ow).sum()) + 1) / (NPERM + 1), 4))
log('7', R['within_person_model'])
json.dump(R, open(f'{out}/yontemsel.json', 'w'), indent=1, default=str)
log('done')
