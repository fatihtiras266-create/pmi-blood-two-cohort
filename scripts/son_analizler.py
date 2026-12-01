"""Final reviewer-requested analyses, all exploratory/sensitivity (results -> sonuclar/gtex_gse/son_analizler.json).
Reuses data, preprocessing and helpers of scripts/gtex_gse_analiz.py.

  1. Generic degradation/quality clock.
     GTEx proxies: RIN (SMRIN), RNA-SeQC metrics (mean 3' bias SM3PBMN, exonic SMEXNCRT, intronic SMNTRNRT,
     intergenic SMNTERRT, rRNA SMRRNART, median transcript-coverage CV SMMDCVCV, genes detected SMGNSDTC),
     mitochondrial read fraction (MT genes / all genes in the GTEx count file) and expression PC1 (PCA fitted
     inside each training fold on the 13,664 shared genes).
     GTEx 10-fold CV x 5 (same splits as the panel): proxies alone (z-scored, ridge), panel alone (k = 30), panel +
     proxies; donor bootstrap of the per-donor squared-error difference (proxies vs proxies + panel).
     GSE163207 proxies (count-based; no BAM files): expression PC1 (sign aligned with GTEx PC1 loadings, label-free),
     mitochondrial fraction, HTSeq __no_feature rate, ERCC spike-in fraction, multimapping rate, genes detected.
     Within-individual Spearman of each proxy with PMI; frozen k = 30 panel score after removing the proxies
     (OLS with individual fixed effects; residual within-individual Spearman), within-individual permutation null.
  2. Panel sizes k = 50, 100, 200 (selection inside training folds), as in the primary panel-size table.
  3. Alternative explanation of the histone signal: reticulocyte, immature-granulocyte and proliferation marker
     scores (mean z within cohort) vs time and vs a histone score (39 replication-dependent histone genes).
  4. Full-refit bootstrap of transfer and LOIO calibration: GTEx donors and GSE163207 individuals resampled;
     panel reselected, ridge refitted, GSE163207 z-scoring and LOIO calibration redone in every replicate.
Usage: python -I scripts/son_analizler.py <root> [NPERM]
"""
import sys, re, gzip, json, importlib.util
import numpy as np, pandas as pd
from scipy.stats import spearmanr, kruskal
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold

root = sys.argv[1]; NP = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
sys.argv = [sys.argv[0], root, str(NP), str(NP)]
spec = importlib.util.spec_from_file_location('ga', f'{root}/scripts/gtex_gse_analiz.py')
ga = importlib.util.module_from_spec(spec); spec.loader.exec_module(ga)
XT, XG, y, ypm, ind, uind, eval_ind, sym, shared = ga.XT, ga.XG, ga.y, ga.ypm, ga.ind, ga.uind, ga.eval_ind, ga.sym, ga.shared
log = ga.log; R = {}
def pval_ge(null, v): return round((int((np.asarray(null) >= v).sum()) + 1) / (len(null) + 1), 4)
def within(p, yy=ypm, inds=None):
    inds = eval_ind if inds is None else inds
    return float(np.mean([spearmanr(yy[ind == i], p[ind == i])[0] for i in inds]))
def z(M): return (M - M.mean(0)) / (M.std(0) + 1e-9)
def r3(x): return round(float(x), 3)

# ---------------- proxies ----------------
gtx = ga.gtx
sa = pd.read_csv(f'{root}/veri/gtex/ham/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt', sep='\t', low_memory=False).set_index('SAMPID')
QC = ['SMRIN', 'SM3PBMN', 'SMEXNCRT', 'SMNTRNRT', 'SMNTERRT', 'SMRRNART', 'SMMDCVCV', 'SMGNSDTC']
PT = sa.loc[gtx.SAMPID, QC].astype(float).reset_index(drop=True)
ann = pd.read_csv(f'{root}/veri/gtex/gtex_gene_annotation.csv')
mt_ids = set(ann.loc[ann.gene_symbol.astype(str).str.startswith('MT-'), 'ensembl'])
# mitochondrial fraction from the full GTEx count file (all genes)
with gzip.open(f'{root}/veri/gtex/ham/gene_reads_adult_gtex_v11_whole_blood.gct.gz', 'rt') as f:
    f.readline(); f.readline(); hdr = f.readline().rstrip('\n').split('\t')
    want = {s: j for j, s in enumerate(hdr) if s in set(gtx.SAMPID)}
    tot = np.zeros(len(hdr)); mt = np.zeros(len(hdr))
    for line in f:
        p = line.rstrip('\n').split('\t'); v = np.array(p[2:], float)
        tot[2:] += v
        if p[0].split('.')[0] in mt_ids: mt[2:] += v
PT['mito_frac'] = [mt[want[s]] / tot[want[s]] for s in gtx.SAMPID]
R['gtex_proxy_spearman_with_time'] = {c: dict(rho=r3(spearmanr(PT[c], y)[0]), p=float(f'{spearmanr(PT[c], y)[1]:.3g}')) for c in PT.columns}
log('gtex proxies', R['gtex_proxy_spearman_with_time'])

def pc1_fit(X):
    mu = X.mean(0); U, S, Vt = np.linalg.svd(X - mu, full_matrices=False); return mu, Vt[0]
def cv_models(k=30, reps=5):
    """Same KFold splits as ga.gtex_cv; returns per-donor mean squared errors (over repeats) and metrics."""
    res = {m: [] for m in ['proxies', 'panel', 'panel_proxies']}; se = {m: np.zeros(len(y)) for m in res}
    for rep in range(reps):
        pred = {m: np.zeros(len(y)) for m in res}
        for tr, te in KFold(10, shuffle=True, random_state=rep).split(XT):
            mu, v = pc1_fit(XT[tr]); pc_tr = (XT[tr] - mu) @ v; pc_te = (XT[te] - mu) @ v
            Q = PT.to_numpy(float); Qtr = np.column_stack([Q[tr], pc_tr]); Qte = np.column_stack([Q[te], pc_te])
            qm, qs = Qtr.mean(0), Qtr.std(0) + 1e-9; Qtr, Qte = (Qtr - qm) / qs, (Qte - qm) / qs
            pred['proxies'][te] = RidgeCV(alphas=ga.ALPHAS).fit(Qtr, y[tr]).predict(Qte)
            P = ga.fit_panel(XT[tr], y[tr], k); pred['panel'][te] = ga.predict_gtex(P, XT[te])
            Ztr = (XT[tr][:, P['g']] - P['mu']) / P['sd']; Zte = (XT[te][:, P['g']] - P['mu']) / P['sd']
            pred['panel_proxies'][te] = RidgeCV(alphas=ga.ALPHAS).fit(np.column_stack([Ztr, Qtr]), y[tr]).predict(np.column_stack([Zte, Qte]))
        for m in res:
            res[m].append(ga.metrics(pred[m], y)); se[m] += (pred[m] - y) ** 2 / reps
    out = {m: {c: r3(np.mean([d[c] for d in res[m]])) for c in ['RMSE', 'MAE', 'rho', 'R2']} for m in res}
    return out, se
cvp, se = cv_models()
rng = np.random.default_rng(61); d = []
for b in range(NP):
    ix = rng.integers(0, len(y), len(y)); d.append(np.sqrt(se['proxies'][ix].mean()) - np.sqrt(se['panel_proxies'][ix].mean()))
d = np.array(d)
R['gtex_cv_proxy_models'] = cvp | dict(rmse_gain_panel_over_proxies=r3(np.sqrt(se['proxies'].mean()) - np.sqrt(se['panel_proxies'].mean())),
    rmse_gain_CI95=[r3(np.quantile(d, .025)), r3(np.quantile(d, .975))], p_two_sided=round(min(1.0, (2 * min(int((d <= 0).sum()), int((d >= 0).sum())) + 1) / (NP + 1)), 4),
    proxy_list=list(PT.columns) + ['PC1'])
log('gtex cv', R['gtex_cv_proxy_models'])

# GSE163207 proxies
gse = ga.gse; gse_genes = ga.gse_genes; Cg = ga.Cg
ann77 = pd.read_csv(f'{root}/ham/annotation/ens77_genes.tsv', sep='\t', header=None, names=['id', 'name', 'bt', 'chrom'])
mt77 = set(ann77.loc[ann77.chrom == 'MT', 'id'])
mtcols = [j for j, g in enumerate(gse_genes) if g in mt77]
info = pd.read_csv(f'{root}/veri/sample_info_geo.csv').set_index('geo_accession')
hts = {}
for sid in gse.sample_id:
    fn = info.loc[sid, 'file']; dd = {}
    with gzip.open(f'{root}/ham/GSE163207/raw/{fn}', 'rt') as f:
        for line in f:
            k, v = line.rstrip('\n').split('\t'); v = float(v)
            if k.startswith('__'): dd[k] = v
            elif k.startswith('ERCC'): dd['ercc'] = dd.get('ercc', 0) + v
            else: dd['genes'] = dd.get('genes', 0) + v
    hts[sid] = dd
H = pd.DataFrame(hts).T.loc[gse.sample_id]
PG = pd.DataFrame(index=range(len(gse)))
PG['mito_frac'] = Cg[:, mtcols].sum(1) / Cg.sum(1)
PG['no_feature_rate'] = (H['__no_feature'] / (H['genes'] + H['__no_feature'] + H['__ambiguous'])).to_numpy()
R['gse_ercc_total_counts'] = float(H['ercc'].sum())  # no spike-ins detected -> proxy not usable
PG['multimap_rate'] = (H['__alignment_not_unique'] / (H['genes'] + H['__no_feature'] + H['__ambiguous'] + H['__alignment_not_unique'])).to_numpy()
PG['genes_detected'] = (Cg >= 5).sum(1)
muT, vT = pc1_fit(XT); muG, vG = pc1_fit(XG)
sgn = np.sign(np.corrcoef(vT, vG)[0, 1]); PG['PC1'] = (XG - muG) @ (vG * sgn)
R['pc1_loading_corr_gtex_gse'] = r3(abs(np.corrcoef(vT, vG)[0, 1]))
R['gtex_pc1_spearman_with_time_insample'] = r3(spearmanr((XT - muT) @ vT, y)[0])
R['gse_gtex_pc1_projected_within_rho'] = r3(within((XG - XG.mean(0)) @ vT))
R['gse_proxy_within_rho'] = {c: r3(within(PG[c].to_numpy(float))) for c in PG.columns}
log('gse proxies', R['gse_proxy_within_rho'])
Pp = PG.to_numpy(float)
def partial_within(score, yy, cols=None):
    Q = Pp if cols is None else PG[cols].to_numpy(float)
    C = np.column_stack([ga.ind_dum, (Q - Q.mean(0)) / Q.std(0)])
    s_r = ga.resid(score[:, None], C)[0][:, 0]; y_r = ga.resid(yy[:, None], C)[0][:, 0]
    return within(s_r, y_r)
R['gse_panel_partial'] = {}
for k in [20, 30]:
    P = ga.fit_panel(XT, y, k); s = ga.zscore_gse(P['g']) @ P['m'].coef_
    noPC = [c for c in PG.columns if c != 'PC1']
    obs = partial_within(s, ypm); obs2 = partial_within(s, ypm, noPC); rng = np.random.default_rng(71); null, null2 = [], []
    for b in range(NP):
        yp = ypm.copy()
        for i in uind:
            ix = np.where(ind == i)[0]; yp[ix] = rng.permutation(ypm[ix])
        null.append(partial_within(s, yp)); null2.append(partial_within(s, yp, noPC))
    R['gse_panel_partial'][k] = dict(within_rho_original=r3(within(s)), within_rho_after_proxies=r3(obs),
                                     null_mean=r3(np.mean(null)), null_q975=r3(np.quantile(null, .975)), p=pval_ge(null, obs),
                                     within_rho_after_proxies_noPC1=r3(obs2), p_noPC1=pval_ge(null2, obs2))
log('gse partial', R['gse_panel_partial'])

# ---------------- 2. larger panels ----------------
R['larger_k'] = {}
for k in [50, 100, 200]:
    cv = ga.gtex_cv(k); P = ga.fit_panel(XT, y, k); tr = ga.transfer(P); null = ga.transfer_perm(k)
    tr['perm_within_rho'] = dict(n=len(null), null_mean=r3(null.mean()), null_q975=r3(np.quantile(null, .975)), p=pval_ge(null, tr['within_rho_mean']))
    hist = np.array([bool(re.match(r'^(H1-|H2AC|H2BC|H3C|H4C|H2AW|H2BW|H1F|HIST)', str(sym[g]))) for g in P['g']])
    R['larger_k'][k] = dict(gtex_cv=cv, transfer=tr, n_histone=int(hist.sum()))
    log('k', k, cv['RMSE'], cv['rho'], tr['within_rho_mean'], tr['LOIOcal_RMSE'], tr['perm_within_rho']['p'])

# ---------------- 3. histone alternative ----------------
sets = dict(reticulocyte=['ALAS2', 'SLC4A1', 'CA1', 'AHSP', 'GYPA', 'SNCA'],
            immature_granulocyte=['DEFA4', 'ELANE', 'MPO', 'CEACAM8', 'LTF', 'CAMP', 'LCN2', 'MMP8', 'BPI', 'OLFM4', 'CRISP3'],
            proliferation=['MKI67', 'TOP2A', 'CCNB1', 'CDK1', 'TYMS', 'MCM2', 'PCNA', 'UBE2C', 'BIRC5', 'RRM2'])
pos = {s: i for i, s in enumerate(sym)}
histi = [i for i, s in enumerate(sym) if re.match(r'^(H1-|H2AC|H2BC|H3C|H4C|H2AW|H2BW|H1F|HIST)', str(s))]
def scores(X):
    Z = z(X); out = {n: Z[:, [pos[s] for s in v if s in pos]].mean(1) for n, v in sets.items()}
    out['histone'] = Z[:, histi].mean(1); return out
sT, sG = scores(XT), scores(XG)
H3 = dict(markers_present={n: [s for s in v if s in pos] for n, v in sets.items()}, n_histone=len(histi), gtex={}, gse={})
for n in sT:
    r, p = spearmanr(sT[n], y); H3['gtex'][n] = dict(rho_time=r3(r), p_time=float(f'{p:.3g}'))
    if n != 'histone':
        r2, p2 = spearmanr(sT[n], sT['histone']); H3['gtex'][n] |= dict(rho_histone=r3(r2), p_histone=float(f'{p2:.3g}'))
M = np.column_stack([sT[n] for n in sets]); hr = ga.resid(sT['histone'][:, None], M)[0][:, 0]; yr = ga.resid(y[:, None], M)[0][:, 0]
r, p = spearmanr(hr, yr); H3['gtex']['histone_partial_time_given_markers'] = dict(rho=r3(r), p=float(f'{p:.3g}'))
Cc = ga.COVS['cov_RIN']; hr2 = ga.resid(sT['histone'][:, None], np.column_stack([Cc, M]))[0][:, 0]; yr2 = ga.resid(y[:, None], np.column_stack([Cc, M]))[0][:, 0]
r, p = spearmanr(hr2, yr2); H3['gtex']['histone_partial_time_given_markers_cov_RIN'] = dict(rho=r3(r), p=float(f'{p:.3g}'))
H3['gtex']['histone_by_hardy_kruskal_p'] = float(f"{kruskal(*[sT['histone'][gtx.DTHHRDY.to_numpy() == h] for h in [1, 2, 3, 4]]).pvalue:.3g}")
H3['gtex']['histone_by_hardy_median'] = {int(h): r3(np.median(sT['histone'][gtx.DTHHRDY.to_numpy() == h])) for h in [1, 2, 3, 4]}
r, p = spearmanr(sT['histone'], gtx.SMRIN); H3['gtex']['histone_vs_RIN'] = dict(rho=r3(r), p=float(f'{p:.3g}'))
for n in sG:
    H3['gse'][n] = dict(within_rho_time=r3(within(sG[n])))
    if n != 'histone':
        a = ga.resid(sG[n][:, None], ga.ind_dum)[0][:, 0]; b_ = ga.resid(sG['histone'][:, None], ga.ind_dum)[0][:, 0]
        H3['gse'][n]['rho_histone_within_centred'] = r3(spearmanr(a, b_)[0])
R['histone_alternative'] = H3
log('hist', H3['gtex'], H3['gse'])

# ---------------- 4. full-refit bootstrap ----------------
def calib(g, coef, icpt, rows, grp):
    """LOIO calibration on GSE rows (bootstrap sample); grp = original individual id per row (copies left out together)."""
    Xs = XG[rows][:, g]; ys = ypm[rows]; p_all = z(Xs) @ coef + icpt
    cal = np.zeros(len(rows)); base = np.zeros(len(rows))
    for i in np.unique(grp):
        te = grp == i; trm = ~te
        mu, sd = Xs[trm].mean(0), Xs[trm].std(0) + 1e-9; pz = (Xs - mu) / sd @ coef + icpt
        ab, *_ = np.linalg.lstsq(np.column_stack([np.ones(trm.sum()), pz[trm]]), ys[trm], rcond=None)
        cal[te] = ab[0] + ab[1] * pz[te]; base[te] = ys[trm].mean()
    return np.sqrt(np.mean((cal - ys) ** 2)), np.sqrt(np.mean((base - ys) ** 2)), p_all, ys
FB = {}
for k in [20, 30]:
    rng = np.random.default_rng(81); cr, br, dr, wr = [], [], [], []
    for b in range(NP):
        jx = rng.integers(0, len(y), len(y)); P = ga.fit_panel(XT[jx], y[jx], k)
        pick = rng.choice(uind, len(uind), replace=True)
        rows = np.concatenate([np.where(ind == i)[0] for i in pick]); grp = np.concatenate([[i] * (ind == i).sum() for i in pick])
        lab = np.concatenate([[f'{i}#{c}'] * (ind == i).sum() for c, i in enumerate(pick)])
        c_, b_, p_all, ys = calib(P['g'], P['m'].coef_, P['m'].intercept_, rows, grp)
        cr.append(c_); br.append(b_); dr.append(b_ - c_)
        w = [spearmanr(ys[lab == L], p_all[lab == L])[0] for L in np.unique(lab) if (lab == L).sum() >= 5]
        wr.append(np.mean(w) if w else np.nan)
    q = lambda a: [round(float(np.nanquantile(a, .025)), 2), round(float(np.nanquantile(a, .975)), 2)]
    FB[k] = dict(n=NP, LOIOcal_RMSE_CI95=q(cr), baseline_RMSE_CI95=q(br), diff_CI95=q(dr), frac_diff_gt0=r3(np.mean(np.array(dr) > 0)),
                 within_rho_CI95=q(wr), LOIOcal_RMSE_boot_median=round(float(np.median(cr)), 2))
    log('FB', k, FB[k])
R['full_refit_bootstrap'] = FB
json.dump(R, open(f'{root}/sonuclar/gtex_gse/son_analizler.json', 'w'), indent=1, default=str)
log('done')
