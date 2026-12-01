"""GTEx v11 Whole Blood -> veri/gtex/gtex_pmi_counts.csv (SMTSISCH > 0, DTHHRDY 1-4).
Gene filter on expression only: >= 10 reads in >= 10% of the selected samples. PMI not used in filtering.
Also: Ensembl-ID copy of GSE163207 counts and gene overlap report."""
import sys, gzip, glob, json, math, os
import numpy as np, pandas as pd
root = sys.argv[1]; d = f'{root}/veri/gtex'
sa = pd.read_csv(f'{d}/ham/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt', sep='\t', dtype=str).set_index('SAMPID')
w = pd.read_csv(f'{d}/gtex_whole_blood_samples.csv')
sel = w[w.in_counts_file & (w.SMTSISCH > 0) & w.DTHHRDY.isin([1, 2, 3, 4])].copy()
batch_cols = ['SMCENTER', 'SMNABTCH', 'SMNABTCHT', 'SMNABTCHD', 'SMGEBTCH', 'SMGEBTCHD', 'SMGEBTCHT']
meta = pd.DataFrame({'SAMPID': sel.SAMPID.values, 'SUBJID': sel.SUBJID.values,
                     'ischemic_hours': (sel.SMTSISCH.values / 60).round(4), 'DTHHRDY': sel.DTHHRDY.astype(int).values,
                     'SEX': sel.SEX.astype(int).values, 'AGE': sel.AGE.values, 'SMRIN': sel.SMRIN.values})
for c in batch_cols: meta[c] = sa.loc[sel.SAMPID, c].values
gct = pd.read_csv(f'{d}/ham/gene_reads_adult_gtex_v11_whole_blood.gct.gz', sep='\t', skiprows=2,
                  usecols=['Name', 'Description'] + list(sel.SAMPID))
gct['ensembl'] = gct.Name.str.split('.').str[0]
assert gct.ensembl.is_unique
n = len(sel); min_s = math.ceil(0.10 * n)
cnt = gct[list(sel.SAMPID)].to_numpy()
keep = (cnt >= 10).sum(1) >= min_s
g = gct[keep]
gct[['ensembl', 'Name', 'Description']].assign(passes_expression_filter=keep).rename(
    columns={'Name': 'gencode_id_versioned', 'Description': 'gene_symbol'}).to_csv(f'{d}/gtex_gene_annotation.csv', index=False)
X = pd.DataFrame(g[list(sel.SAMPID)].to_numpy().T.astype(np.int64), columns=g.ensembl.values)
out = pd.concat([meta.reset_index(drop=True), X], axis=1).sort_values(['ischemic_hours', 'SAMPID']).reset_index(drop=True)
out.to_csv(f'{d}/gtex_pmi_counts.csv', index=False)

# --- GSE163207 Ensembl-ID copy (raw GSM files; ERCC and HTSeq rows removed; all-zero genes removed) ---
gse = pd.read_csv(f'{root}/veri/pmi_counts.csv', usecols=range(6))
mats = {}
for f in sorted(glob.glob(f'{root}/ham/GSE163207/raw/GSM*_read_counts_*.txt.gz')):
    s = os.path.basename(f).split('_')[0]
    mats[s] = pd.read_csv(f, sep='\t', header=None, index_col=0).iloc[:, 0]
M = pd.DataFrame(mats).T
M = M.loc[:, M.columns.str.startswith('ENSG')]
gse_all_ids = set(M.columns)
M = M.loc[gse.sample_id, (M.sum(0) > 0).values]
gse_ens = pd.concat([gse.reset_index(drop=True), M.reset_index(drop=True)], axis=1)
gse_ens.to_csv(f'{root}/veri/pmi_counts_ensembl.csv', index=False)

gtex_all = set(gct.ensembl); gtex_f = set(g.ensembl); gse_nz = set(M.columns)
# GSE163207 expressed-gene filter analogous to the GTEx one (>= 10 reads in >= 10% of 54 samples)
gse_f = set(M.columns[((M >= 10).sum(0) >= math.ceil(0.10 * len(M))).values])
rep = dict(gtex_samples=n, gtex_donors=int(sel.SUBJID.nunique()), gtex_filter_min_samples=min_s,
           gtex_genes_total=len(gtex_all), gtex_genes_after_filter=len(gtex_f),
           gse_ids_total=len(gse_all_ids), gse_ids_nonzero=len(gse_nz), gse_ids_expr_filter=len(gse_f),
           overlap_all_vs_all=len(gtex_all & gse_all_ids), gse_ids_missing_in_gtex_v11=len(gse_all_ids - gtex_all),
           overlap_gtexfilt_vs_gse_nonzero=len(gtex_f & gse_nz), overlap_gtexfilt_vs_gse_exprfilt=len(gtex_f & gse_f),
           gse_nonzero_missing_in_gtex_v11=len(gse_nz - gtex_all),
           batch_nonnull={c: int(meta[c].notna().sum()) for c in batch_cols},
           files_MB={'gtex_pmi_counts.csv': round(os.path.getsize(f'{d}/gtex_pmi_counts.csv') / 1e6, 1),
                     'pmi_counts_ensembl.csv': round(os.path.getsize(f'{root}/veri/pmi_counts_ensembl.csv') / 1e6, 1)},
           ischemic_hours_min_median_max=[round(meta.ischemic_hours.min(), 2), round(meta.ischemic_hours.median(), 2), round(meta.ischemic_hours.max(), 2)])
print(json.dumps(rep, indent=1))
json.dump(rep, open(f'{d}/gtex_pmi_counts_ozet.json', 'w'), indent=1)
