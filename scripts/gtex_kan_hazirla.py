"""GTEx v11 Whole Blood: sample list + SMTSISCH, DTHHRDY, SEX, AGE, SMRIN, SMATSSCR. No filtering beyond SMTSD."""
import sys, gzip, json
import numpy as np, pandas as pd
root = sys.argv[1]; d = f'{root}/veri/gtex'
sa = pd.read_csv(f'{d}/ham/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt', sep='\t', dtype=str)
sp = pd.read_csv(f'{d}/ham/GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt', sep='\t', dtype=str)
wb = sa[sa.SMTSD == 'Whole Blood'][['SAMPID', 'SMTSD', 'SMAFRZE', 'SMTSISCH', 'SMRIN', 'SMATSSCR']].copy()
wb['SUBJID'] = wb.SAMPID.str.split('-').str[:2].str.join('-')
wb = wb.merge(sp[['SUBJID', 'SEX', 'AGE', 'DTHHRDY']], on='SUBJID', how='left')
with gzip.open(f'{d}/ham/gene_reads_adult_gtex_v11_whole_blood.gct.gz', 'rt') as f:
    f.readline(); dims = f.readline().split(); cols = f.readline().rstrip('\n').split('\t')[2:]
cset = set(cols)
wb['in_counts_file'] = wb.SAMPID.isin(cset)
for c in ['SMTSISCH', 'SMRIN', 'SMATSSCR', 'SEX', 'DTHHRDY']: wb[c] = pd.to_numeric(wb[c], errors='coerce')
wb = wb[['SAMPID', 'SUBJID', 'SMTSD', 'SMAFRZE', 'in_counts_file', 'SMTSISCH', 'DTHHRDY', 'SEX', 'AGE', 'SMRIN', 'SMATSSCR']]
wb.to_csv(f'{d}/gtex_whole_blood_samples.csv', index=False)

def summ(df, tag):
    out = {'n_samples': len(df), 'n_donors': df.SUBJID.nunique()}
    s = df.SMTSISCH
    out['SMTSISCH_missing'] = int(s.isna().sum()); out['SMTSISCH_neg'] = int((s < 0).sum())
    out['SMTSISCH_zero'] = int((s == 0).sum()); pos = s[s > 0]; out['SMTSISCH_pos'] = int(len(pos))
    if len(pos): out['pos_hours_min_median_max'] = [round(pos.min() / 60, 2), round(pos.median() / 60, 2), round(pos.max() / 60, 2)]
    neg = s[s < 0]
    if len(neg): out['neg_hours_min_median_max'] = [round(neg.min() / 60, 2), round(neg.median() / 60, 2), round(neg.max() / 60, 2)]
    out['DTHHRDY'] = {str(k): int(v) for k, v in df.DTHHRDY.value_counts(dropna=False).sort_index().items()}
    sel = df[(df.SMTSISCH > 0) & df.DTHHRDY.isin([1, 2, 3, 4])]
    out['pos_and_DTHHRDY1-4'] = len(sel)
    if len(sel):
        q = sel.SMTSISCH / 60
        out['pos_and_DTHHRDY1-4_hours_min_q25_median_q75_max'] = [round(q.min(), 2), round(q.quantile(.25), 2), round(q.median(), 2), round(q.quantile(.75), 2), round(q.max(), 2)]
        out['pos_and_DTHHRDY1-4_by_DTHHRDY'] = {str(int(k)): int(v) for k, v in sel.DTHHRDY.value_counts().sort_index().items()}
    out['SEX'] = {str(k): int(v) for k, v in df.SEX.value_counts().sort_index().items()}
    out['AGE'] = {str(k): int(v) for k, v in df.AGE.value_counts().sort_index().items()}
    out['SMRIN_missing'] = int(df.SMRIN.isna().sum()); out['SMATSSCR_missing'] = int(df.SMATSSCR.isna().sum())
    return out
res = {'counts_file_dims': dims, 'counts_file_samples': len(cols),
       'counts_samples_not_in_WholeBlood_annotation': len(cset - set(wb.SAMPID)),
       'all_WholeBlood_annotation': summ(wb, 'all'), 'WholeBlood_in_counts_file': summ(wb[wb.in_counts_file], 'rnaseq')}
print(json.dumps(res, indent=1))
json.dump(res, open(f'{d}/gtex_whole_blood_ozet.json', 'w'), indent=1)
