"""GSE163207 series matrix + GSM sayım dosyalarından veri/pmi_counts.csv üretir."""
import gzip, csv, os, re, sys
from collections import OrderedDict

ROOT = sys.argv[1]
SM = os.path.join(ROOT, 'ham/GSE163207/GSE163207_series_matrix.txt.gz')
RAW = os.path.join(ROOT, 'ham/GSE163207/raw')
ANN = os.path.join(ROOT, 'ham/annotation/ens77_genes.tsv')
OUT = os.path.join(ROOT, 'veri')

# --- 1) GEO örnek bilgileri (her hücre kendi "anahtar: değer" etiketinden okunur) ---
samples = None
titles = None
with gzip.open(SM, 'rt', encoding='utf-8') as f:
    for line in f:
        p = line.rstrip('\n').split('\t')
        k, v = p[0], [x.strip('"') for x in p[1:]]
        if k == '!Sample_geo_accession':
            samples = [OrderedDict(geo_accession=x) for x in v]
            for smp, t in zip(samples, titles):
                smp['title'] = t
        elif k == '!Sample_title':
            titles = v
        elif samples is None:
            continue
        elif k == '!Sample_characteristics_ch1':
            for s, cell in zip(samples, v):
                if ':' in cell:
                    key, val = cell.split(':', 1)
                    assert key.strip() not in s, (s['geo_accession'], key)
                    s[key.strip()] = val.strip()
        elif k in ('!Sample_title', '!Sample_source_name_ch1', '!Sample_supplementary_file_1'):
            for s, x in zip(samples, v):
                s[k[8:]] = x

def hhmm_to_hours(x):
    m = re.fullmatch(r'(\d+):(\d{2})', x)
    assert m, x
    return int(m.group(1)) + int(m.group(2)) / 60

for s in samples:
    assert s['individual'] in s['title'], s
    fn = s['supplementary_file_1'].rsplit('/', 1)[1]
    assert fn.startswith(s['geo_accession'] + '_')
    ind_num = re.search(r'\d+', s['individual']).group()
    assert re.search(rf'_DEG{ind_num}_', fn), fn
    s['file'] = fn
    s['pmi_hours'] = round(hhmm_to_hours(s['post mortem interval (pmi) (h)']), 4)

# --- 2) Ensembl -> sembol (Ensembl r77, GRCh38) ---
ann = {}
with open(ANN) as f:
    for line in f:
        gid, name, biotype, chrom = line.rstrip('\n').split('\t')
        ann[gid] = (name, biotype, chrom)

# --- 3) Sayımlar ---
counts = {}
gene_order = None
for s in samples:
    d = OrderedDict()
    with gzip.open(os.path.join(RAW, s['file']), 'rt') as f:
        for line in f:
            gid, c = line.rstrip('\n').split('\t')
            d[gid] = int(c)
    if gene_order is None:
        gene_order = list(d)
    assert list(d) == gene_order
    counts[s['geo_accession']] = d

ensg = [g for g in gene_order if g.startswith('ENSG')]
dropped = [g for g in gene_order if not g.startswith('ENSG')]
missing = [g for g in ensg if g not in ann]
assert not missing, missing[:5]

sym_to_ids = OrderedDict()
for g in ensg:
    sym_to_ids.setdefault(ann[g][0], []).append(g)
symbols = list(sym_to_ids)
# Tüm örneklerde sıfır olan genleri çıkar
symbols = [sym for sym in symbols
           if any(counts[a][g] > 0 for a in counts for g in sym_to_ids[sym])]

os.makedirs(OUT, exist_ok=True)
meta_cols = ['sample_id', 'individual_id', 'pmi_hours', 'sex', 'age', 'cause_of_death']
with open(os.path.join(OUT, 'pmi_counts.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(meta_cols + symbols)
    for s in samples:
        d = counts[s['geo_accession']]
        w.writerow([s['geo_accession'], s['individual'], s['pmi_hours'], s['gender'],
                    s['age (years)'], 'NA'] + [sum(d[g] for g in sym_to_ids[sym]) for sym in symbols])

# Ek: tüm GEO örnek alanları
info_keys = ['geo_accession', 'title', 'individual', 'age (years)', 'gender', 'weight (kg)', 'height (cm)',
             'bmi', 'race', 'death date (dd-mm-yy)', 'time of death (tod) (h)', 'time of death error',
             'sampling date (dd-mm-yy)', 'post mortem interval (pmi) (h)', 'pmi_hours', 'source_name_ch1', 'file']
with open(os.path.join(OUT, 'sample_info_geo.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(info_keys)
    for s in samples:
        w.writerow([s.get(k, 'NA') for k in info_keys])

with open(os.path.join(OUT, 'gene_annotation.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['ensembl_gene_id', 'gene_symbol', 'gene_biotype', 'chromosome'])
    for g in ensg:
        w.writerow([g, *ann[g]])

# Özet
lib = {a: sum(counts[a][g] for g in ensg) for a in counts}
inds = OrderedDict()
for s in samples:
    inds.setdefault(s['individual'], []).append(s['pmi_hours'])
pm = [s['pmi_hours'] for s in samples]
print('örnek:', len(samples), '| birey:', len(inds))
for i, v in inds.items():
    print(f'  {i}: n={len(v)} PMI {min(v):.2f}-{max(v):.2f} sa')
print(f'PMI aralığı: {min(pm):.4f} - {max(pm):.4f} sa')
print('ENSG satırı:', len(ensg), '| benzersiz sembol (sütun):', len(symbols),
      '| birden çok ENSG toplanan sembol:', sum(len(v) > 1 for v in sym_to_ids.values()))
print('çıkarılan satır:', len(dropped), '(ERCC:', sum(g.startswith('ERCC') for g in dropped), ', HTSeq __:', sum(g.startswith('__') for g in dropped), ')')
print('kütüphane boyutu (gen sayımı) min/max:', min(lib.values()), max(lib.values()))
