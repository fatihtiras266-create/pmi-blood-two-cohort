"""Antiga 2021 30 transkriptini veri setindeki (Ensembl r77) sembollere Ensembl ID üzerinden eşler."""
import csv, sys, json
PUB = ["AC100810.1","KLF10","MARCH6","AIDA","APOPT1","C11orf96","CISD2","PI4K2B","ZNF641","AC083862.2",
       "NUDT5","AAR2","GBF1","MGAT2","EFL1","ATF6","FPR2","GPR183","TRIM35","MS4A7",
       "SH2D3C","CCR1","CNDP2","POU2AF1","GIMAP6","SAMHD1","FADD","AP3M1","C3AR1","HIBCH"]
root = sys.argv[1]
r77 = {r['ensembl_gene_id']: r['gene_symbol'] for r in csv.DictReader(open(f'{root}/veri/gene_annotation.csv'))}
r77_by_sym = {}
for g, s in r77.items(): r77_by_sym.setdefault(s, []).append(g)
r100 = {}
for line in open(f'{root}/ham/annotation/ens100_names.tsv'):
    g, s = line.rstrip('\n').split('\t'); r100.setdefault(s, []).append(g)
cols = set(next(csv.reader(open(f'{root}/veri/pmi_counts.csv')))[6:])
out = []
for s in PUB:
    ids = sorted(set(r100.get(s, []) + r77_by_sym.get(s, [])))
    ids_in_data = [g for g in ids if g in r77]
    syms = sorted({r77[g] for g in ids_in_data})
    in_counts = [x for x in syms if x in cols]
    out.append(dict(published=s, ensembl=ids_in_data, data_symbol=in_counts[0] if len(in_counts)==1 else (in_counts or None),
                    renamed=bool(in_counts) and in_counts != [s], note=('' if in_counts else ('ID in annotation but all-zero counts' if syms else 'no Ensembl match'))))
for o in out: print(json.dumps(o))
json.dump(out, open(f'{root}/veri/antiga30_gene_map.json','w'), indent=1)
