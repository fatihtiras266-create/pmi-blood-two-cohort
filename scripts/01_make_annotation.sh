#!/usr/bin/env bash
# Ensembl r77 gene table (gene_id, gene_name, gene_biotype, chromosome) from the GTF -> ham/annotation/ens77_genes.tsv
set -euo pipefail
ROOT="${1:-.}"
zcat "$ROOT/ham/annotation/Homo_sapiens.GRCh38.77.gtf.gz" | awk -F'\t' '$3=="gene"{id="";nm="";bt=""; if(match($9,/gene_id "[^"]+"/)) id=substr($9,RSTART+9,RLENGTH-10); if(match($9,/gene_name "[^"]+"/)) nm=substr($9,RSTART+11,RLENGTH-12); if(match($9,/gene_biotype "[^"]+"/)) bt=substr($9,RSTART+14,RLENGTH-15); print id"\t"nm"\t"bt"\t"$1}' > "$ROOT/ham/annotation/ens77_genes.tsv"
wc -l "$ROOT/ham/annotation/ens77_genes.tsv"
