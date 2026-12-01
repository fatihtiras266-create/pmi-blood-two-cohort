#!/usr/bin/env bash
# Download public input data into the layout expected by the scripts (run from the repository root).
#   ham/GSE163207/          GEO series matrix + per-sample count files (raw/)
#   ham/annotation/         Ensembl release 77 GTF (gene IDs of the GSE163207 counts)
#   veri/gtex/ham/          GTEx V11 whole-blood gene read counts + open-access annotations
set -euo pipefail
ROOT="${1:-.}"
mkdir -p "$ROOT/ham/GSE163207/raw" "$ROOT/ham/annotation" "$ROOT/veri/gtex/ham"
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163207
curl -fL -o "$ROOT/ham/GSE163207/GSE163207_series_matrix.txt.gz" "$GEO/matrix/GSE163207_series_matrix.txt.gz"
curl -fL -o "$ROOT/ham/GSE163207/GSE163207_RAW.tar" "$GEO/suppl/GSE163207_RAW.tar"
tar -xf "$ROOT/ham/GSE163207/GSE163207_RAW.tar" -C "$ROOT/ham/GSE163207/raw"
curl -fL -o "$ROOT/ham/annotation/Homo_sapiens.GRCh38.77.gtf.gz" \
  https://ftp.ensembl.org/pub/release-77/gtf/homo_sapiens/Homo_sapiens.GRCh38.77.gtf.gz
GTEX=https://storage.googleapis.com/adult-gtex
curl -fL -o "$ROOT/veri/gtex/ham/gene_reads_adult_gtex_v11_whole_blood.gct.gz" \
  "$GTEX/bulk-gex/v11/rna-seq/counts-by-tissue/gene_reads_adult_gtex_v11_whole_blood.gct.gz"
for f in GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt; do
  curl -fL -o "$ROOT/veri/gtex/ham/$f" "$GTEX/annotations/v11/metadata-files/$f"
done
echo "Downloads complete."
