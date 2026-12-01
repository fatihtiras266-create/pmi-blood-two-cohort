#!/usr/bin/env bash
# Full pipeline, in order. Run from the repository root: bash run_all.sh [NPERM]
# NPERM = number of permutations / bootstrap replicates (paper: 1000). Use e.g. 20 for a quick test run.
set -euo pipefail
ROOT="$(pwd)"; NPERM="${1:-1000}"; PY="${PYTHON:-python}"
mkdir -p figures/out

# 1. Data (public downloads, about 120 MB)
bash scripts/00_download.sh "$ROOT"
bash scripts/01_make_annotation.sh "$ROOT"

# 2. GSE163207 count matrix (symbol-level + sample information) and Ensembl r77 gene table
$PY -I scripts/hazirla_pmi_counts.py "$ROOT"
# Published 30-transcript map (provided; scripts/esle_30_gen.py documents how it was built, see README)
cp data/antiga30_gene_map.json veri/antiga30_gene_map.json

# 3. GTEx whole blood: sample table, then counts for the 352 analysed donors + Ensembl-ID copy of GSE163207
$PY -I scripts/gtex_kan_hazirla.py "$ROOT"
$PY -I scripts/gtex_pmi_counts_hazirla.py "$ROOT"

# 4. Analyses (approximate run time with NPERM = 1000 on a 12-core machine; total about 95 min)
$PY -I scripts/gtex_gse_analiz.py "$ROOT" "$NPERM" "$NPERM"   # replication, panels, confounding (~60 min)
$PY -I scripts/ek_analizler.py "$ROOT" "$NPERM"                # random sets, histone, time range, vein, CI (~8 min)
$PY -I scripts/kompozisyon_ters_aktarim.py "$ROOT" "$NPERM"    # age coding, composition, reverse transfer (~2 min)
$PY -I scripts/yontemsel_analiz.py "$ROOT" "$NPERM"            # methodological study on GSE163207 (~4 min)
$PY -I scripts/son_analizler.py "$ROOT" "$NPERM"               # degradation proxies, k = 50-200, histone markers, full-refit bootstrap (~10 min)
$PY -I scripts/kovaryat_antiga.py "$ROOT" "$NPERM"              # covariate baseline, published 30 transcripts in GTEx (~7 min)
$PY -I scripts/fdr_tablosu.py "$ROOT"                           # multiplicity table (Holm / BH-FDR)

# 5. Figures
$PY -I figures/fig_two_cohort_design.py figures/out/fig_two_cohort_design.png
$PY -I figures/fig_replication_local.py "$ROOT" figures/out/fig_replication_local.png
$PY -I figures/fig_panel_size.py "$ROOT" figures/out/fig_panel_size_transfer.png
$PY -I figures/fig_leakage_decomposition.py "$ROOT" figures/out/fig_leakage_decomposition.png
echo "Done. Results in sonuclar/, figures in figures/out/."
