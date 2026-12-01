# Postmortem blood transcriptome signature in two human cohorts

Code for the paper *"A postmortem blood transcriptome signature replicated in two independent human cohorts:
within-individual time order is captured, absolute postmortem interval is not"*.

The analysis compares two public datasets in which venous blood was drawn after death into PAXgene tubes:

| Cohort | Design | Samples | Time variable | Library |
|---|---|---|---|---|
| GTEx V11 whole blood | cross-sectional, one sample per donor | 352 donors (Hardy 1-4) | ischemic time (`SMTSISCH`), 3.10-22.68 h | poly(A)-selected TruSeq, full length |
| GSE163207 (Antiga et al. 2021) | serial sampling of the same body | 54 samples, 7 individuals | PMI from GEO sample records, 2.35-37.83 h | 3' QuantSeq FWD + Globin Block |

All gene selection is nested inside training folds, evaluation is by donor (GTEx) or by individual (GSE163207,
leave-one-individual-out, LOIO), and the GTEx panel is transferred to GSE163207 frozen.

## Requirements

- Python 3.11 with the packages in `requirements.txt` (or `conda env create -f environment.yml`).
- `bash`, `curl`, `tar`, `zcat`, `awk`.
- About 120 MB of downloads and 2 GB of RAM. The full run with 1,000 permutations takes about 95 minutes on a 12-core machine.

## Quick start

```bash
pip install -r requirements.txt        # or: conda env create -f environment.yml && conda activate pmi-blood
bash run_all.sh 20                     # quick test (20 permutations)
bash run_all.sh                        # full run as in the paper (1,000 permutations)
```

Set `PYTHON=/path/to/python` to use a specific interpreter.

## Run order

`run_all.sh` runs the steps below in this order. Every script takes the repository root as its first argument.

| Step | Script | Input | Output |
|---|---|---|---|
| 1 | `scripts/00_download.sh` | - | `ham/GSE163207/`, `ham/annotation/`, `veri/gtex/ham/` |
| 2 | `scripts/01_make_annotation.sh` | Ensembl r77 GTF | `ham/annotation/ens77_genes.tsv` |
| 3 | `scripts/hazirla_pmi_counts.py` | GEO series matrix + per-sample counts | `veri/pmi_counts.csv`, `veri/sample_info_geo.csv`, `veri/gene_annotation.csv` |
| 4 | copy `data/antiga30_gene_map.json` | - | `veri/antiga30_gene_map.json` |
| 5 | `scripts/gtex_kan_hazirla.py` | GTEx annotations + counts | `veri/gtex/gtex_whole_blood_samples.csv` |
| 6 | `scripts/gtex_pmi_counts_hazirla.py` | step 3 and 5 outputs | `veri/gtex/gtex_pmi_counts.csv`, `veri/gtex/gtex_gene_annotation.csv`, `veri/pmi_counts_ensembl.csv` |
| 7 | `scripts/gtex_gse_analiz.py` | step 6 outputs | `sonuclar/gtex_gse/replication.json`, `panels.json`, `final_panel_k30.csv` |
| 8 | `scripts/ek_analizler.py` | step 6-7 outputs, `veri/sample_info_geo.csv` | `sonuclar/gtex_gse/ek_analizler.json` |
| 9 | `scripts/kompozisyon_ters_aktarim.py` | step 6 outputs | `sonuclar/gtex_gse/kompozisyon_ters_aktarim.json`, `fig_data.npz` |
| 10 | `scripts/yontemsel_analiz.py` | `veri/pmi_counts_ensembl.csv`, gene map | `sonuclar/yontemsel/yontemsel.json` |
| 11 | `scripts/son_analizler.py` | step 6-7 outputs, GTEx sample attributes, GSE163207 raw count files | `sonuclar/gtex_gse/son_analizler.json` |
| 12a | `scripts/kovaryat_antiga.py` | step 6-7 outputs, gene map | `sonuclar/gtex_gse/kovaryat_antiga.json` |
| 12 | `scripts/fdr_tablosu.py` | all result files | `sonuclar/gtex_gse/coklu_test.csv`, `coklu_test.json` |
| 13 | `figures/*.py` | step 7-11 outputs | `figures/out/*.png` |

Directory names follow the original project: `ham/` = raw downloads, `veri/` = processed data,
`sonuclar/` = results. Some comments in the data-preparation scripts are in Turkish.

## What each analysis script does

- **`gtex_gse_analiz.py`** (primary analysis).
  - Gene-level replication: per-gene t-statistics. In GTEx, the model includes sex, age bracket (indicator
    variables), Hardy type and collection centre, with and without RIN. In GSE163207, it includes individual
    fixed effects.
  - Spearman rho of the t-statistics and sign concordance, tested with permutation nulls and an
    individual/donor bootstrap.
  - Panels of k = 5, 10, 20 and 30 genes: top-|r| genes selected inside training folds, z-scored, ridge.
    GTEx 10-fold CV with 5 repeats. The primary size, k = 30, was fixed by GTEx CV alone.
  - Frozen transfer to GSE163207: within-individual Spearman rho, LOIO calibration and a label-permutation null.
  - Confounding analyses (centre, covariates, RIN, expression batch, Hardy subgroups) and the final panel table.
- **`ek_analizler.py`**: five secondary analyses:
  - a random gene-set null;
  - histone-excluded panels (post hoc);
  - the GSE163207 subset with PMI ≤ 22.68 h (exploratory);
  - vein site (femoral vs subclavian), GSE163207 only;
  - a bootstrap CI for the LOIO-calibrated RMSE.
- **`kompozisyon_ters_aktarim.py`**: sensitivity of the replication to age coding (indicator vs ordinal),
  the myeloid-lymphoid composition axis, reverse transfer (GSE163207 → GTEx), and data for the replication
  figure.
- **`son_analizler.py`** (exploratory analyses):
  - a generic degradation/quality clock: RIN, RNA-SeQC metrics, mitochondrial fraction and expression PC1 in
    GTEx, and count-based proxies in GSE163207;
  - panel sizes k = 50, 100 and 200;
  - reticulocyte, immature-granulocyte and proliferation marker scores as an alternative explanation of the
    histone signal;
  - a full-refit bootstrap of transfer and LOIO calibration.
- **`kovaryat_antiga.py`**: a covariate-only baseline for GTEx ischemic time, with and without expression
  batch, alone and together with the panel. It also tests the 30 published transcripts as a fixed panel in GTEx
  and compares them with the selected panel and with random 30-gene sets.
- **`fdr_tablosu.py`**: collects every reported p-value. It applies Holm correction to the four pre-specified
  tests (H1, H3, H5) and Benjamini-Hochberg FDR to the exploratory family.
- **`yontemsel_analiz.py`**: methodological study on GSE163207 alone. Every row of the decomposition uses the
  same model (elastic net, l1 ratio 0.3). The rows are:
  - the published 30 transcripts held fixed, under random 5-fold CV and under LOIO;
  - full-data versus in-fold gene selection;
  - a within-individual permutation null;
  - a within-person elapsed-time model.

Reference outputs from the paper's run are in `results/`. Re-running with the same package versions should
reproduce them.

## Gene map of the published 30 transcripts

`data/antiga30_gene_map.json` maps the 30 transcripts published by Antiga et al. (2021) to Ensembl gene IDs
and to the dataset's Ensembl r77 symbols. All 30 map. Three of them are named differently in the dataset:
- AC100810.1 = ENSG00000253982;
- EFL1 = ENSG00000140598;
- AC083862.2 = ENSG00000272941.

The file was built by `scripts/esle_30_gen.py`. That script also needs a gene-ID-to-name table from Ensembl
release 100 (`ham/annotation/ens100_names.tsv`, two tab-separated columns). The table is not downloaded by
`run_all.sh`, so the finished map is provided instead.

## Data sources

- GSE163207: NCBI GEO, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163207 (Antiga et al.,
  *Sci Rep* 2021). The open data from this study made the re-analysis possible.
- GTEx V11 open-access gene read counts and sample/subject annotations: GTEx Portal (Google Cloud bucket
  `adult-gtex`). The open-access annotations do not record the blood draw site.
- Ensembl release 77 GTF (GRCh38), matching the gene IDs of the GSE163207 count files.

## Notes

- Results depend on random seeds that are fixed in the scripts. Permutation p-values use (b + 1)/(n + 1).
- The analysis was preceded by an automated exploratory analysis that was used only for hypothesis generation.
  All numbers in the paper come from the scripts in this repository.

## License and citation

This project is released under the [MIT License](LICENSE).

The paper citation will be added here once the paper is published.
