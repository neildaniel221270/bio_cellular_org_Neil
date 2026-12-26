# Gene expression analysis of ERBB2-amplified breast cancer (TCGA, validated in METABRIC)

ANAT40040 Biological Principles & Cellular Organisation, Assignment 2.

This repository contains the R code used to compare gene expression between
*ERBB2*-amplified and non-amplified primary breast tumours from the TCGA Breast
Invasive Carcinoma PanCancer Atlas 2018 cohort, and to validate the findings in
the METABRIC cohort. The analysis covers differential expression (DESeq2),
pathway enrichment (clusterProfiler / ReactomePA), PCA and heatmap visualisation
of variance-stabilised expression, a LASSO-regularised Cox survival model
(glmnet), and independent validation (limma, survival).

## Repository structure

```
bio_cellular_org_Neil/
├── README.md                         <- this file
├── 01_data_preparation.Rmd           <- import, ID matching, ERBB2 grouping (TCGA + METABRIC)
├── 02_differential_expression.Rmd    <- DESeq2, top 10 DEGs, volcano, sensitivity analysis
├── 03_pathway_enrichment.Rmd         <- GO BP, KEGG, Reactome ORA + GSEA
├── 04_vst_pca_heatmap.Rmd            <- VST, PCA, heatmap of top 50 DEGs
├── 05_lasso_cox.Rmd                  <- LASSO Cox model, C-index, Kaplan-Meier
├── 06_metabric_validation.Rmd        <- validation of DEGs, signature and heatmap in METABRIC
├── brca_tcga_pan_can_atlas_2018/     <- cBioPortal download (NOT in git, see below)
├── brca_metabric/                    <- cBioPortal download (NOT in git, see below)
├── processed_data/                   <- intermediate .rds objects (NOT in git, recreated by the notebooks)
└── results/                          <- outputs of the notebooks (included in git)
    ├── figures/                      <- all figures used in the report (PNG, 300 dpi)
    └── tables/                       <- all tables used in the report (CSV)
```

The `results/` folder is included so the figures and tables can be viewed without running the code. Running the notebooks recreates these files.

## What each notebook does

| Notebook | Input | Main steps | Main outputs |
|---|---|---|---|
| `01_data_preparation` | raw cBioPortal files | Reads `data_mrna_seq_v2_rsem.txt`, `data_clinical_patient.txt` and `data_cna.txt`; removes genes without symbols and duplicate symbols; keeps primary tumours present in all three files; matches samples to patients (first 12 characters of the TCGA barcode); classifies ERBB2 CNA > 0 as *Amplified*, otherwise *NonAmplified*. Repeats this for METABRIC (microarray). | `processed_data/tcga_*.rds`, `processed_data/metabric_*.rds`, Table 1, Fig S1 |
| `02_differential_expression` | `tcga_counts_matched.rds`, `tcga_metadata.rds` | Filters low-count genes; DESeq2 with design `~ ERBB2_status` (reference = NonAmplified); DEGs = padj < 0.05 and abs(log2FC) > 1; top 10 by fold change; volcano and MA plots; sensitivity analysis using high-level amplification (CNA = 2) only. | `tcga_dds.rds`, `tcga_deseq2_results.rds`, Table 2, Fig 1 |
| `03_pathway_enrichment` | `tcga_deseq2_results.rds` | Over-representation analysis of up- and down-regulated DEGs (GO BP, KEGG, Reactome; universe = tested genes; BH correction); GSEA on the ranked list. | `enrichment_*.csv`, Table 3, Fig 2 |
| `04_vst_pca_heatmap` | `tcga_dds.rds` | VST; PCA coloured by ERBB2 status and PAM50; heatmap of top 50 DEGs. | `tcga_vsd.rds`, Fig 3, Fig 4 |
| `05_lasso_cox` | `tcga_vsd.rds`, DEG list | z-scores DEG expression; 70/30 train/test split; `cv.glmnet(family = "cox", alpha = 1)`; C-index, log-rank test, Kaplan-Meier curves. | `tcga_lasso_cox_model.rds`, Table 4, Fig 5 |
| `06_metabric_validation` | METABRIC objects, TCGA results and model | limma amplified vs non-amplified; agreement with TCGA DEGs; applies the TCGA LASSO signature to METABRIC; heatmap of TCGA top DEGs; survival by ERBB2 status. | Table 5, Fig 6 |

Table and figure numbers refer to the report. CSV file names keep their original numbering: `table3_lasso_cox_genes.csv` is Table 4 in the report and `table4b_top10_in_metabric.csv` is Table 5.

The notebooks must be run **in order** (01 → 06) because each one reads objects saved by the previous ones.

## How to reproduce the analysis

1. **Install R (≥ 4.3) and RStudio.**
2. **Download the data from cBioPortal** and extract it into the repository root:
   * TCGA: <https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018> → *Download* → `brca_tcga_pan_can_atlas_2018.tar.gz`
   * METABRIC: <https://www.cbioportal.org/study/summary?id=brca_metabric> → *Download* → `brca_metabric.tar.gz`

   In R: `untar("brca_tcga_pan_can_atlas_2018.tar.gz")` and `untar("brca_metabric.tar.gz")`, run from the repository root, creates the two folders shown above.
3. **Open the repository folder in RStudio** (or set the working directory to it). All paths in the notebooks are relative to this folder; no paths need editing.
4. **Run the notebooks in order** (`Run All`, or `Knit`). Each notebook installs any missing packages the first time:
   * Bioconductor: DESeq2, limma, clusterProfiler, ReactomePA, enrichplot, org.Hs.eg.db
   * CRAN: ggplot2, ggrepel, pheatmap, glmnet, survival
5. Notebook 03 needs an **internet connection** (KEGG is queried online; ReactomePA downloads `reactome.db`).
6. Running time on a laptop: about 30-60 minutes in total, most of it DESeq2 in notebook 02 (run twice because of the sensitivity analysis; set `run_sensitivity = FALSE` to skip).

Random steps (train/test split, cross-validation, GSEA) use `set.seed(2026)` so results are reproducible.

## Key analysis choices

* **ERBB2 groups:** GISTIC 2.0 discrete CNA value > 0 (gain or amplification) = *Amplified*, as specified in the assignment brief. Low-level gains (+1) are included; notebook 02 repeats the analysis with high-level amplification only to check robustness.
* **Counts:** cBioPortal provides RSEM-normalised values, which were rounded to integers for DESeq2 (as in the course practicals).
* **Duplicate genes:** rows without a gene symbol were removed; where a symbol appeared more than once, the row with the highest mean expression was kept.
* **Low-count filter:** genes were kept if they had at least 10 counts in at least 328 samples (the size of the smallest group).
* **DEG threshold:** padj < 0.05 (Benjamini-Hochberg) and abs(log2FC) > 1.
* **Validation platform:** METABRIC is microarray data, so limma is used instead of DESeq2, and the survival signature is applied to within-cohort z-scores.

## Data

Data are not redistributed in this repository (see `.gitignore`); they are publicly available from cBioPortal under their original licences. TCGA: Hoadley *et al.* (2018), *Cell* 173(2), 291-304. METABRIC: Curtis *et al.* (2012), *Nature* 486, 346-352; Pereira *et al.* (2016), *Nature Communications* 7, 11479.

## Author

Neil Ross Daniel, University College Dublin.
