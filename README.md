# Proteomic data analysis of BDNF-KO in zebrafish acorss 5 different tissues

R scripts for the zebrafish (*Danio rerio*) BDNF project in the context of the manuscript: "Mitochondrial dysfunction is a systemic and gene dosage-sensitive signature of Bdnf deficiency in zebrafish" by Roberta Camera, __Irene Gravili__, Maria Marchese, Filippo Maria Santorelli, Baldassare Fronte, Eva Terzibasi Tozzini, Cristiano Bertolucci, Salvatore D’Aniello, Alessandro Cellerino.

The analysis covers two parts:

1. **Proteomics meta-analysis** across five tissues (heart, cerebellum, optic
   tectum, retina, telencephalon) for two genotype comparisons:
   `Het / WT` (comp1) and `KO / WT` (comp2, labelled `Mut / WT` in the input
   tables), followed by a tissue-wise correlation of the two comparisons.
2. **Mitochondrial respiration (Seahorse OCR)** in WT, Het and KO larvae,
   explored by PCA and biplots.

A helper script maps gene annotation table to UniProt protein
IDs for zebrafish, mouse and human.

## Project layout

The layout below is the one documented in the script headers and assumed by the
relative paths in the code. All scripts are meant to be run from RStudio with the
working directory set to `scripts/`.

```
003_drerioBDNF/
├── data/
│   ├── <Tissue>/*_removed_candidates.xlsx   # differential protein tables (one per tissue)
│   ├── comp1/, comp2/                        # per-tissue subsets written by 001/002
│   ├── data_ocr.xlsx                         # Seahorse OCR parameters (sheet 1 all data, sheet 3 outliers removed)
│   └── ProteinMeta-Analysis_comp*.xlsx       # meta-analysis results written by 001/002
├── images/                                   # all figures
├── resources/
│   └── NothoIDs_local_to_ensembl_to_human_mouse_zebrafish_032025_Ensembl113.tsv
└── scripts/
    ├── 001_proteinMeta-analysis_comp1.R
    ├── 002_proteinMeta-analysis_comp2.R
    ├── 003_correlation-analysis.R
    ├── 004_OCR-analysis.R
    ├── 005_gene2protein.R
    ├── utils.R
    └── README.md
```

## Requirements

R (RStudio recommended, because of `rstudioapi`) with the following packages:

| Purpose | Packages |
|---|---|
| General | `tidyverse`, `rstudioapi`, `openxlsx`, `stringr` |
| Meta-analysis / heatmap | `pheatmap` |
| Correlation / Venn | `VennDiagram`, `paletteer`, `rstatix`, `ggpp`, `smplot2` |
| OCR / PCA | `factoextra`, `plotly` |
| Annotation | `biomaRt` (needs internet access to Ensembl) |

## Scripts

### `utils.R`
Helper functions sourced by the meta-analysis scripts.

| Function | Used by | What it does |
|---|---|---|
| `annotate_data()` | 001, 002 | Subsets a tissue table to one comparison group, keeps columns 2, 4, 6, 9, 10 and writes `../data/<comp>/<tissue>.txt`. Returns the *unfiltered* input table. |
| `rownames2col()` | 001, 002 | Moves row names into a `.rownames` column so tables can be merged. |
| `FisherMA()` | 001, 002 | Fisher's method across tissues on a protein × tissue p-value matrix. Adds `test.pvalue` (Fisher statistic), `global.pvalue` and `rank`. |
| `chooseAnnotation()` | none | Adds Entrez and Ensembl IDs to a result table using a biomaRt UniProt table (005). |

### `001_proteinMeta-analysis_comp1.R` – Het / WT meta-analysis
- **Input:** the five `data/<Tissue>/*_removed_candidates.xlsx` tables.
- **Steps:** subset each tissue to `Het / WT` → write per-tissue `.txt` into
  `data/comp1/` → reload them → build a protein × tissue p-value matrix and
  log2FC matrix → Fisher meta-analysis → keep proteins with global p < 0.05 →
  heatmap of the top 50 ranked proteins (log2FC per tissue).
- **Output:** `data/input_pvalueMeta_comp1.txt`, `data/input_logfcMeta_comp1.txt`,
  `data/ProteinMeta-Analysis_comp1.xlsx` (sheet 1 p-values, sheet 2 log2FC),
  `scripts/001_proteinMeta_ws.RData`.

### `002_proteinMeta-analysis_comp2.R` – KO (Mut) / WT meta-analysis
Identical pipeline to 001 with `comparison_group = "Mut / WT"` and `COMP = "comp2"`.
- **Output:** `data/input_*Meta_comp2.txt`, `data/ProteinMeta-Analysis_comp2.xlsx`,
  `scripts/002_proteinMeta_ws.RData`.

### `003_correlation-analysis.R` – Het/WT vs KO/WT
- **Input:** log2FC sheets (sheet 2) of the two meta-analysis workbooks.
- **Steps:** Venn diagram of significant proteins shared between comparisons;
  per-tissue scatterplot of log2FC Het/WT vs log2FC KO/WT with Spearman
  correlation and quadrant counts (`PlotCorrelation()`); Spearman `cor.test`
  printed to console (`RunCorrelation()`).
- **Output:** `images/metaAnalysisResults_comp1vscomp2_venn.png`,
  `images/<tissue>_scatterplot.pdf` (one per tissue).

### `004_OCR-analysis.R` – Seahorse OCR PCA
- **Input:** `data/data_ocr.xlsx`, sheet 1 (all batches) and sheet 3 (after
  outlier removal). Metadata columns: genotype, replicate, genotype_short,
  batch, plate_position; all other columns are OCR parameters.
- **Steps:** scaled/centred PCA → scree plot → PCA scatter coloured by genotype
  (and batch) → repeated on the outlier-removed table → biplots with loadings →
  interactive 3D PCA (plotly, not saved).
- **Output (in `images/`):** `pca_ocr_all_batches.png`, `scrreplot_ocr_all_batches.png`,
  `pca_out_ocr_pc1pc2.png`, `pca_out_ocr_pc2pc3.png`, `screeplot_out_ocr.png`,
  `biplot_out_pc1pc2.png`, `biplot_out_pc2pc3.png`.

### `005_gene2protein.R` – gene → protein ID annotation
- **Input:** `resources/NothoIDs_local_to_ensembl_to_human_mouse_zebrafish_032025_Ensembl113.tsv`
  and live biomaRt queries (Ensembl) for zebrafish, mouse and human.
- **Steps:** adds TrEMBL and Swiss-Prot UniProt IDs for the zebrafish, mouse and
  human Ensembl gene IDs; empty strings are converted to `NA`.
- **Output:** `NothoIDs_local_to_ensembl_to_human_mouse_zebrafish_to_protein_042025_Ensembl113.tsv`


## Acknowledgments

The annotation table in the `resources/` folder
(`NothoIDs_local_to_ensembl_to_human_mouse_zebrafish_032025_Ensembl113.tsv`) was
produced by @[Danvor](https://github.com/Danvor) as a shared resource for the Biology of Aging Lab.
