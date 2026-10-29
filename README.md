# Tear Fluid and Vitreous Proteomics Pipeline

An R pipeline for processing, analyzing, and visualizing label-free quantitative proteomics data. Designed for tear fluid and vitreous proteomics of streptozotocin (STZ)-induced type 1 diabetic and non-diabetic C57BL/6J male mice. This pipeline was created for the differential abundance analysis and human orthology analysis of the manuscript titled "Tear fluid reveals early candidate biomarkers in a mouse model of streptozotocin-induced hyperglycemia".

## Pipeline Overview

The workflow has 3 R scripts, each for a specific phase of the proteomic analysis.

**1. Tear fluid** (`tear_fluid/01_DEA_limma_translatability_tears.R`)

- **Differential abundance analysis (limma).** Compares diabetic vs non-diabetic mice at 1 and 3 months, the diabetic signature (1 and 3 months combined), and 3 vs 1 month within each group.
  - Filtering: proteins with at least one unique peptide and at least 2 non-zero pools in every group.
  - Statistics: moderated t-test with empirical Bayes; differentially abundant proteins (DAPs) have a Benjamini-Hochberg FDR < 0.05 and a fold change > 1.5.
- **Presence/absence.** Identifies proteins detected in one group and absent in the other.
- **Human orthology.** Assigns the human ortholog of every tested protein (HCOP, through babelgene) and calculates its percentage of amino acid identity (global alignment of UniProt sequences).
- **Figures.** Volcano plots; a heatmap and individual pools of the DAPs at 1 month; the diabetic signature with 95% confidence intervals; identity of the DAPs with their human orthologs; and PCA at 1 and 3 months.
- **Tables.** Excel tables for the article; a supplementary table with all tested proteins; the input lists for STRING (string-db.org); and the orthology of all tested proteins.

**2. Vitreous** (`vitreous/01_DEA_limma_translatability_vitreous.R`)

- **Differential abundance analysis (limma).** Diabetic vs non-diabetic mice at 3 months, with the same filtering, model and thresholds as tear fluid.
- **Presence/absence and human orthology.** As in tear fluid.
- **Figures.** Volcano plot and PCA.
- **Tables.** Supplementary table with all tested proteins, and the orthology of all tested proteins.

**3. Orthology of tear fluid vs vitreous** (`02_orthology_tear_vs_vitreous.R`)

- **What it does.** Compares the proportion of proteins in each orthology type (1:1, many:1, 1:many or many:many, and no human ortholog) between the tear fluid and vitreous proteomes, and generates a bar plot and an Excel summary.
- **Requirements.** Uses the orthology tables from scripts 1 and 2, so it must be run after them.

## Repository Structure

```
├── README.md
├── 02_orthology_tear_vs_vitreous.R
├── tear_fluid/
│   ├── 01_DEA_limma_translatability_tears.R
│   ├── Raw_data_proteins/
│   └── Raw_data_peptides/
└── vitreous/
    ├── 01_DEA_limma_translatability_vitreous.R
    ├── Raw_data_proteins/
    └── Raw_data_peptides/
```

## Prerequisites & Installation

This pipeline requires R (>= 4.1.0). Please install the following CRAN and Bioconductor packages before running the scripts:

CRAN Packages

```
install.packages(c("tidyverse", "openxlsx", "ggrepel", "circlize", "babelgene"))
```

Bioconductor Packages

```
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("limma", "ComplexHeatmap", "pwalign"))
```

`pwalign` requires Bioconductor >= 3.19 (R >= 4.4). With older versions, install `Biostrings` instead; the scripts detect which one is available.

## Data Requirements

To run this pipeline, you will need:

1. **Raw_data_proteins.** CSV files exported from Progenesis QI for Proteomics with the columns `Accession`, `Peptide count`, `Unique peptides`, `Description` and the normalized abundance of each sample.
   - Tear fluid: `Control_1_mes_vs_STZ_1_mes_Total_proteins.csv` and `Control_3_meses_vs_STZ_3_meses_Total_proteins.csv`.
   - Vitreous: `Control_3_meses_vs_STZ_3_meses_total_proteins.csv`.
2. **Sample sheet** (`Raw_data_proteins/sample_sheet.csv` for tear fluid, `Raw_data_proteins/sample_sheet_vitreous.csv` for vitreous). A metadata CSV with two columns:
   - `muestra`: the sample ID, matching the raw data headers.
   - `condition`: `Control_1_mes`, `STZ_1_mes`, `Control_3_meses` or `STZ_3_meses`.
3. **Raw_data_peptides.** Peptide-level data exported from Progenesis QI for Proteomics, one CSV file per sample (HDMSE acquisition), provided for reference. They are not read by the scripts.
4. **Internet connection** for the orthology step, which downloads the protein sequences from UniProt. The sequences are saved in `results_limma/translatability/sequence_cache/`, so later runs work offline.

## How to Run

Run the scripts in order, with the working directory set to the folder of each script:

```
setwd("tear_fluid"); source("01_DEA_limma_translatability_tears.R"); setwd("..")
setwd("vitreous");   source("01_DEA_limma_translatability_vitreous.R"); setwd("..")
source("02_orthology_tear_vs_vitreous.R")
```

The results are written to `tear_fluid/results_limma/`, `vitreous/results_limma/` and `results_orthology/`.

## License

## Citation

If you use this pipeline in your research, please cite the following article:
