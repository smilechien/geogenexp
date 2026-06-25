# geogenexp
# Flexible GEO / CSV Visual Dashboard with TAAA-FLCA Analysis

## Overview

This Shiny application provides a flexible workflow for GEO datasets, uploaded expression tables, and pasted tabular data. It supports differential-expression style analysis, probe-to-gene conversion, heatmap visualization, ROC/AUC purification, UMAP quality checking, slopegraph visualization, and TAAA co-word FLCA network analysis.

The app was designed for mixed biomedical and general tabular data. Numeric data can be analyzed as expression-like matrices, while unlabeled text or unlabeled numeric tables can be analyzed with a TAAA-free co-word FLCA workflow.

## Main features

1. GEO online input, including examples such as GSE79973 and GSE8401.
2. CSV upload for expression-style data.
3. Optional pasted input data area with automatic format detection.
4. Probe-to-gene mapping before analysis, with package-based mapping and fallback logic when possible.
5. Boxplot, density plot, UMAP, volcano plot, heatmap, ROC curve, dendrograms, and sample QC tables.
6. Slopegraph for prior columns using the final top genes/elements after FLCA.
7. TAAA co-word FLCA network analysis with theme frequency, number, and percentage tables.
8. Heatmap with down-regulated and up-regulated blocks, top group color band, and left regulation color band.

## Required R packages

Install CRAN packages:

```r
install.packages(c(
  "shiny", "umap", "ggplot2", "dplyr", "tidyr", "reshape2",
  "ggrepel", "DT", "pheatmap", "pROC", "igraph"
))
```

Install Bioconductor packages:

```r
install.packages("BiocManager")
BiocManager::install(c("GEOquery", "limma", "Biobase", "AnnotationDbi"))
```

Optional annotation packages for probe conversion:

```r
BiocManager::install("hgu133plus2.db")  # GPL570
BiocManager::install("hgu133a.db")      # GPL96 / GSE8401
```

If an annotation package is missing, the app is designed to continue where possible and may keep the original IDs or use a platform-table fallback.

## Input modes

### 1. GEO online

Choose **GEO online**, enter a GEO Series ID, and provide the platform pattern if multiple platforms exist. For example:

- `GSE79973` with `GPL570`
- `GSE8401` with `GPL96`

Use **Run ex. GSE8401** to load the melanoma example. For GSE8401, checking **Convert probe IDs to gene symbols before analysis** is recommended so GPL96 probe IDs can be displayed as gene symbols when mapping is available.

### 2. Upload expression CSV

Upload a CSV file in which the first column contains gene, probe, item, or element names. Other columns should be numeric sample or time-point columns. Optional columns such as `logFC` and `log10P` may be included.

### 3. Pasted input data

Check **Use pasted input data below instead of GEO/upload CSV** and paste a tab-delimited or CSV-like table.

Example with group labels in the last row:

```text
name	A1	A2	A3	A4	A5
Quan_Hongchan	90	84.8	76.8	92.4	81.6
Chen_Yuxi	82.5	78.4	89.1	89.1	81.6
Kim_Mi-rae	80	67.5	72.6	76.8	75.2
Caeli_McKay	72	63	76.8	75.9	76.8
Gabriela_Agúndez	67.5	79.2	62.4	69.3	72
Andrea_Spendolini-Sirieix	76.8	62.4	64.5	60.2	81.6
Ellie_Cole	64.5	72	67.2	67.2	62.4
Alejandra_Orozco	63	64	68.8	67.2	57.6
Matsuri_Arai	63	66	65.25	65.8	54.4
Sarah_Jodoin_Di_Maria	72	64.5	56	42.05	67.2
Melissa_Wu	58.5	64	40.6	52.8	62.4
Else_Praasterink	52.2	44.8	45	57.6	50.75
profile	control	case	case	control	control
```

## Automatic pasted-data rules

The app checks for the labels `profile`, `group`, `cluster`, or `class`.

### Rule A. Last column contains profile/group/cluster/class

If the last column name is `profile`, `group`, `cluster`, or `class`, the app treats that column as the group label. Rows are treated as samples or items, and the numeric middle columns are transposed before expression-style analysis.

### Rule B. Last row starts with profile/group/cluster/class

If the last row begins with `profile`, `group`, `cluster`, or `class`, the app treats that last row as sample metadata. The pasted metadata box is ignored. The remaining rows are used as genes, items, or elements.

### Rule C. Text cells without profile/group/cluster/class

If cells contain text and no group label marker is present, the app runs TAAA-free co-word FLCA analysis. It reports cluster-leader themes and a frequency table with number and percentage for each theme.

### Rule D. Numeric cells without profile/group/cluster/class

If cells are numeric but no group label marker is present, the app still runs TAAA co-word FLCA analysis. It treats rows/elements as tokens for leader-theme discovery and reports number and percentage for each cluster leader.

## Heatmap tab

The **8. Heatmap** tab displays:

- Top n down-regulated block first.
- Top n up-regulated block second.
- Rows sorted by p-value within each block, not globally re-sorted.
- Columns ordered by group/condition and then SampleID.
- A top color band showing case/control or custom group labels.
- A left color band showing decline/down and increase/up.
- Blue-white-red row z-score colors.

## Slopegraph

The **3. Slopegraph** panel replaces the original mean-variance trend. It draws the first up-to-12 numeric/sample columns for the final top 20 genes or elements after FLCA. This is useful for observing how selected features change across samples, time points, or ranked columns.

## TAAA co-word FLCA tab

The **TAAA co-word FLCA** tab shows:

- Network plot after FLCA clusters are known.
- Theme frequency table with number and percentage.
- Row or sample assignment by leader theme.
- Term/element frequency table.
- Co-word edge list.
- Input preview and Sample IDs.

## Running the app locally

Put `app.R` in a project folder and run:

```r
shiny::runApp(".")
```

For GitHub, a suggested structure is:

```text
project-folder/
├── app.R
├── README.md
└── data/                 # optional example files
```

## Troubleshooting

### The heatmap is too wide

The current heatmap is set to fit the panel width. If many samples are used, increase the browser width or adjust the plot height.

### Probe IDs still appear instead of gene symbols

Check **Convert probe IDs to gene symbols before analysis**. For GSE8401/GPL96, install:

```r
BiocManager::install("hgu133a.db")
```

If the package is unavailable, the app may keep original probe IDs or use platform-table fallback mapping.

### No case/control labels are supplied

If no group labels are found, the app switches to TAAA co-word FLCA mode and reports frequency and percentage by leader theme rather than forcing case/control analysis.

## Citation note

When using the app in a manuscript, describe the workflow as a flexible Shiny framework for GEO/CSV/pasted-data analysis, heatmap-based top n down/up visualization, ROC/AUC purification, and TAAA-FLCA network-based theme assignment.

