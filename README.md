# Single-Cell RNA-seq Analysis of COVID-19 PBMCs

Analysis of immune cell composition and gene expression changes in peripheral blood mononuclear cells (PBMCs) from COVID-19 patients versus healthy controls, using single-cell RNA sequencing data.

![UMAP of annotated cell types](outputs/umap_celltypes.png)

## Motivation

Bulk RNA-seq measures average gene expression across a mixed population of cells, which can obscure biologically important changes that occur in specific, sometimes rare, cell populations. Single-cell RNA-seq resolves this by measuring gene expression in individual cells, making it possible to ask not just *"did gene expression change?"* but *"which specific immune cell types changed, and how?"* — a distinction that matters a great deal in an infectious disease context like COVID-19, where different arms of the immune system respond very differently to infection.

This project applies a standard single-cell analysis pipeline to a public COVID-19 PBMC dataset, with the goal of identifying immune cell populations and gene expression signatures that distinguish COVID-19 patients from healthy individuals.

## Dataset

- **Source**: [GEO accession GSE150728](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150728) (Wilk et al., Stanford University)
- **Samples**: 13 total — 7 COVID-19 patients, 6 healthy controls
- **Platform**: 10x Genomics droplet-based scRNA-seq, sequenced on Illumina NovaSeq 6000
- **Cells analyzed**: 81,353 cells after quality control (from ~157,000 raw droplets)

Raw data is not included in this repository due to file size; it can be downloaded directly from GEO using the accession above.

## Methods

Analysis was performed in **R** using the **Seurat** package (v5).

1. **Quality control** — Cells were filtered to retain those with 250–2,500 detected genes and <20% mitochondrial read content, removing likely empty droplets, doublets, and dying cells. ~82% of cells passed QC per sample on average.
2. **Normalization** — Log-normalization (scale factor 10,000) to correct for differences in sequencing depth between cells.
3. **Feature selection** — Top 2,000 highly variable genes identified via variance-stabilizing transformation (VST).
4. **Dimensionality reduction** — PCA on scaled variable features; top 20 principal components retained based on elbow plot inspection.
5. **Clustering** — Shared nearest-neighbor graph clustering (Louvain algorithm, resolution = 0.5), yielding 19 clusters (modularity = 0.92).
6. **Visualization** — UMAP for 2D embedding of clusters.
7. **Cell-type annotation** — Clusters annotated manually using canonical marker genes identified via `FindAllMarkers` (e.g., CD3/IL7R for T cells, MS4A1/CD79A for B cells, S100A8/S100A9 for monocytes).
8. **Composition analysis** — Per-sample cell-type proportions compared between COVID-19 and healthy groups (Wilcoxon rank-sum test).
9. **Differential expression** — Gene expression compared between conditions within classical monocytes (Wilcoxon rank-sum test, Seurat `FindMarkers`).

## Key findings

### 19 immune cell populations identified

The pipeline recovered the expected PBMC cell-type landscape, including T cell subsets (naive/memory CD4, CD8), B cells, plasma cells (IgA/IgG), NK cells, multiple monocyte states, platelets, dendritic cell subtypes, basophils, and neutrophils — validated against canonical marker genes at each step.

### IFN-stimulated monocytes are expanded in COVID-19 patients

A distinct monocyte population marked by interferon-stimulated genes (IFI27, IFI6, IFITM3) was nearly absent in healthy samples but present — at variable levels — in most COVID-19 samples. This pattern was visually clear but did not reach statistical significance in a per-sample proportion test (Wilcoxon rank-sum, p = 0.29), likely reflecting the small cohort size (n = 13) and known heterogeneity in COVID-19 immune response between patients. This finding is best interpreted as exploratory.

### Classical monocytes show a shift toward an activated, immunosuppressive state in COVID-19

Within classical monocytes specifically, COVID-19 samples showed:
- **Upregulation** of alarmins **S100A8/S100A9/S100A12** — inflammatory danger signals consistently linked to COVID-19 severity in published literature
- **Downregulation** of MHC class II antigen presentation genes (**HLA-DRB1, HLA-DQB1, HLA-B, CD74**) — consistent with reports of impaired antigen presentation capacity in COVID-19 monocytes

This pattern replicates a well-documented immunological signature of COVID-19 and represents the strongest, most consistent finding in this analysis.

![S100A8 and HLA-DRB1 expression by condition](outputs/monocyte_de_violin.png)

## Limitations

- **Small cohort size** (n = 7 COVID, n = 6 healthy) limits statistical power, particularly for sample-level comparisons like cell-type composition.
- **No severity metadata** was available for COVID-19 samples, so this analysis cannot distinguish mild from severe disease.
- **Cell-level differential expression** does not account for patient-level non-independence (cells from the same patient are correlated) — a phenomenon known as pseudo-replication in single-cell analysis. A pseudobulk approach (aggregating expression per patient before testing) would be a more statistically conservative follow-up.
- A small red blood cell contamination cluster was identified and excluded from biological interpretation, a common technical artifact in PBMC preparations.

## Future work

- Pseudobulk differential expression for more statistically rigorous patient-level comparisons
- RNA velocity analysis using the intron/exon-spanning read data included in the original dataset
- Extension to severity-stratified cohorts, pending data availability (e.g., Norwegian cohorts such as HUNT, subject to appropriate data access approval)

## Tools

R, Seurat, ggplot2, dplyr, tidyr

## Reproducing this analysis

1. Download raw data from [GEO GSE150728](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150728)
2. Extract to `data/GSE150728_data/`
3. Run scripts in `scripts/` in numbered order
