# scRNA-seq Analysis Pipeline — PBMC 3K

A reproducible single-cell RNA-seq analysis pipeline built with **Seurat v5** and **Snakemake**, applied to the 10x Genomics PBMC 3K dataset. The pipeline covers QC, normalization, dimensionality reduction, unsupervised clustering, and cell type annotation.

---

## Dataset

- **Source**: [10x Genomics PBMC 3K](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0)
- **Input**: CellRanger-filtered feature-barcode matrix
- **After QC**: 2,638 cells · 13,714 genes

---

## Pipeline Overview

```
Raw counts (CellRanger output)
        │
        ▼
01_qc_filtering.R         — QC metrics, outlier removal
        │
        ▼
02_normalization_clustering.R  — LogNormalize, HVGs, PCA, UMAP, Leiden clustering
        │
        ▼
03_markers_annotation.R   — FindAllMarkers (Wilcoxon), manual cell type labelling
        │
        ▼
04_visualizations.R       — Feature plots, heatmap, composition bar chart
```

Snakemake manages rule dependencies and reruns only affected steps when inputs change.

---

## Repository Structure

```
scrnaseq-pbmc3k/
├── environments.yml          # Conda environment spec
├── config.yaml               # All tunable parameters
├── Snakefile                 # Workflow rules
├── scripts/
│   ├── 01_qc_filtering.R
│   ├── 02_normalization_clustering.R
│   ├── 03_markers_annotation.R
│   └── 04_visualizations.R
├── data/
│   └── pbmc3k/
│       └── filtered_gene_bc_matrices/   # not tracked by git
└── results/
    ├── seurat/                           # .rds objects (not tracked by git)
    ├── tables/
    │   └── cluster_markers.csv
    └── figures/
        ├── violin_qc.png
        ├── scatter_qc.png
        ├── elbow_plot.png
        ├── umap_clusters.png
        ├── umap_annotated.png
        ├── dotplot_markers.png
        ├── featureplot.png
        ├── heatmap.png
        └── composition.png
```

---

## Parameters (`config.yaml`)

| Parameter | Value | Description |
|---|---|---|
| `min_features` | 200 | Min genes per cell |
| `max_features` | 2500 | Max genes per cell (doublet filter) |
| `max_pct_mito` | 5 | Max % mitochondrial reads |
| `min_cells` | 3 | Min cells a gene must appear in |
| `n_variable_features` | 2000 | HVGs selected for PCA |
| `n_pcs` | 10 | PCs used for neighbor graph |
| `resolution` | 0.5 | Leiden clustering resolution |
| `top_markers_per_cluster` | 5 | Markers shown in heatmap |

---

## Reproduction

### 1. Clone and download data

```bash
git clone https://github.com/YOUR_USERNAME/scrnaseq-pbmc3k.git
cd scrnaseq-pbmc3k

# Download PBMC 3K from 10x Genomics
wget https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz
tar -xzf pbmc3k_filtered_gene_bc_matrices.tar.gz -C data/pbmc3k/
```

### 2. Set up environment

```bash
conda env create -f environments.yml
conda activate scrnaseq
```

> **Note (osx-arm64 / R 4.6)**: If environment creation fails, install R packages manually:
> ```r
> install.packages(c("Seurat", "dplyr", "ggplot2", "patchwork"))
> BiocManager::install("limma")
> ```

### 3. Run the pipeline

```bash
# Dry run — verify all rules resolve
snakemake -n

# Full run (single core)
snakemake --cores 1

# Full run (parallel)
snakemake --cores 4
```

## Results

### QC filtering

Cells were retained if they had between 200–2,500 detected genes and < 5% mitochondrial reads. 2,638 of 2,700 cells passed. `nFeature_RNA` and `nCount_RNA` were strongly correlated (r = 0.95); `pct_mito` was negatively correlated with `nCount_RNA` (r = −0.13), as expected.

### Dimensionality reduction & clustering

HVG selection (2,000 genes) → PCA → elbow plot confirmed PC 10 as the cutoff → KNN graph (k = 20) → Leiden clustering at resolution 0.5 → UMAP. 9 clusters were recovered.

### Cell type annotation

Clusters were annotated by cross-referencing top Wilcoxon marker genes against canonical PBMC markers. All 9 clusters resolved to known cell types with no ambiguous or stress-associated clusters.

| Cluster | Top markers | Cell type |
|---|---|---|
| 0 | CCR7, LEF1 | Naive CD4 T cells |
| 1 | S100A8, S100A12, FOLR3 | CD14 Monocytes |
| 2 | AQP3, CD40LG | Memory CD4 T cells |
| 3 | CD79A, VPREB3, LINC00926 | B cells |
| 4 | CD8A, GZMK, GZMH | CD8 T cells |
| 5 | CDKN1C, MS4A4A, CKB | CD16 Monocytes |
| 6 | GZMB, SH2D1B, AKR1C3 | NK cells |
| 7 | FCER1A, SERPINF1, CLIC2 | Dendritic cells |
| 8 | CLDN5, LY6G6F, GP9 | Platelets |

### Cell type composition

Naive CD4 T cells were the most abundant population (25.9%), followed by CD14 Monocytes (18.2%) and Memory CD4 T cells (18.0%). Platelets were the smallest population (0.5%), consistent with their rarity in PBMCs.

---

## Key Figures

| Figure | Description |
|---|---|
| `violin_qc.png` | Per-cell QC metric distributions |
| `scatter_qc.png` | nCount vs nFeature and nCount vs pct_mito |
| `elbow_plot.png` | PCA variance explained — PC cutoff selection |
| `umap_clusters.png` | UMAP coloured by Leiden cluster |
| `umap_annotated.png` | UMAP coloured by annotated cell type |
| `dotplot_markers.png` | Canonical marker expression across cell types |
| `featureplot.png` | Per-gene expression overlaid on UMAP |
| `heatmap.png` | Top 5 markers × all cells, grouped by cell type |
| `composition.png` | Cell count and percentage per cell type |

---

## Dependencies

| Tool | Version | Purpose |
|---|---|---|
| R | 4.6 | Analysis runtime |
| Seurat | 5.0 | scRNA-seq analysis framework |
| Snakemake | 7.32 | Workflow management |
| ggplot2 | 3.5 | Visualization |
| dplyr | 1.1 | Data manipulation |
| patchwork | 1.2 | Plot composition |

---

## References

- Hao et al. (2021). *Integrated analysis of multimodal single-cell data.* Cell. https://doi.org/10.1016/j.cell.2021.04.048
- 10x Genomics PBMC 3K dataset: https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0
