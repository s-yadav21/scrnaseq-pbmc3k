suppressMessages(library(Seurat))
suppressMessages(library(ggplot2))
suppressMessages(library(dplyr))

# -------------------------------------------------------------------------
# 1. Snakemake Variables- Input/Output/Parameters
# -------------------------------------------------------------------------
data_dir      <- snakemake@input[["data_dir"]]
seurat_out    <- snakemake@output[["seurat_filtered"]]
violin_out    <- snakemake@output[["violin_plot"]]
scatter_out   <- snakemake@output[["scatter_plot"]]

min_features  <- snakemake@config[["min_features"]]
max_features  <- snakemake@config[["max_features"]]
max_mito_pct  <- snakemake@config[["max_mito_pct"]]

# -------------------------------------------------------------------------
# 2. Load 10x Data
# -------------------------------------------------------------------------
counts <- Read10X(data.dir = data_dir)

seurat_obj <- CreateSeuratObject(
  counts = counts,
  project = "PBMC3K",
  min.cells = 3,       # gene must appear in at least 3 cells
  min.features = 200   # cell must have at least 200 genes
)

cat("Cells before QC filtering:", ncol(seurat_obj), "\n")

# -------------------------------------------------------------------------
# 3. Compute QC Metrics
# -------------------------------------------------------------------------
# Mitochondrial gene percentage — high % = dying/low quality cell
seurat_obj[["pct_mito"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

# -------------------------------------------------------------------------
# 4. QC Plots — Before Filtering
# -------------------------------------------------------------------------
# Violin plot: nFeature, nCount, pct_mito
p_violin <- VlnPlot(
  seurat_obj,
  features = c("nFeature_RNA", "nCount_RNA", "pct_mito"),
  ncol = 3,
  pt.size = 0.1
) & theme(axis.title.x = element_blank())

ggsave(violin_out, p_violin, width = 10, height = 5, dpi = 300)

# Scatter: nCount vs pct_mito and nCount vs nFeature
p1 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "pct_mito")
p2 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
p_scatter <- p1 + p2

ggsave(scatter_out, p_scatter, width = 10, height = 5, dpi = 300)

# -------------------------------------------------------------------------
# 5. Filter Low-Quality Cells
# -------------------------------------------------------------------------
seurat_obj <- subset(
  seurat_obj,
  subset = nFeature_RNA > min_features &
           nFeature_RNA < max_features &
           pct_mito < max_mito_pct
)

cat("Cells after QC filtering:", ncol(seurat_obj), "\n")
cat("Genes retained:", nrow(seurat_obj), "\n")

# -------------------------------------------------------------------------
# 6. Save Filtered Object
# -------------------------------------------------------------------------
saveRDS(seurat_obj, file = seurat_out)
cat("Saved filtered Seurat object to:", seurat_out, "\n")
