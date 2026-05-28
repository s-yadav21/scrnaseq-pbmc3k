suppressMessages(library(Seurat))
suppressMessages(library(ggplot2))

# -------------------------------------------------------------------------
# 1. Snakemake Variables- Input/OutputParameters
# -------------------------------------------------------------------------
seurat_in        <- snakemake@input[["seurat_filtered"]]
seurat_out       <- snakemake@output[["seurat_clustered"]]
elbow_out        <- snakemake@output[["elbow_plot"]]
umap_cluster_out <- snakemake@output[["umap_clusters"]]

n_var_features   <- snakemake@config[["n_variable_features"]]
n_pcs            <- snakemake@config[["n_pcs"]]
resolution       <- snakemake@config[["resolution"]]

# -------------------------------------------------------------------------
# 2. Load Filtered Object
# -------------------------------------------------------------------------
seurat_obj <- readRDS(seurat_in)
cat("Loaded filtered object:", ncol(seurat_obj), "cells\n")

# -------------------------------------------------------------------------
# 3. Normalize
# -------------------------------------------------------------------------
seurat_obj <- NormalizeData(
  seurat_obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

# -------------------------------------------------------------------------
# 4. Find Highly Variable Features
# -------------------------------------------------------------------------
seurat_obj <- FindVariableFeatures(
  seurat_obj,
  selection.method = "vst",
  nfeatures = n_var_features,
  verbose = FALSE
)

cat("Top variable features identified:", n_var_features, "\n")

# -------------------------------------------------------------------------
# 5. Scale Data
# -------------------------------------------------------------------------

seurat_obj <- ScaleData(
  seurat_obj,
  features = VariableFeatures(seurat_obj),
  verbose = FALSE
)

# -------------------------------------------------------------------------
# 6. PCA
# -------------------------------------------------------------------------
seurat_obj <- RunPCA(
  seurat_obj,
  features = VariableFeatures(seurat_obj),
  npcs = 50,
  verbose = FALSE
)

# Elbow plot — use this to confirm n_pcs choice in config
p_elbow <- ElbowPlot(seurat_obj, ndims = 30) +
  geom_vline(xintercept = n_pcs, linetype = "dashed", color = "red") +
  labs(title = paste0("Elbow plot — red line at PC ", n_pcs)) +
  theme_bw()

ggsave(elbow_out, p_elbow, width = 7, height = 5, dpi = 300)

cat("PCA complete. Using top", n_pcs, "PCs for clustering.\n")

# -------------------------------------------------------------------------
# 7. Find Neighbors + Cluster
# -------------------------------------------------------------------------
seurat_obj <- FindNeighbors(
  seurat_obj,
  dims = 1:n_pcs,
  verbose = FALSE
)

seurat_obj <- FindClusters(
  seurat_obj,
  resolution = resolution,
  verbose = FALSE
)

n_clusters <- length(unique(Idents(seurat_obj)))
cat("Clusters found:", n_clusters, "at resolution", resolution, "\n")

# -------------------------------------------------------------------------
# 8. UMAP
# -------------------------------------------------------------------------
seurat_obj <- RunUMAP(
  seurat_obj,
  dims = 1:n_pcs,
  verbose = FALSE
)

# UMAP colored by cluster
p_umap <- DimPlot(
  seurat_obj,
  reduction = "umap",
  label = TRUE,
  label.size = 5,
  pt.size = 0.5
) +
  labs(title = paste0("UMAP — ", n_clusters, " clusters (resolution ", resolution, ")")) +
  theme(legend.position = "right")

ggsave(umap_cluster_out, p_umap, width = 8, height = 7, dpi = 300)

# -------------------------------------------------------------------------
# 9. Save Clustered Object
# -------------------------------------------------------------------------
saveRDS(seurat_obj, file = seurat_out)
cat("Saved clustered Seurat object to:", seurat_out, "\n")
