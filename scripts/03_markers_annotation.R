suppressMessages(library(Seurat))
suppressMessages(library(ggplot2))
suppressMessages(library(dplyr))

# -------------------------------------------------------------------------
# 1. Snakemake Variables- Input/Output/Parameters
# -------------------------------------------------------------------------
seurat_in        <- snakemake@input[["seurat_clustered"]]
seurat_out       <- snakemake@output[["seurat_annotated"]]
markers_out      <- snakemake@output[["markers_table"]]
dotplot_out      <- snakemake@output[["dotplot"]]
umap_annotated   <- snakemake@output[["umap_annotated"]]

top_markers_n    <- snakemake@config[["top_markers_per_cluster"]]

# -------------------------------------------------------------------------
# 2. Load Clustered Object
# -------------------------------------------------------------------------
seurat_obj <- readRDS(seurat_in)
cat("Clusters in object:", length(unique(Idents(seurat_obj))), "\n")

# -------------------------------------------------------------------------
# 3. Find Marker Genes Per Cluster
# -------------------------------------------------------------------------
# Uses Wilcoxon rank-sum test by default
# min.pct = 0.25: gene must be expressed in 25% of cells in the cluster
# logfc.threshold = 0.25: minimum fold change
all_markers <- FindAllMarkers(
  seurat_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  verbose = FALSE
)

# Save full marker table
write.csv(all_markers, markers_out, row.names = FALSE)
cat("Marker table saved:", nrow(all_markers), "markers across all clusters\n")

# Print top 3 per cluster to console
top3 <- all_markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = 3)

cat("\nTop 3 markers per cluster:\n")
print(as.data.frame(top3[, c("cluster", "gene", "avg_log2FC", "p_val_adj")]))

# -------------------------------------------------------------------------
# 4. Manual Cell Type Annotation
# -------------------------------------------------------------------------
# Based on canonical PBMC markers
# Adjust these assignments after checking your top3 output above
cell_type_labels <- c(
  "0" = "Naive CD4 T cells",
  "1" = "CD14 Monocytes",
  "2" = "Memory CD4 T cells",        # may be memory vs naive — check markers
  "3" = "B cells",
  "4" = "CD8 T cells",
  "5" = "CD16 Monocytes",
  "6" = "NK cells",
  "7" = "Dendritic cells",
  "8" = "Platelets"
)

seurat_obj <- RenameIdents(seurat_obj, cell_type_labels)

# Store annotation in metadata
seurat_obj$cell_type <- Idents(seurat_obj)

cat("\nCell type distribution:\n")
print(table(seurat_obj$cell_type))

# -------------------------------------------------------------------------
# 5. UMAP Colored by Cell Type
# -------------------------------------------------------------------------
p_umap_annotated <- DimPlot(
  seurat_obj,
  reduction = "umap",
  label = TRUE,
  label.size = 4,
  pt.size = 0.5,
  repel = TRUE
) +
  labs(title = "UMAP — cell type annotation") +
  theme_bw() +
  theme(legend.position = "right")

ggsave(umap_annotated, p_umap_annotated, width = 9, height = 7, dpi = 300)

# -------------------------------------------------------------------------
# 6. Dot Plot — Canonical Markers Per Cell Type
# -------------------------------------------------------------------------
canonical_markers <- c(
  "CD3D", "CD3E",          # T cells
  "CD8A",                  # CD8 T cells
  "IL7R", "CCR7",          # CD4 naive T
  "CD14", "LYZ",           # CD14 Monocytes
  "FCGR3A", "MS4A7",       # CD16 Monocytes
  "CD19", "MS4A1",         # B cells
  "GNLY", "NKG7",          # NK cells
  "FCER1A", "CST3",        # Dendritic cells
  "PPBP"                   # Platelets
)

p_dotplot <- DotPlot(
  seurat_obj,
  features = canonical_markers
) +
  coord_flip() +
  labs(
    title = "Canonical marker expression by cell type",
    x = "Marker gene",
    y = "Cell type"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(dotplot_out, p_dotplot, width = 10, height = 8, dpi = 300)

# -------------------------------------------------------------------------
# 7. Save Annotated Object
# -------------------------------------------------------------------------
saveRDS(seurat_obj, file = seurat_out)
cat("Saved annotated Seurat object to:", seurat_out, "\n")
