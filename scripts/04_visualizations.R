suppressMessages(library(Seurat))
suppressMessages(library(ggplot2))
suppressMessages(library(dplyr))

# -------------------------------------------------------------------------
# 1. Snakemake Variables- Input/Output/Parameters
# -------------------------------------------------------------------------
seurat_in       <- snakemake@input[["seurat_annotated"]]
featureplot_out <- snakemake@output[["featureplot"]]
heatmap_out     <- snakemake@output[["heatmap"]]
composition_out <- snakemake@output[["composition"]]

# -------------------------------------------------------------------------
# 2. Load Annotated Object
# -------------------------------------------------------------------------
seurat_obj <- readRDS(seurat_in)
cat("Cell types:", paste(levels(seurat_obj), collapse = ", "), "\n")

# -------------------------------------------------------------------------
# 3. Feature Plot — canonical markers per cell type
# -------------------------------------------------------------------------
feature_genes <- c(
  "CCR7",    # Naive CD4 T
  "AQP3",    # Memory CD4 T
  "CD8A",    # CD8 T
  "CD79A",   # B cells
  "LYZ",     # CD14 Monocytes
  "FCGR3A",  # CD16 Monocytes
  "GZMB",    # NK cells
  "FCER1A",  # Dendritic cells
  "PPBP"     # Platelets
)

p_feature <- FeaturePlot(
  seurat_obj,
  features = feature_genes,
  ncol = 3,
  pt.size = 0.3,
  order = TRUE           # plots highest-expressing cells on top
) &
  theme_bw() &
  theme(
    axis.text  = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

ggsave(featureplot_out, p_feature, width = 12, height = 14, dpi = 300)
cat("Feature plot saved\n")

# -------------------------------------------------------------------------
# 4. Heatmap — top 5 markers per cell type
# -------------------------------------------------------------------------
suppressMessages(library(dplyr))

# Read the marker table saved in step 3
markers <- read.csv(snakemake@input[["markers_table"]])

top5 <- markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = 5) %>%
  pull(gene)

seurat_obj <- SetIdent(seurat_obj, value = "cell_type")

p_heatmap <- DoHeatmap(
  seurat_obj,
  features = top5,
  group.bar = TRUE,
  size = 3
) +
  theme(axis.text.y = element_text(size = 7)) +
  labs(title = "Top 5 marker genes per cell type")

ggsave(heatmap_out, p_heatmap, width = 14, height = 10, dpi = 300)
cat("Heatmap saved\n")

# -------------------------------------------------------------------------
# 5. Cell Type Composition Bar Chart
# -------------------------------------------------------------------------
composition_df <- as.data.frame(table(seurat_obj$cell_type)) %>%
  rename(CellType = Var1, Count = Freq) %>%
  mutate(Percent = round(Count / sum(Count) * 100, 1)) %>%
  arrange(desc(Count))

p_composition <- ggplot(composition_df, aes(
  x = reorder(CellType, Count),
  y = Count,
  fill = CellType
)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = paste0(Percent, "%")),
            hjust = -0.15, size = 3.5) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "Cell type composition — PBMC 3K",
    x = NULL,
    y = "Number of cells"
  ) +
  theme_bw() +
  theme(legend.position = "none")

ggsave(composition_out, p_composition, width = 8, height = 6, dpi = 300)
cat("Composition plot saved\n")
