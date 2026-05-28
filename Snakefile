configfile: "config/config.yaml"

rule all:
    input:
        # QC
        "results/figures/violin_qc.png",
        "results/figures/scatter_qc.png",
        "results/seurat/seurat_filtered.rds",
        # Clustering
        "results/figures/elbow_plot.png",
        "results/figures/umap_clusters.png",
        "results/seurat/seurat_clustered.rds",
        # Annotation
        "results/figures/dotplot_markers.png",
        "results/figures/umap_annotated.png",
        "results/seurat/seurat_annotated.rds",
        "results/tables/cluster_markers.csv",
        # Visualizations
        "results/figures/featureplot.png",
        "results/figures/heatmap.png",
        "results/figures/composition.png"


rule qc_filtering:
    input:
        data_dir = "data/raw/filtered_gene_bc_matrices/hg19/"
    output:
        seurat_filtered = "results/seurat/seurat_filtered.rds",
        violin_plot     = "results/figures/violin_qc.png",
        scatter_plot    = "results/figures/scatter_qc.png"
    script:
        "scripts/01_qc_filtering.R"

rule normalization_clustering:
    input:
        seurat_filtered  = "results/seurat/seurat_filtered.rds"
    output:
        seurat_clustered = "results/seurat/seurat_clustered.rds",
        elbow_plot       = "results/figures/elbow_plot.png",
        umap_clusters    = "results/figures/umap_clusters.png"
    script:
        "scripts/02_normalization_clustering.R"

rule markers_annotation:
    input:
        seurat_clustered = "results/seurat/seurat_clustered.rds"
    output:
        seurat_annotated = "results/seurat/seurat_annotated.rds",
        markers_table    = "results/tables/cluster_markers.csv",
        dotplot          = "results/figures/dotplot_markers.png",
        umap_annotated   = "results/figures/umap_annotated.png"
    script:
        "scripts/03_markers_annotation.R"

rule visualizations:
    input:
        seurat_annotated = "results/seurat/seurat_annotated.rds",
        markers_table    = "results/tables/cluster_markers.csv"
    output:
        featureplot  = "results/figures/featureplot.png",
        heatmap      = "results/figures/heatmap.png",
        composition  = "results/figures/composition.png"
    script:
        "scripts/04_visualizations.R"


