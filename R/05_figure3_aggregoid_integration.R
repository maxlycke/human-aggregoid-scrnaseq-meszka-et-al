# =============================================================================
# 05_figure3_aggregoid_integration.R
# Figure 3: aggregoid cells from all timepoints (days 2-5) integrated into one
# UMAP, shown separately for the three aggregoid conditions (double, triple
# inner, triple edge), each panel pooling all days.
#
# Steps
#   1. Load the aggregoid data, apply QC, and tidy the annotation
#   2. Integrate the timepoints with Seurat v5 reciprocal PCA (RPCA)
#   3. Compute the UMAP on the integrated embedding
#   4. Plot one UMAP panel per condition and write per-cell results
#
# This analysis is independent of the reference mapping (01-04) and uses only
# the aggregoid data. Cell-type labels come from the curated annotation in the
# metadata (`Anno_v2`); the integration and UMAP are used for display only.
#
# Inputs : paths$lab_counts, paths$lab_meta (see R/00_config.R)
# Outputs: results/figures/Figure3_UMAPs_by_condition.pdf
#          results/cells_aggregoid_integrated.csv   per-cell labels and UMAP coordinates
#          results/tables/aggregoid_cells_per_condition.csv
#          results/aggregoid_integrated.rds         integrated Seurat object (optional)
# Run from the repository root:  Rscript R/05_figure3_aggregoid_integration.R
# =============================================================================

source("R/00_config.R")
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(ggplot2); library(future)
})
plan("sequential")                        # integration is memory-heavy; no parallel workers
options(future.globals.maxSize = Inf)   # size check off: with a sequential plan nothing is
                                        # copied to other R processes, so it is not needed
set.seed(42)

fig_dir <- file.path(results_dir, "figures"); tab_dir <- file.path(results_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

## ---- Options -----------------------------------------------------------------
remove_labels <- f3_remove_labels   # excluded before integration (set in 00_config.R)
merge_labels  <- f3_merge_labels    # shown as one population (set in 00_config.R)
int_pcs       <- 70      # principal components computed and integrated
umap_dims_f3  <- 1:70    # integrated dimensions used for the UMAP
flip_x        <- f3_flip_x   # mirror the x-axis when plotting? set in 00_config.R (display only)
save_object   <- TRUE    # also save the integrated Seurat object (large file)


## =============================================================================
## 1. AGGREGOID DATA
## =============================================================================
## Same loading and QC as in 01_reference_mapping.R: annotated cells only,
## > 1,500 detected genes.
counts   <- readRDS(paths$lab_counts)
meta     <- read.csv(paths$lab_meta, header = TRUE, row.names = 1)
all_ig   <- CreateSeuratObject(counts = counts, assay = "RNA", min.cells = 0, min.features = 0)
ig_cells <- intersect(colnames(all_ig), rownames(meta))
all_ig   <- subset(all_ig, cells = ig_cells)
all_ig   <- AddMetaData(all_ig, meta[ig_cells, , drop = FALSE])
all_ig   <- subset(all_ig, subset = nFeature_RNA > query_min_genes)
rm(counts); invisible(gc())

## Curated annotation column (Anno_v2; falls back to Anno)
anno_col <- if ("Anno_v2" %in% colnames(all_ig@meta.data)) "Anno_v2" else "Anno"
all_ig$label <- fix_labels(all_ig@meta.data[[anno_col]])

## Anterior LPM is merged into lateral plate mesoderm, and cell types that are
## artefactual or represented by only a handful of cells (ectoderm, notochord)
## are removed. This is done BEFORE integration so that these cells do not
## influence the variable genes, the PCA or the integration.
all_ig$label <- ifelse(all_ig$label %in% names(merge_labels),
                       unname(merge_labels[all_ig$label]), all_ig$label)
all_ig <- all_ig[, !all_ig$label %in% remove_labels]

## Condition of each cell from its sample code (<day>_<lineages>_<variant>;
## see 00_config.R), pooled across days
sample_col <- if ("sample_id" %in% colnames(all_ig@meta.data)) "sample_id" else "orig.ident"
all_ig$condition <- factor(lab_condition_of(all_ig@meta.data[[sample_col]]), levels = condition_order)
stopifnot(!anyNA(all_ig$condition), !anyNA(all_ig$Day))

cat("Cells after QC and filtering:", ncol(all_ig), "\n")                  # 40,269
print(table(all_ig$Day, all_ig$condition))


## =============================================================================
## 2. INTEGRATION ACROSS TIMEPOINTS (RPCA)
## =============================================================================
## The RNA assay is split into one layer per day, so that normalisation,
## variable-gene selection and integration treat each day as a separate batch.
all_ig[["RNA"]] <- split(all_ig[["RNA"]], f = all_ig$Day)

## Log-normalisation, 3,000 variable genes (vst, per day; combined ranking),
## scaling and PCA with 70 components
all_ig <- NormalizeData(all_ig, verbose = FALSE)
all_ig <- FindVariableFeatures(all_ig, selection.method = "vst", nfeatures = n_hvg, verbose = FALSE)
all_ig <- ScaleData(all_ig, verbose = FALSE)
all_ig <- RunPCA(all_ig, npcs = int_pcs, verbose = FALSE)

## Reciprocal PCA integration (Seurat defaults). Anchors between days are found
## in a reciprocal PCA on the 2,000 top-ranked variable genes using 30
## dimensions (dims = 1:30); the anchors are then used to correct all 70 PCs
## (k.weight = 100). The result is a batch-corrected embedding, "integrated.rpca";
## the expression values themselves are not changed.
all_ig <- IntegrateLayers(
  object         = all_ig,
  method         = RPCAIntegration,
  orig.reduction = "pca",
  new.reduction  = "integrated.rpca",
  dims           = 1:30,       # Seurat default, stated explicitly
  k.weight       = 100,        # Seurat default, stated explicitly
  verbose        = FALSE)

## Re-join the per-day layers into one layer for downstream use
all_ig <- JoinLayers(all_ig)


## =============================================================================
## 3. UMAP OF THE INTEGRATED DATA
## =============================================================================
## UMAP on integrated dimensions 1-70 with n.neighbors = 30, min.dist = 0.3
## (Seurat defaults) and a fixed random seed.
all_ig <- RunUMAP(all_ig, reduction = "integrated.rpca", dims = umap_dims_f3,
                  n.neighbors = umap_nn, min.dist = umap_md, seed.use = umap_seed,
                  reduction.name = "umap.70", reduction.key = "umap70_", verbose = FALSE)


## =============================================================================
## 4. FIGURE AND RESULTS
## =============================================================================
labels_shown <- sort(unique(all_ig$label))
pal_f3 <- complete_palette(labels_shown)[labels_shown]     # same colours as all other figures

## One panel per condition, all days pooled, coloured by cell type.
## Panel titles are set in 00_config.R (condition_titles).
all_ig$panel <- factor(unname(condition_titles[as.character(all_ig$condition)]),
                       levels = unname(condition_titles[condition_order]))
p <- DimPlot(all_ig, reduction = "umap.70", group.by = "label", split.by = "panel",
             cols = pal_f3, label = TRUE, label.size = 3, repel = TRUE,
             pt.size = 0.75, ncol = 3, raster = FALSE) +
  ggtitle(NULL)
if (flip_x) p <- p + scale_x_reverse()                       # orientation only

ggsave(file.path(fig_dir, "Figure3_UMAPs_by_condition.pdf"), p,
       width = 15, height = 5.5, device = cairo_pdf)

## Per-cell results (coordinates as computed, i.e. before the display flip)
emb <- Embeddings(all_ig, "umap.70")
write.csv(data.frame(cell = colnames(all_ig),
                     sample = as.character(all_ig@meta.data[[sample_col]]),
                     day = all_ig$Day, condition = as.character(all_ig$condition),
                     label = all_ig$label,
                     UMAP_1 = emb[, 1], UMAP_2 = emb[, 2]),
          file.path(results_dir, "cells_aggregoid_integrated.csv"), row.names = FALSE)

## Cells per condition, day and cell type
write.csv(as.data.frame(table(condition = all_ig$condition, day = all_ig$Day, label = all_ig$label)),
          file.path(tab_dir, "aggregoid_cells_per_condition.csv"), row.names = FALSE)

if (save_object) saveRDS(all_ig, file.path(results_dir, "aggregoid_integrated.rds"))
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo_05.txt"))
cat("Saved", file.path(fig_dir, "Figure3_UMAPs_by_condition.pdf"), "\n")
