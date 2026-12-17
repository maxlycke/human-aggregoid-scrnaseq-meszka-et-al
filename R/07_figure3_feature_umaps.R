# =============================================================================
# 07_figure3_feature_umaps.R
# Figure 3: expression of selected marker genes on the integrated aggregoid
# UMAP (from 05_figure3_aggregoid_integration.R). One column per gene, one row
# per condition (double, triple inner, triple edge; all days pooled).
#
# Each point is one cell, coloured by its log-normalised expression of the gene
# (plasma scale). Cells that do not express the gene are drawn in dark grey
# underneath, and expressing cells are drawn in order of increasing expression,
# so the highest-expressing cells are on top. Each gene has one colour scale,
# shared by its three condition panels, so the conditions can be compared
# directly.
#
# Inputs : results/aggregoid_integrated.rds (written by 05), or an object called
#          `all_ig` already loaded in the R session
# Output : results/figures/Figure3_feature_UMAPs.pdf
# Run from the repository root:  Rscript R/07_figure3_feature_umaps.R
# =============================================================================

source("R/00_config.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2); library(patchwork) })

fig_dir <- file.path(results_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

## ---- Options -----------------------------------------------------------------
genes_f3  <- c("FOXA1", "HOXC10", "SOX10", "TBXT", "NKX1-2", "TBX6",
               "MESP2", "MEOX1", "HAND1", "PAX8", "TBX1")
reduction <- "umap.70"     # integrated UMAP computed in 05
flip_x    <- f3_flip_x     # mirror the x-axis? set in 00_config.R, shared with the 05 UMAPs
zero_col  <- "grey25"      # colour of cells with no detected expression
pt_size   <- 0.2
max_q     <- 1             # top of each colour scale: 1 = highest value; e.g. 0.99 caps
                           # it at the 99th percentile of expressing cells, so a few
                           # extreme cells do not compress the range for the rest
rasterise <- FALSE         # TRUE: points as a 600 dpi image inside the PDF (much smaller
                           # file; text and colour bars stay vector). Needs ggrastr.
fig_width  <- 1.7 * length(genes_f3)   # inches
fig_height <- 6.5


## ---- Data ---------------------------------------------------------------------
## Use the integrated object from the current R session if there is one;
## otherwise read the object saved by 05_figure3_aggregoid_integration.R.
if (!exists("all_ig", inherits = FALSE)) {   # an `all_ig` in the environment this script runs in
  f_obj <- file.path(results_dir, "aggregoid_integrated.rds")
  if (!file.exists(f_obj)) stop("Run R/05_figure3_aggregoid_integration.R first (", f_obj, " not found)")
  all_ig <- readRDS(f_obj)
}
stopifnot(reduction %in% Reductions(all_ig))

## Condition of each cell from its sample code, pooled across days
sample_col <- if ("sample_id" %in% colnames(all_ig@meta.data)) "sample_id" else "orig.ident"
cond <- lab_condition_of(all_ig@meta.data[[sample_col]])
stopifnot(!anyNA(cond))

## Genes not measured in the dataset are reported and left out
absent   <- setdiff(genes_f3, rownames(all_ig))
if (length(absent)) message("Not found in the data (left out): ", paste(absent, collapse = ", "))
genes_ok <- intersect(genes_f3, rownames(all_ig))

## UMAP coordinates and log-normalised expression ("data" layer) per cell
emb  <- Embeddings(all_ig, reduction)[, 1:2]
expr <- FetchData(all_ig, vars = genes_ok, layer = "data")
base <- data.frame(UMAP_1 = if (flip_x) -emb[, 1] else emb[, 1], UMAP_2 = emb[, 2],
                   panel  = factor(unname(condition_titles[cond]),
                                   levels = unname(condition_titles[condition_order])))
xr <- range(base$UMAP_1); yr <- range(base$UMAP_2)    # same extent in every panel


## ---- Plot ---------------------------------------------------------------------
pts <- if (rasterise && requireNamespace("ggrastr", quietly = TRUE))
  function(...) ggrastr::geom_point_rast(..., raster.dpi = 600) else geom_point

## One column (three condition panels) for one gene
gene_column <- function(g, first) {
  d <- cbind(base, value = expr[[g]])
  top <- unname(quantile(d$value[d$value > 0], max_q))    # among expressing cells
  if (is.na(top) || top <= 0) top <- 1                     # gene not detected at all
  d$value <- pmin(d$value, top)
  zero <- d[d$value <= 0, ]
  expd <- d[d$value > 0, ]; expd <- expd[order(expd$value), ]   # highest on top

  ggplot() +
    pts(data = zero, aes(UMAP_1, UMAP_2), colour = zero_col, size = pt_size) +
    pts(data = expd, aes(UMAP_1, UMAP_2, colour = value), size = pt_size) +
    facet_grid(rows = vars(panel), switch = "y") +
    scale_colour_viridis_c(option = "plasma", limits = c(0, top), breaks = c(0, top),
                           labels = sprintf("%.1f", c(0, top)), name = NULL) +
    coord_fixed(xlim = xr, ylim = yr, expand = TRUE) +
    ggtitle(g) +
    theme_void(base_size = 10) +
    theme(plot.title      = element_text(face = "italic", hjust = 0.5, margin = margin(b = 4)),
          strip.text.y.left = if (first) element_text(angle = 90, margin = margin(r = 4))
                              else element_blank(),
          panel.spacing   = unit(4, "pt"),
          legend.position = "bottom",
          legend.key.width  = unit(14, "pt"),   # colour bar length = 5 x this width
          legend.key.height = unit(5, "pt"),
          legend.text     = element_text(size = 7, colour = "grey30"))
}

plots <- lapply(seq_along(genes_ok), function(i) gene_column(genes_ok[i], first = i == 1))
fig   <- wrap_plots(plots, nrow = 1)

ggsave(file.path(fig_dir, "Figure3_feature_UMAPs.pdf"), fig,
       width = fig_width, height = fig_height, device = cairo_pdf, limitsize = FALSE)
cat("Saved", file.path(fig_dir, "Figure3_feature_UMAPs.pdf"), "\n")
