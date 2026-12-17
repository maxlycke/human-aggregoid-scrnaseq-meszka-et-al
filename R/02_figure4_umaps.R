# =============================================================================
# 02_figure4_umaps.R
# Figure 4 projection panels: query cells drawn in the CS10 reference UMAP.
#
#   Row 1: CS10 reference | Hamazaki conventional 96 h | Hamazaki RA 96 h & 120 h
#   Row 2: Double 120 h   | Triple - Inner 120 h       | Triple - Edge 120 h
#
# Query cells are coloured by their gated transferred label (01_reference_mapping.R);
# unassigned cells are grey. Gut regions in query panels come from each dataset's
# own annotation (see `display` in cells_queries.csv).
#
# Inputs : results/cells_reference.csv, results/cells_queries.csv
# Output : results/figures/Figure4_UMAPs.pdf
# Run from the repository root:  Rscript R/02_figure4_umaps.R
# =============================================================================

source("R/00_config.R")
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork); library(ggrepel) })

fig_dir <- file.path(results_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

## ---- Options -----------------------------------------------------------------
ra_panel      <- "both"     # "both": RA 96 h and 120 h in one panel; "120h": RA 120 h only
colour_by_d5  <- "gated"    # "gated": transferred labels; "own": aggregoid annotation
label_min     <- 10         # label a cell type on a panel if it has >= this many cells
rasterise     <- FALSE      # TRUE: rasterise points only (smaller PDF; needs ggrastr)

titles <- c(ref    = "Reference (Zeng et al.)",
            conv   = "Hamazaki conventional 96h",
            ra     = if (ra_panel == "both") "Hamazaki RA-treated 96h & 120h" else "Hamazaki RA-treated 120h",
            condition_titles)                 # Double / Triple - Inner / Triple - Edge (00_config.R)

pts <- if (rasterise && requireNamespace("ggrastr", quietly = TRUE))
  function(...) ggrastr::geom_point_rast(..., raster.dpi = 600) else geom_point


## ---- Data ---------------------------------------------------------------------
ref <- read.csv(file.path(results_dir, "cells_reference.csv"), stringsAsFactors = FALSE)
q   <- read.csv(file.path(results_dir, "cells_queries.csv"),   stringsAsFactors = FALSE)

ref_d <- data.frame(UMAP_1 = ref$UMAP_1, UMAP_2 = ref$UMAP_2, label = ref$label)

query_panel <- function(rows, own = FALSE)
  data.frame(UMAP_1 = rows$refUMAP_1, UMAP_2 = rows$refUMAP_2,
             label  = if (own) rows$own_annotation else rows$display) %>%
  filter(label != "Artifact")

ra_queries <- if (ra_panel == "both") c("Hamazaki RA 96h", "Hamazaki RA 120h") else "Hamazaki RA 120h"
panels <- list(
  ref  = ref_d,
  conv = query_panel(filter(q, query == "Hamazaki conventional 96h")),
  ra   = query_panel(filter(q, query %in% ra_queries))
)

## Aggregoids at 120 h, split by condition (from the sample code)
q120 <- filter(q, query == "Aggregoids 120h") %>% mutate(condition = lab_condition_of(sample))
stopifnot(all(condition_order %in% q120$condition))
for (cn in condition_order)
  panels[[cn]] <- query_panel(filter(q120, condition == cn), own = colour_by_d5 == "own")

print(sapply(panels, nrow))                                          # cells per panel


## ---- Colours and legend order --------------------------------------------------
all_labels <- unique(unlist(lapply(panels, `[[`, "label")))
pal_fig    <- c(complete_palette(all_labels), setNames(bg_col, bg_label))
shown      <- setdiff(all_labels, "Unassigned")
legend_levels <- c(intersect(names(preferred_colors), shown),
                   intersect(names(family_colors), shown),
                   sort(setdiff(shown, c(names(preferred_colors), names(family_colors)))),
                   if ("Unassigned" %in% all_labels) "Unassigned",
                   bg_label)    # legend entry for the grey background (colour bg_col)

## Report colour pairs that are hard to tell apart (CIE Lab distance < 15)
labc <- grDevices::convertColor(t(grDevices::col2rgb(pal_fig[legend_levels])) / 255,
                                from = "sRGB", to = "Lab")
dE <- as.matrix(dist(labc)); dimnames(dE) <- list(legend_levels, legend_levels)
cl <- which(dE < 15 & upper.tri(dE), arr.ind = TRUE)
if (nrow(cl)) {
  message("Similar colours among the labels shown:")
  print(data.frame(a = rownames(dE)[cl[, 1]], b = colnames(dE)[cl[, 2]], dE = round(dE[cl], 1)))
}


## ---- Plot ---------------------------------------------------------------------
plot_panel <- function(d, title, background = TRUE) {
  d <- d[order(d$label != "Unassigned"), ]                         # unassigned drawn first
  cents <- d %>% filter(label != "Unassigned") %>% group_by(label) %>%
    filter(n() >= label_min) %>%
    summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
  ggplot() +
    { if (background) pts(data = ref_d, aes(UMAP_1, UMAP_2), colour = bg_col, size = 0.2) } +
    pts(data = d, aes(UMAP_1, UMAP_2, colour = label), size = 0.3, show.legend = TRUE) +
    geom_text_repel(data = cents, aes(UMAP_1, UMAP_2, label = label), size = 2.3,
                    max.overlaps = Inf, min.segment.length = 0, segment.size = 0.2,
                    bg.color = "white", bg.r = 0.15) +
    scale_colour_manual(values = pal_fig, limits = legend_levels, labels = legend_text(legend_levels),
                        drop = FALSE, name = NULL) +
    coord_equal() +
    ggtitle(title) +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(hjust = 0.5, size = 10, face = "bold", margin = margin(b = 4)))
}

plots <- lapply(names(panels), function(nm)
  plot_panel(panels[[nm]], titles[[nm]], background = nm != "ref"))

fig <- wrap_plots(plots, ncol = 3) +
  plot_layout(guides = "collect") &
  guides(colour = guide_legend(override.aes = list(size = 2.5), ncol = 1)) &
  theme(legend.text = element_text(size = 7), legend.key.size = unit(8, "pt"))

ggsave(file.path(fig_dir, "Figure4_UMAPs.pdf"), fig, width = 14, height = 9, device = cairo_pdf)
cat("Saved", file.path(fig_dir, "Figure4_UMAPs.pdf"), "\n")
