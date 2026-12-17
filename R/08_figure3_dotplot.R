# =============================================================================
# 08_figure3_dotplot.R
# Figure 3A: marker-gene dot plot for the aggregoid cell types (all days and
# conditions pooled).
#
# Each dot shows one gene in one cell type:
#   size   = % of cells of that type in which the gene is detected
#   colour = average expression, scaled across cell types (z-score per gene;
#            plasma scale, values clipped to -2.5 .. 2.5 as in Seurat::DotPlot)
# Cell types run along the bottom; genes are listed on the right and grouped
# into coloured blocks on the left, one block per lineage.
#
# Uses the same cells and labels as the other Figure 3 panels (artefact,
# ectoderm and notochord cells removed; anterior LPM shown as lateral plate
# mesoderm).
#
# Inputs : results/aggregoid_integrated.rds (written by 05), or an object called
#          `all_ig` already loaded in the R session
# Output : results/figures/Figure3_dotplot.pdf
# Run from the repository root:  Rscript R/08_figure3_dotplot.R
# =============================================================================

source("R/00_config.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2); library(patchwork) })

fig_dir <- file.path(results_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

## ---- Options -----------------------------------------------------------------
## Cell types, left to right, and the short names printed under the plot
ct_short <- c("Hindgut"                = "Hindgut",
              "Gut endoderm"           = "Gut endo",
              "Midgut"                 = "Midgut",
              "Neural crest"           = "NC",
              "NMP"                    = "NMP",
              "PSM"                    = "PSM",
              "Determination front"    = "Det. front",
              "Paraxial mesoderm"      = "Paraxial Mes",
              "Somitic mesoderm"       = "SM",
              "Sclerotome"             = "Sclerotome",
              "Endothelium"            = "Endothelium",
              "Lateral plate mesoderm" = "LPM",
              "Pharyngeal mesoderm"    = "PM",
              "Intermediate mesoderm"  = "IM")

## Marker genes, top to bottom, grouped into blocks (block name = label on the left)
marker_blocks <- list(
  "Gut endoderm"     = c("SOX17", "FOXA1", "CDH1", "EPCAM", "VEGFA", "APELA", "NPNT", "IGFBP6", "IHH"),
  "Neural crest"     = c("SOX10", "TFAP2A", "PAX3", "FABP7"),
  "NMP"              = c("TBXT", "NKX1-2", "WNT8A", "SOX2", "SPON1"),
  "PSM"              = c("MSGN1", "TBX6", "DLL1", "DLL3"),
  "DF"               = c("MESP2", "RIPPLY2", "LFNG"),
  "Paraxial"         = c("RIPPLY1", "PCDH8", "IL18", "FLRT2"),
  "Somitic"          = c("MEOX1", "MEOX2", "FMOD", "EBF3"),
  "Sclerotome"       = c("PAX1", "PAX9", "SOX9", "TWIST1"),
  "Endothelial"      = c("CD34", "TAL1", "FLT4", "CDH5", "KDR"),
  "LPM"              = c("PRRX1", "HAND1", "BMP4", "HTRA1", "LIX1"),
  "Pharyngeal mes"   = c("IRX3", "TBX1", "IRX5", "BGN", "EDNRA"),
  "Intermediate mes" = c("OSR1", "PAX8", "ITGA8", "GATA3", "FMN1", "CDH6")
)

## Colour of each block = colour of the matching cell type in all other figures
block_celltype <- c("Gut endoderm" = "Gut endoderm", "Neural crest" = "Neural crest",
                    "NMP" = "NMP", "PSM" = "PSM", "DF" = "Determination front",
                    "Paraxial" = "Paraxial mesoderm", "Somitic" = "Somitic mesoderm",
                    "Sclerotome" = "Sclerotome", "Endothelial" = "Endothelium",
                    "LPM" = "Lateral plate mesoderm", "Pharyngeal mes" = "Pharyngeal mesoderm",
                    "Intermediate mes" = "Intermediate mesoderm")

min_pct    <- 0      # hide dots for genes detected in fewer than this % of cells (0 = show all)
dot_max    <- 6      # size of the largest dot
fig_width  <- 4.3    # inches
fig_height <- 10


## ---- Data ---------------------------------------------------------------------
## Use the integrated object from the current R session if there is one;
## otherwise read the object saved by 05_figure3_aggregoid_integration.R.
if (!exists("all_ig", inherits = FALSE)) {   # an `all_ig` in the environment this script runs in
  f_obj <- file.path(results_dir, "aggregoid_integrated.rds")
  if (!file.exists(f_obj)) stop("Run R/05_figure3_aggregoid_integration.R first (", f_obj, " not found)")
  all_ig <- readRDS(f_obj)
}

## Cell-type labels: the cleaned `label` column written by 05 if present,
## otherwise the curated annotation; anterior LPM is merged as in Figure 3.
lab_col <- if ("label" %in% colnames(all_ig@meta.data)) "label" else "Anno_v2"
lab <- as.character(all_ig@meta.data[[lab_col]])
lab <- ifelse(lab %in% names(f3_merge_labels), unname(f3_merge_labels[lab]), lab)

ct_order <- names(ct_short)
absent_ct <- setdiff(ct_order, lab)
if (length(absent_ct)) message("Cell types not found in the data (left out): ", paste(absent_ct, collapse = ", "))
ct_order <- intersect(ct_order, lab)

## Genes not measured in the dataset are reported and left out
absent_g <- setdiff(unlist(marker_blocks), rownames(all_ig))
if (length(absent_g)) message("Genes not found in the data (left out): ", paste(absent_g, collapse = ", "))
marker_blocks <- lapply(marker_blocks, intersect, rownames(all_ig))
marker_blocks <- marker_blocks[lengths(marker_blocks) > 0]
genes <- unique(unlist(marker_blocks, use.names = FALSE))
n_g <- length(genes); n_ct <- length(ct_order)

## Average expression and % expressing per cell type, computed by Seurat's
## DotPlot on the log-normalised data
keep <- lab %in% ct_order
sub  <- all_ig[, keep]
Idents(sub) <- factor(lab[keep], levels = ct_order)
dp <- DotPlot(sub, features = genes, dot.min = min_pct / 100)$data
dp$x <- match(as.character(dp$id), ct_order)
dp$y <- n_g + 1 - match(as.character(dp$features.plot), genes)    # first gene at the top


## ---- Plot ---------------------------------------------------------------------
ylim <- c(0.4, n_g + 0.6)

p_dots <- ggplot(dp, aes(x, y)) +
  geom_point(aes(size = pct.exp, colour = avg.exp.scaled)) +
  scale_colour_viridis_c(option = "plasma", name = "AVG Exp",
                         guide = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
  scale_radius(range = c(0, dot_max), limits = c(0, 100), breaks = c(25, 50, 75, 100),
               name = "% Exp",
               guide = guide_legend(title.position = "top", title.hjust = 0.5,
                                    label.position = "top", nrow = 1)) +
  scale_x_continuous(breaks = seq_len(n_ct), labels = unname(ct_short[ct_order])) +
  scale_y_continuous(breaks = n_g:1, labels = genes, position = "right") +
  coord_cartesian(xlim = c(0.4, n_ct + 0.6), ylim = ylim, expand = FALSE) +
  theme_classic(base_size = 8) +
  theme(axis.title        = element_blank(),
        axis.text.x       = element_text(angle = 45, hjust = 1, colour = "black"),
        axis.text.y.right = element_text(face = "italic", colour = "black"),
        legend.position   = "top",
        legend.box        = "horizontal",
        legend.key.width  = unit(12, "pt"),     # colour bar length = 5 x this width
        legend.key.height = unit(8, "pt"))

## Coloured lineage blocks on the left, aligned with the gene rows
blocks <- data.frame(block = names(marker_blocks), n = lengths(marker_blocks)) %>%
  mutate(ymax = n_g + 0.5 - cumsum(c(0, head(n, -1))), ymin = ymax - n, ymid = (ymin + ymax) / 2)
block_fill <- setNames(unname(base_palette[block_celltype[blocks$block]]), blocks$block)
block_fill[is.na(block_fill)] <- "grey80"
txt_col <- ifelse(colSums(grDevices::col2rgb(block_fill) * c(0.299, 0.587, 0.114)) < 140,
                  "white", "black")                                   # readable on each fill
blocks$txt <- txt_col[blocks$block]

p_blocks <- ggplot(blocks) +
  geom_rect(aes(xmin = 0, xmax = 1, ymin = ymin + 0.08, ymax = ymax - 0.08, fill = block)) +
  geom_text(aes(x = 0.5, y = ymid, label = block, colour = txt), angle = 90, size = 2.2) +
  scale_fill_manual(values = block_fill, guide = "none") +
  scale_colour_identity() +
  coord_cartesian(xlim = c(0, 1), ylim = ylim, expand = FALSE) +
  theme_void()

fig <- p_blocks + p_dots + plot_layout(widths = c(0.06, 1))
ggsave(file.path(fig_dir, "Figure3_dotplot.pdf"), fig,
       width = fig_width, height = fig_height, device = cairo_pdf)
cat("Saved", file.path(fig_dir, "Figure3_dotplot.pdf"), "\n")
