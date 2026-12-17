# =============================================================================
# 04_supplementary_mapping.R
# Supplementary figures and tables for the reference mapping.
#
#   a. Gate validation in the reference: for each gated cell type, the fraction
#      of genuine cells and of look-alike cells passing its gate
#   b. Composition of every query after gating (transferred labels), next to the
#      reference composition; unassigned cells shown separately
#   c. All queries (aggregoids 96 h and 120 h, Hamazaki conventional 96 h,
#      RA 96 h, RA 120 h) projected onto the reference UMAP
#
# Inputs : results/cells_reference.csv, results/cells_queries.csv,
#          results/tables/gate_reference_validation.csv
# Outputs: results/figures/Supp_*.pdf, results/tables/composition_*.csv
# Run from the repository root:  Rscript R/04_supplementary_mapping.R
# =============================================================================

source("R/00_config.R")
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggrepel)
})

fig_dir <- file.path(results_dir, "figures"); tab_dir <- file.path(results_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

ref <- read.csv(file.path(results_dir, "cells_reference.csv"), stringsAsFactors = FALSE)
q   <- read.csv(file.path(results_dir, "cells_queries.csv"),   stringsAsFactors = FALSE)
q$query <- factor(q$query, levels = query_names)


## =============================================================================
## a. Gate validation
## =============================================================================
gv <- read.csv(file.path(tab_dir, "gate_reference_validation.csv"), stringsAsFactors = FALSE) %>%
  select(class, own_class_pass, lookalike_pass) %>%
  pivot_longer(-class, names_to = "cells", values_to = "pass") %>%
  mutate(cells = recode(cells, own_class_pass = "Cells of this type",
                               lookalike_pass = "Look-alike cells"),
         class = factor(class, levels = rev(unique(class))))

p_gate <- ggplot(gv, aes(100 * pass, class, fill = cells)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * pass)), position = position_dodge(width = 0.75),
            hjust = -0.15, size = 2.5) +
  scale_fill_manual(values = c("Cells of this type" = "#2F6F7F", "Look-alike cells" = "#C9BFB4"),
                    name = NULL) +
  scale_x_continuous(limits = c(0, 110), breaks = c(0, 25, 50, 75, 100)) +
  labs(x = "% of reference cells passing the gate", y = NULL) +
  theme_classic(base_size = 9) + theme(legend.position = "top")
ggsave(file.path(fig_dir, "Supp_gate_validation.pdf"), p_gate, width = 5, height = 3.2, device = cairo_pdf)


## =============================================================================
## b. Composition after gating (transferred labels)
## =============================================================================
## Cell types: % of assigned cells. Unassigned: % of all cells in that query.
lv <- c(sort(unique(c(ref$label, "Gut endoderm"))), "Unassigned")

comp <- bind_rows(
  data.frame(source = "CS10 reference", label = ref$label),
  data.frame(source = as.character(q$query), label = q$display)
) %>%
  dplyr::count(source, label) %>%
  complete(source, label = lv, fill = list(n = 0)) %>%
  group_by(source) %>%
  mutate(pct = ifelse(label == "Unassigned", 100 * n / sum(n),
                      100 * n / sum(n[label != "Unassigned"]))) %>%
  ungroup() %>%
  mutate(source = factor(source, levels = c("CS10 reference", query_names)))
write.csv(mutate(comp, pct = round(pct, 2)), file.path(tab_dir, "composition_gated.csv"), row.names = FALSE)

## Raw MapQuery composition (before gating), for comparison
comp_raw <- q %>% dplyr::count(query, predicted) %>% group_by(query) %>%
  mutate(pct = round(100 * n / sum(n), 2)) %>% ungroup()
write.csv(comp_raw, file.path(tab_dir, "composition_raw_mapquery.csv"), row.names = FALSE)

comp_plot <- comp %>% mutate(label = factor(label, levels = rev(lv)))
levels(comp_plot$label)[levels(comp_plot$label) == "Unassigned"] <- "Unassigned (% of all cells)"

p_heat <- ggplot(comp_plot, aes(source, label, fill = pct)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(pct > 0, round(pct, 1), "")), size = 2.5) +
  geom_hline(yintercept = 1.5, linewidth = 0.4) +
  scale_fill_gradient(low = "white", high = "#B2182B", name = "%") +
  labs(x = NULL, y = NULL, caption = "Cell types: % of assigned cells. Unassigned: % of all cells.") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(fig_dir, "Supp_composition_gated.pdf"), p_heat, width = 7, height = 10, device = cairo_pdf)


## =============================================================================
## c. All queries projected onto the reference UMAP
## =============================================================================
pal <- c(complete_palette(c(ref$label, q$display)), setNames(bg_col, bg_label))
lv_shown <- c(sort(setdiff(names(pal), c("Unassigned", bg_label))), "Unassigned", bg_label)
scale_ref <- scale_colour_manual(values = pal, limits = lv_shown, labels = legend_text(lv_shown),
                                 name = NULL, drop = FALSE)

label_layer <- function(df, min_cells = 10, size = 2.3) {
  cents <- df %>% filter(label != "Unassigned") %>% group_by(label) %>% filter(n() >= min_cells) %>%
    summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
  geom_text_repel(data = cents, aes(UMAP_1, UMAP_2, label = label), inherit.aes = FALSE,
                  size = size, max.overlaps = Inf, min.segment.length = 0, segment.size = 0.2,
                  bg.color = "white", bg.r = 0.15)
}

ref_df <- data.frame(UMAP_1 = ref$UMAP_1, UMAP_2 = ref$UMAP_2, label = ref$label)
p_ref  <- ggplot(ref_df, aes(UMAP_1, UMAP_2, colour = label)) +
  geom_point(size = 0.3, show.legend = TRUE) + label_layer(ref_df) +
  scale_ref + coord_equal() + theme_void(base_size = 8) + ggtitle("CS10 reference") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

plot_query <- function(nm) {
  qdf <- q %>% filter(query == nm) %>%
    transmute(UMAP_1 = refUMAP_1, UMAP_2 = refUMAP_2, label = display)
  qdf <- qdf[order(qdf$label != "Unassigned"), ]
  ggplot() +
    geom_point(data = ref_df, aes(UMAP_1, UMAP_2), colour = bg_col, size = 0.3) +   # reference cells behind
    geom_point(data = qdf, aes(UMAP_1, UMAP_2, colour = label), size = 0.4, show.legend = TRUE) +
    label_layer(qdf) + scale_ref + coord_equal() + theme_void(base_size = 8) +
    ggtitle(nm) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

p_proj <- wrap_plots(c(list(p_ref), lapply(query_names, plot_query)), ncol = 3) +
  plot_layout(guides = "collect") &
  guides(colour = guide_legend(override.aes = list(size = 2.5), ncol = 1)) &
  theme(legend.text = element_text(size = 7), legend.key.size = unit(8, "pt"))
ggsave(file.path(fig_dir, "Supp_projections_all_queries.pdf"), p_proj, width = 15, height = 10,
       device = cairo_pdf)

cat("Saved supplementary figures to", fig_dir, "\n")
