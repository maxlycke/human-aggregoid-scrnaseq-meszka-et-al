# =============================================================================
# 06_figure3_composition.R
# Figure 3: cell-type composition of the aggregoids from day 2 to day 5, one
# alluvial plot per condition (double, triple inner, triple edge).
#
# Each bar shows the proportion of each cell type among all cells of that
# condition on that day. The bands between bars connect the same cell type on
# consecutive days to make changes in proportion easy to follow. The days are
# independent samples, so the bands show changes in composition, not the
# lineage of individual cells.
#
# Uses the same cells and labels as the Figure 3 UMAPs (artefact, ectoderm and
# notochord cells removed; anterior LPM shown as lateral plate mesoderm).
#
# Inputs : results/cells_aggregoid_integrated.csv (written by 05_figure3_aggregoid_integration.R)
# Outputs: results/figures/Figure3_composition_alluvial.pdf
#          results/tables/figure3_composition_by_day.csv
# Run from the repository root:  Rscript R/06_figure3_composition.R
# =============================================================================

source("R/00_config.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(ggalluvial) })

fig_dir <- file.path(results_dir, "figures"); tab_dir <- file.path(results_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

## ---- Options -----------------------------------------------------------------
## Stacking order of cell types, top to bottom. Any cell type not listed here
## is added at the bottom (and reported).
stack_order <- c("Gut endoderm", "Midgut", "Hindgut",
                 "NMP", "Neural crest",
                 "PSM", "Determination front", "Paraxial mesoderm",
                 "Somitic mesoderm", "Sclerotome",
                 "Endothelium", "Lateral plate mesoderm",
                 "Pharyngeal mesoderm", "Intermediate mesoderm")

bar_width   <- 0.4      # width of the bars (strata)
flow_alpha  <- 0.7      # transparency of the bands between bars
show_legend <- TRUE


## ---- Composition per condition and day ---------------------------------------
f_in <- file.path(results_dir, "cells_aggregoid_integrated.csv")
if (!file.exists(f_in)) stop("Run R/05_figure3_aggregoid_integration.R first (", f_in, " not found)")
cells <- read.csv(f_in, stringsAsFactors = FALSE)

missing <- setdiff(unique(cells$label), stack_order)
if (length(missing)) message("Not in stack_order (placed at the bottom): ", paste(missing, collapse = ", "))
lv <- c(intersect(stack_order, cells$label), sort(missing))

## Day labels for the x-axis: "Day_2" -> "Day2"
day_levels <- sort(unique(cells$day))

comp <- cells %>%
  dplyr::count(condition, day, label) %>%
  complete(condition, day, label, fill = list(n = 0)) %>%   # absent cell types count as 0
  group_by(condition, day) %>%
  mutate(frac = n / sum(n)) %>%                              # proportion within condition and day
  ungroup() %>%
  mutate(condition = factor(condition, levels = condition_order),
         day       = factor(day, levels = day_levels, labels = sub("_", "", day_levels)),
         label     = factor(label, levels = lv))

write.csv(comp %>% mutate(pct = round(100 * frac, 2)) %>% select(-frac) %>%
            arrange(condition, day, label),
          file.path(tab_dir, "figure3_composition_by_day.csv"), row.names = FALSE)

## Cells per condition and day (bars are normalised to 100%)
print(comp %>% group_by(condition, day) %>% summarise(cells = sum(n), .groups = "drop") %>%
        pivot_wider(names_from = day, values_from = cells))


## ---- Plot ---------------------------------------------------------------------
## geom_alluvium draws the bands for each cell type across days; geom_stratum
## draws the stacked bars. Cell types are stacked in the order of `stack_order`
## (first level at the top).
pal <- complete_palette(lv)[lv]

p <- ggplot(comp, aes(x = day, y = frac, stratum = label, alluvium = label, fill = label)) +
  geom_alluvium(alpha = flow_alpha, width = bar_width) +
  geom_stratum(width = bar_width, colour = "grey20", linewidth = 0.25) +
  facet_wrap(~ condition, nrow = 1, labeller = as_labeller(condition_titles)) +
  scale_fill_manual(values = pal, breaks = lv, name = NULL) +
  scale_y_continuous(labels = scales::label_percent(), breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0.01, 0.02))) +
  scale_x_discrete(expand = expansion(add = 0.35)) +
  labs(x = NULL, y = "Cells") +
  theme_minimal(base_size = 11) +
  theme(panel.grid       = element_blank(),
        strip.background = element_blank(),
        strip.text       = element_text(size = 12),
        axis.line        = element_line(colour = "grey40", linewidth = 0.4),
        axis.ticks       = element_line(colour = "grey40", linewidth = 0.4),
        axis.text        = element_text(colour = "black"),
        panel.spacing    = unit(0.6, "lines"),
        legend.position  = if (show_legend) "right" else "none",
        legend.key.size  = unit(10, "pt"))

ggsave(file.path(fig_dir, "Figure3_composition_alluvial.pdf"), p,
       width = if (show_legend) 11 else 9, height = 3.8, device = cairo_pdf)
cat("Saved", file.path(fig_dir, "Figure3_composition_alluvial.pdf"), "\n")
