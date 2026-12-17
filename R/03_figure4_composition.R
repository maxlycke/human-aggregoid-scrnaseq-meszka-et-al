# =============================================================================
# 03_figure4_composition.R
# Figure 4 bar charts: cell-type proportions across gastruloid and aggregoid
# systems, one small panel per cell type.
#
# Proportions use each dataset's own harmonised annotation (`own_annotation`),
# not the transferred labels. Each cell type gets its own panel and y-axis, so
# the same cell type can be compared directly across all systems, including
# rare populations. Values above the bars are % of cells (number of cells).
#
# Systems: Hamazaki et al. conventional 96 h, RA 96 h, RA 120 h; aggregoids
#          double / triple inner / triple edge at 96 h and 120 h.
# Inputs : results/cells_queries.csv
# Outputs: results/figures/Figure4_composition.pdf
#          results/tables/composition_by_system.csv
# Run from the repository root:  Rscript R/03_figure4_composition.R
# =============================================================================

source("R/00_config.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })

fig_dir <- file.path(results_dir, "figures"); tab_dir <- file.path(results_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

## ---- Options -----------------------------------------------------------------
## Labels merged before computing percentages: a synonym, and anterior LPM shown
## as part of lateral plate mesoderm (as in Figure 3)
relabel     <- c("Intermediate mesoderm (early)" = "Intermediate mesoderm",
                 f3_merge_labels)                 # Anterior LPM -> Lateral plate mesoderm
drop_labels <- c("Artifact")                    # excluded before computing percentages
min_pct     <- 1                                # show cell types reaching >= 1% in any system ...
always_show <- c("Endothelium", "Cardiomyocyte", "Pharyngeal mesoderm")   # ... plus these
free_y      <- TRUE                             # y-axis scaled separately for each cell type
label_n     <- TRUE                             # print cell numbers under the percentages

## Lineage of each label: sets the order of the panels
lineage_of <- c(
  "Foregut" = "Endoderm", "Midgut" = "Endoderm", "Hindgut" = "Endoderm", "Gut endoderm" = "Endoderm",
  "NMP" = "NMP", "NMP Neural" = "NMP", "NMP Paraxial" = "NMP",
  "PSM" = "Paraxial / somitic", "Determination front" = "Paraxial / somitic",
  "Paraxial mesoderm" = "Paraxial / somitic", "Somitic mesoderm" = "Paraxial / somitic",
  "Early Myotome" = "Paraxial / somitic", "Early Dermomyotome" = "Paraxial / somitic",
  "Sclerotome" = "Paraxial / somitic", "Early Sclerotome" = "Paraxial / somitic",
  "Intermediate mesoderm" = "Intermediate mesoderm",
  "Lateral plate mesoderm" = "Lateral plate", "Anterior LPM" = "Lateral plate",
  "Early LPM / Mesoderm" = "Lateral plate", "Trunk LPM" = "Lateral plate", "Posterior LPM" = "Lateral plate",
  "Pharyngeal mesoderm" = "Pharyngeal / head", "Cranial mesenchyme" = "Pharyngeal / head",
  "Cardiopharyngeal mesoderm" = "Pharyngeal / head",
  "Cardiogenic mesoderm" = "Cardiac", "Cardiomyocyte" = "Cardiac",
  "Endothelium" = "Endothelium",
  "Neural tube" = "Neural", "Neural progenitor" = "Neural", "Spinal cord" = "Neural", "Hindbrain" = "Neural",
  "Neural crest" = "Neural crest", "Notochord" = "Notochord",
  "Ectoderm" = "Ectoderm", "Placodal ectoderm" = "Ectoderm"
)
lin_order <- unique(lineage_of)

## Bar colours by system: Hamazaki in greys, aggregoids in colour
grp_cols <- c("Conventional" = "#9A9A9A", "RA" = "#5A5A5A",
              "Double" = "#1B9E77", "Inner" = "#D95F02", "Edge" = "#7570B3")
grp_labels <- c("Conventional" = "Conventional", "RA" = "RA", condition_titles)   # legend text


## ---- One row per cell, with its system ---------------------------------------
q <- read.csv(file.path(results_dir, "cells_queries.csv"), stringsAsFactors = FALSE)

lab <- q %>%
  filter(query %in% c("Aggregoids 96h", "Aggregoids 120h")) %>%
  mutate(group  = lab_condition_of(sample),
         system = paste(unname(condition_titles[group]), unname(lab_day_label[day])))
ham <- q %>%
  filter(batch %in% names(ham_system)) %>%
  mutate(group  = ifelse(grepl("^ra", batch), "RA", "Conventional"),
         system = unname(ham_system[batch]))
stopifnot(!anyNA(lab$group))

df <- bind_rows(ham, lab) %>%
  transmute(group, system,
            label = ifelse(own_annotation %in% names(relabel), relabel[own_annotation], own_annotation)) %>%
  filter(!is.na(label), !label %in% drop_labels)
df$label <- unname(df$label)

## Bar order: Hamazaki systems, then each aggregoid condition at 96 h and 120 h
lab_systems <- as.vector(t(outer(unname(condition_titles[condition_order]), unname(lab_day_label), paste)))
sys_order <- c(unname(ham_system), lab_systems)
sys_group <- setNames(c(ifelse(grepl("^RA", ham_system), "RA", "Conventional"),
                        rep(condition_order, each = length(lab_day_label))), sys_order)
stopifnot(all(unique(df$system) %in% sys_order))

unmapped <- setdiff(unique(df$label), names(lineage_of))
if (length(unmapped)) message("No lineage set for (placed last): ", paste(unmapped, collapse = ", "))
df$lineage <- ifelse(df$label %in% names(lineage_of), lineage_of[df$label], "Other")


## ---- Percentages per system --------------------------------------------------
comp <- df %>% dplyr::count(system, label) %>%
  group_by(system) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()

keep_types <- comp %>% group_by(label) %>% summarise(mx = max(pct)) %>%
  filter(mx >= min_pct | label %in% always_show) %>% pull(label)
type_levels <- distinct(df, label, lineage) %>%
  filter(label %in% keep_types) %>%
  mutate(lin = factor(lineage, levels = c(lin_order, "Other")),
         pos = match(label, names(lineage_of))) %>%
  arrange(lin, pos, label) %>% pull(label) %>% unique()

d <- comp %>%
  filter(label %in% keep_types) %>%
  complete(system = sys_order, label = keep_types, fill = list(n = 0, pct = 0)) %>%
  mutate(group  = factor(sys_group[system], levels = names(grp_cols)),
         system = factor(system, levels = sys_order),
         label  = factor(label, levels = type_levels))

write.csv(arrange(d, label, system) %>% mutate(pct = round(pct, 2)),
          file.path(tab_dir, "composition_by_system.csv"), row.names = FALSE)

sys_totals <- df %>% dplyr::count(system) %>% mutate(system = factor(system, levels = sys_order)) %>% arrange(system)
cat("Cells per system:\n"); print(as.data.frame(sys_totals))


## ---- Plot ---------------------------------------------------------------------
fmt_pct <- function(p) ifelse(p == 0, "", ifelse(p < 0.1, "<0.1", ifelse(p < 1, sprintf("%.1f", p), sprintf("%.0f", p))))
fmt_n   <- function(n) ifelse(n == 0, "", format(n, big.mark = ",", trim = TRUE))
d$bar_label <- if (label_n) ifelse(d$pct == 0, "", paste0(fmt_pct(d$pct), "\n(", fmt_n(d$n), ")")) else fmt_pct(d$pct)

p <- ggplot(d, aes(system, pct, fill = group)) +
  geom_col(width = 0.75) +                       # bars first, so the x-axis is set up as discrete
  geom_vline(xintercept = length(ham_system) + 0.5,   # dashed line: Hamazaki | aggregoids
             linetype = 2, linewidth = 0.3, colour = "grey60") +
  geom_text(aes(label = bar_label), vjust = -0.35, size = 1.9, lineheight = 0.85) +
  facet_wrap(~ label, ncol = 5, scales = if (free_y) "free_y" else "fixed") +
  scale_fill_manual(values = grp_cols, labels = grp_labels, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = NULL, y = "% of cells",
       caption = if (free_y) "y-axis scaled separately for each cell type" else NULL) +
  theme_bw(base_size = 8) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        strip.background   = element_rect(fill = "grey95", colour = NA),
        strip.text         = element_text(face = "bold"),
        axis.text.x        = element_text(angle = 60, hjust = 1, size = 6),
        legend.position    = "top")

ggsave(file.path(fig_dir, "Figure4_composition.pdf"), p,
       width = 9, height = 1.55 * ceiling(length(type_levels) / 5) + 1, device = cairo_pdf)
cat("Saved", file.path(fig_dir, "Figure4_composition.pdf"), "\n")
