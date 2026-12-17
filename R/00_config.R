# =============================================================================
# 00_config.R
# Shared settings for all analysis scripts in this repository.
#
# Every script starts with source("R/00_config.R"), so run the scripts from the
# repository root. Edit the input paths below to point to your local copies of
# the data (see README.md for sources). All other values are the parameters used
# for the published analysis; changing them changes the results.
# =============================================================================


## ---- Input and output locations ---------------------------------------------
data_dir    <- "data"
results_dir <- "results"

paths <- list(
  ## CS10 (PCW3) human embryo reference, Zeng et al. 2023 (GEO: GSE155121).
  ## Singlet count matrix (genes x cells) and per-cell metadata with the curated
  ## annotation in column `cell_type_2` (row names = cell barcodes).
  ref_counts = file.path(data_dir, "reference", "pcw3_singlet_counts.RDS"),
  ref_meta   = file.path(data_dir, "reference", "pcw3_metadata_curated.csv"),

  ## Aggregoids (this study), all timepoints. Count matrix and per-cell metadata
  ## with columns `Day` (Day_2 ... Day_5), `sample_id` or `orig.ident` (sample code, see below)
  ## and the curated annotation `Anno_v2` (falls back to `Anno`).
  lab_counts = file.path(data_dir, "aggregoids", "aggregoid_counts.RDS"),
  lab_meta   = file.path(data_dir, "aggregoids", "aggregoid_metadata_curated.csv"),

  ## Human gastruloids, Hamazaki et al. 2024 (GEO: GSE208369). Count matrix and
  ## per-cell metadata with columns `batch` (h96, ra96, ra120, ...) and the
  ## harmonised annotation `Anno_v2` (falls back to `Anno`).
  ham_counts = file.path(data_dir, "hamazaki", "hamazaki_counts.RDS"),
  ham_meta   = file.path(data_dir, "hamazaki", "hamazaki_metadata_curated.csv")
)

## Data kept elsewhere on your computer: create R/00_local_paths.R that sets
## `paths` to your own file locations. It is read here if it exists and is not
## tracked by git, so the shared settings above stay unchanged.
if (file.exists("R/00_local_paths.R")) source("R/00_local_paths.R")


## ---- Quality control ------------------------------------------------------------
ref_min_genes   <- 2500    # reference: keep cells with > 2,500 detected genes ...
ref_max_mt      <- 10      # ... and < 10% mitochondrial reads (10,444 cells remain)
query_min_genes <- 1500    # gastruloid datasets: keep cells with > 1,500 detected genes


## ---- Reference embedding ----------------------------------------------------------
ref_label  <- "cell_type_2"  # metadata column holding the curated reference labels
n_hvg      <- 3000           # variable genes (vst)
n_pcs      <- 70             # principal components computed
dims       <- 1:68           # PCs used for transfer anchors and for the UMAP model
umap_nn    <- 30             # UMAP n.neighbors   } Seurat defaults; stated explicitly
umap_md    <- 0.3            # UMAP min.dist      } because the query cells are
umap_seed  <- 42             # UMAP random seed   } projected onto this exact embedding


## ---- Label transfer (MapQuery) ------------------------------------------------------
k_weight   <- 50             # neighbours used to weight anchors in TransferData


## ---- Marker gating of transferred labels -------------------------------------------
min_score  <- 0.5            # predictions scoring below this are "Unassigned"
gate_q     <- 0.10           # gate threshold = 10th percentile of genuine reference cells
n_sig      <- 25             # genes per side of each contrast signature
sig_min_pct <- 0.25          # FindMarkers min.pct for signature genes
sig_min_lfc <- 0.5           # FindMarkers log2 fold-change threshold for signature genes

## Cell types whose transferred labels must be confirmed by markers, and the
## look-alike cell types each one is tested against.
gates <- list(
  "Forebrain"           = c("NMP Neural", "Neural crest", "Spinal cord"),
  "Midbrain"            = c("NMP Neural", "Neural crest", "Spinal cord"),
  "Hindbrain"           = c("NMP Neural", "Neural crest", "Spinal cord"),
  "Placodal ectoderm"   = c("Foregut", "Midgut", "Hindgut"),
  "Pharyngeal mesoderm" = c("Anterior LPM", "Trunk LPM"),
  "Cranial mesenchyme"  = c("Anterior LPM", "Trunk LPM")
)

## Lineages that the reference splits into several closely related classes.
## A low-confidence prediction is kept if the summed score across its lineage
## reaches min_score (the uncertainty is then only between related subtypes).
lineages <- list(
  Somite     = c("Somitic mesoderm", "Early Dermomyotome", "Early Sclerotome", "Paraxial mesoderm"),
  Presomitic = c("PSM", "Determination front"),
  NMP        = c("NMP Neural", "NMP Paraxial"),
  LPM        = c("Anterior LPM", "Trunk LPM", "Posterior LPM"),
  Gut        = c("Foregut", "Midgut", "Hindgut"),
  Cardiac    = c("Cardiogenic mesoderm", "Cardiomyocyte")
)

## Pan-endoderm genes used to recognise gut endoderm (the reference has ~50 gut cells)
endo_genes <- c("SOX17", "FOXA2", "FOXA1")


## ---- Label spelling ---------------------------------------------------------------------
## Label spelling is standardised on loading ("Spinal chord" in older versions of the
## curated metadata); this has no effect when the labels are already correct.
label_fixes <- c("Spinal chord" = "Spinal cord")
fix_labels  <- function(x) {
  x <- as.character(x); h <- x %in% names(label_fixes); x[h] <- label_fixes[x[h]]; x
}


## ---- Sample design ------------------------------------------------------------------------
## Aggregoid sample codes (sample_id or orig.ident) are "<day>_<number of lineages>_<variant>":
##   <day>_2_1 = double aggregoid, <day>_3_1 = triple aggregoid inner phenotype,
##   <day>_3_2 = triple aggregoid edge phenotype.    Day_4 = 96 h, Day_5 = 120 h.
condition_order  <- c("Double", "Inner", "Edge")
## Condition names shown in all figures (panel titles, axis labels, legends)
condition_titles <- c(Double = "Double", Inner = "Triple - Inner", Edge = "Triple - Edge")
## Mirror the x-axis of the Figure 3 UMAPs (05 and 07)? Display only; the
## UMAP coordinates themselves are not changed.
f3_flip_x <- FALSE
## Figure 3 cell set: these labels are removed before integration, and anterior
## LPM is shown as part of lateral plate mesoderm (also in the Figure 4 bar charts)
f3_remove_labels <- c("Artifact", "Ectoderm", "Notochord")
f3_merge_labels  <- c("Anterior LPM" = "Lateral plate mesoderm")
lab_condition_of <- function(orig_ident) {
  code <- sub("^[0-9]+_", "", as.character(orig_ident))
  unname(c("2_1" = "Double", "3_1" = "Inner", "3_2" = "Edge")[code])
}
lab_day_label <- c(Day_4 = "96h", Day_5 = "120h")

## Hamazaki et al. samples used for comparison (batch column)
ham_system <- c(h96 = "Conventional 96h", ra96 = "RA 96h", ra120 = "RA 120h")

## Query datasets mapped onto the reference (each mapped separately)
query_names <- c("Aggregoids 96h", "Aggregoids 120h",
                 "Hamazaki conventional 96h", "Hamazaki RA 96h", "Hamazaki RA 120h")


## ---- Colours -------------------------------------------------------------------------------
## One palette for all figures. Cell types present in the aggregoid annotation use
## fixed colours; reference sub-types use shades of the matching colour; the
## remaining reference-only types are grouped by family.
shade <- function(col, f) {               # f > 0 mixes towards white, f < 0 towards black
  v <- grDevices::col2rgb(col)[, 1] / 255
  v <- v + ((if (f > 0) 1 else 0) - v) * abs(f)
  grDevices::rgb(v[1], v[2], v[3])
}

preferred_colors <- c(
  "Pharyngeal mesoderm"    = "#3B444B",
  "Determination front"    = "#00A86B",
  "Ectoderm"               = "#DDA0DD",
  "Endothelium"            = "#FF8B90",
  "Early Myotome"          = "#FF00FF",
  "Gut endoderm"           = "#87CEEB",
  "Hindgut"                = "#DC143C",
  "Intermediate mesoderm"  = "#C2B280",
  "Lateral plate mesoderm" = "#A9A9A9",
  "Midgut"                 = "#006400",
  "Neural crest"           = "#FFB6C1",
  "NMP"                    = "#1F75FE",
  "Notochord"              = "#008080",
  "Paraxial mesoderm"      = "#4B0082",
  "PSM"                    = "#FFA500",
  "Sclerotome"             = "#B8860B",
  "Somitic mesoderm"       = "#DFFF00"
)
pc <- preferred_colors
family_colors <- c(
  "NMP Neural"         = pc[["NMP"]],
  "NMP Paraxial"       = shade(pc[["NMP"]], -0.45),
  "Trunk LPM"          = pc[["Lateral plate mesoderm"]],
  "Anterior LPM"       = "#7F8C99",
  "Posterior LPM"      = "#C9BFB4",
  "Early Sclerotome"   = pc[["Sclerotome"]],
  "Early Dermomyotome" = shade(pc[["Early Myotome"]], -0.35),
  "Placodal ectoderm"  = pc[["Ectoderm"]]
)
other_colors <- c(
  "Cardiogenic mesoderm"      = "#3A4FA3",
  "Cardiomyocyte"             = "#8E5BA0",
  "Cardiopharyngeal mesoderm" = "#B03A8C",
  "Cranial mesenchyme"        = "#20B2C8",
  "Spinal cord"               = "#9C8AC9",
  "Hindbrain"                 = "#2F6F7F",
  "Midbrain"                  = "#E75480",
  "Forebrain"                 = "#6B4226",
  "Neural tube"               = "#BFE3B4",
  "Neural progenitor"         = "#B5446E",
  "EMP Hemogenic progenitor"  = "#8B1A1A",
  "Erythroid"                 = "#6A2C70",
  "Myeloid progenitor"        = "#C878A0",
  "Primitive macrophage"      = "#D4A5C8",
  "Primitive megakaryocyte"   = "#9E4F75",
  "Extraembryonic mesoderm"   = "#2E4057",
  "Amnion"                    = "#8B4513",
  "Foregut"                   = "#6B8E23"
)
unassigned_col <- "#BDBDBD"
bg_col         <- "#F0F0F0"              # reference cells drawn behind query panels
## Legend text for the light-grey reference cells drawn behind each query panel,
## and for query cells left without a confident label
bg_label         <- "Embryo reference cells (background)"
unassigned_label <- paste0("Unassigned (prediction score < ", min_score, ")")
legend_text <- function(levels) ifelse(levels == "Unassigned", unassigned_label, levels)

base_palette <- c(preferred_colors, family_colors, other_colors)
base_palette <- base_palette[!duplicated(names(base_palette))]

## Palette for a given set of labels; any label without a fixed colour gets a
## generated one (Polychrome if installed, otherwise an HCL palette).
complete_palette <- function(labels) {
  labels <- setdiff(unique(labels), "Unassigned")
  pal  <- base_palette[intersect(names(base_palette), labels)]
  need <- setdiff(labels, names(pal))
  if (length(need)) {
    new <- if (requireNamespace("Polychrome", quietly = TRUE)) {
      set.seed(7)
      tail(as.character(Polychrome::createPalette(length(pal) + length(need),
                                                  seedcolors = unname(pal))), length(need))
    } else grDevices::hcl.colors(length(need), "Dark 3")
    pal[need] <- new
    message("Generated colours for: ", paste(need, collapse = ", "))
  }
  c(pal, Unassigned = unassigned_col)
}
