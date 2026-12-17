# =============================================================================
# 01_reference_mapping.R
# Reference mapping of gastruloid and aggregoid scRNA-seq data onto the CS10
# human embryo, followed by marker-based checks of the transferred labels.
#
# Steps
#   1. Build the CS10 reference: QC, normalisation, PCA, UMAP model
#   2. Build the query datasets (aggregoids 96 h / 120 h; Hamazaki gastruloids)
#   3. Map each query onto the reference with Seurat's MapQuery
#   4. Derive marker "gates" from the reference for cell types prone to
#      spurious assignment
#   5. Apply the gates and the rescue rules to every query
#   6. Write per-cell results and supplementary tables
#
# Inputs : see paths in R/00_config.R
# Outputs: results/cells_reference.csv   reference cells, labels, UMAP coordinates
#          results/cells_queries.csv     query cells, transferred / gated labels,
#                                        coordinates in the reference UMAP
#          results/tables/*.csv          gate validation and gating summaries
# Run from the repository root:  Rscript R/01_reference_mapping.R
# =============================================================================

source("R/00_config.R")
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr); library(future)
})
plan("sequential")                              # anchor finding is memory-heavy
options(future.globals.maxSize = Inf)   # size check off: with a sequential plan nothing is
                                        # copied to other R processes, so it is not needed
set.seed(42)

tab_dir <- file.path(results_dir, "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)


## =============================================================================
## 1. CS10 REFERENCE
## =============================================================================
## The curated reference annotation (column `cell_type_2`) is read from the
## metadata file. It was produced by marker-based curation of the published
## Zeng et al. labels (see Methods); this script starts from that annotation.
pcw3 <- CreateSeuratObject(counts = readRDS(paths$ref_counts),
                           project = "PCW3", min.cells = 1, min.features = 0)

meta_ref <- read.csv(paths$ref_meta, header = TRUE, row.names = 1, stringsAsFactors = FALSE)
## QC columns are recomputed below, so any copies in the file are dropped
meta_ref <- meta_ref[, setdiff(colnames(meta_ref),
                               c("orig.ident", "nCount_RNA", "nFeature_RNA",
                                 "percent.mt", "percent.rb")), drop = FALSE]
pcw3 <- AddMetaData(pcw3, meta_ref)
pcw3[[ref_label]] <- fix_labels(pcw3[[ref_label]][, 1])

## QC: > 2,500 detected genes and < 10% mitochondrial reads
pcw3[["percent.mt"]] <- PercentageFeatureSet(pcw3, pattern = "^MT-")
pcw3 <- subset(pcw3, subset = nFeature_RNA > ref_min_genes & percent.mt < ref_max_mt)

## Every retained cell must carry a curated label (the annotation was made on
## exactly this QC-filtered cell set)
stopifnot(!anyNA(pcw3[[ref_label]][, 1]))
if ("label_status" %in% colnames(pcw3@meta.data))
  stopifnot(all(pcw3$label_status == "curated"))
cat("Reference cells after QC:", ncol(pcw3), "\n")                       # 10,444

## Log-normalisation, 3,000 variable genes, scaling and PCA (70 components)
pcw3 <- NormalizeData(pcw3, verbose = FALSE)
pcw3 <- FindVariableFeatures(pcw3, selection.method = "vst", nfeatures = n_hvg, verbose = FALSE)
pcw3 <- ScaleData(pcw3, verbose = FALSE)
pcw3 <- RunPCA(pcw3, npcs = n_pcs, verbose = FALSE)

## UMAP of the reference. return.model = TRUE stores the UMAP model so that
## query cells can later be projected into this same embedding.
pcw3 <- RunUMAP(pcw3, dims = dims, return.model = TRUE, verbose = FALSE,
                n.neighbors = umap_nn, min.dist = umap_md, seed.use = umap_seed)

Idents(pcw3) <- ref_label
ref_levels   <- sort(unique(as.character(pcw3[[ref_label]][, 1])))
cat("Reference cell types:", length(ref_levels), "\n")


## =============================================================================
## 2. QUERY DATASETS
## =============================================================================
## Aggregoids (this study)
lab_counts <- readRDS(paths$lab_counts)
lab_meta   <- read.csv(paths$lab_meta, header = TRUE, row.names = 1)
all_ig     <- CreateSeuratObject(counts = lab_counts, assay = "RNA", min.cells = 0, min.features = 0)
lab_cells  <- intersect(colnames(all_ig), rownames(lab_meta))     # keep annotated cells only
all_ig     <- subset(all_ig, cells = lab_cells)
all_ig     <- AddMetaData(all_ig, lab_meta[lab_cells, , drop = FALSE])
all_ig     <- subset(all_ig, subset = nFeature_RNA > query_min_genes)
stopifnot("Anno" %in% colnames(all_ig@meta.data), all(names(lab_day_label) %in% all_ig$Day))

## Hamazaki et al. 2024 human gastruloids
ham_counts <- readRDS(paths$ham_counts)
ham_meta   <- read.csv(paths$ham_meta, header = TRUE, row.names = 1)
hamazaki   <- CreateSeuratObject(counts = ham_counts, assay = "RNA", project = "Hamazaki")
hamazaki   <- AddMetaData(hamazaki, metadata = ham_meta)
stopifnot(all(c("Anno", "batch") %in% colnames(hamazaki@meta.data)))
hamazaki   <- subset(hamazaki, subset = nFeature_RNA > query_min_genes)

## Each timepoint / treatment is mapped as a separate query. Aggregoid
## conditions (double, triple inner, triple edge) are mapped together within
## each timepoint and separated afterwards.
queries <- setNames(list(
  subset(all_ig,   subset = Day == "Day_4"),
  subset(all_ig,   subset = Day == "Day_5"),
  subset(hamazaki, subset = batch == "h96"),
  subset(hamazaki, subset = batch == "ra96"),
  subset(hamazaki, subset = batch == "ra120")
), query_names)
print(sapply(queries, ncol))                                         # cells per query
rm(lab_counts, ham_counts); invisible(gc())


## =============================================================================
## 3. LABEL TRANSFER AND PROJECTION (MapQuery)
## =============================================================================
## FindTransferAnchors projects the log-normalised query onto the reference PCA
## and finds anchor pairs between query and reference cells. MapQuery then
## (i) transfers the reference labels to the query (TransferData), giving each
## query cell a score for every reference cell type, and (ii) places the query
## cells in the reference UMAP using the stored UMAP model.
map_to_ref <- function(query, reference, label_col, dims, qname, k.weight = k_weight) {
  DefaultAssay(query) <- "RNA"
  query   <- NormalizeData(query, verbose = FALSE)
  anchors <- FindTransferAnchors(reference = reference, query = query,
                                 normalization.method = "LogNormalize",
                                 reference.reduction = "pca", dims = dims)
  query <- MapQuery(anchorset = anchors, reference = reference, query = query,
                    refdata = list(celltype = label_col),
                    reference.reduction = "pca", reduction.model = "umap",
                    transferdata.args = list(k.weight = k.weight))
  query$predicted.id       <- query$predicted.celltype         # best-scoring cell type
  query$predicted.id.score <- query$predicted.celltype.score   # its prediction score
  query$mapping_source     <- qname
  query
}

mapped <- setNames(lapply(names(queries), function(nm)
  map_to_ref(queries[[nm]], pcw3, ref_label, dims, nm)), names(queries))


## =============================================================================
## 4. MARKER GATES (derived from the reference only)
## =============================================================================
## Label transfer always assigns each cell to its most similar reference cell
## type, even when none fits well. For cell types that are easily confused with
## neighbouring types (listed in `gates` in 00_config.R), a transferred label is
## kept only if the cell also expresses that cell type's own marker programme.
stopifnot(all(c(names(gates), unlist(gates), unlist(lineages)) %in% ref_levels))
lin_of <- setNames(rep(names(lineages), lengths(lineages)), unlist(lineages))
gut3   <- lineages$Gut

## Contrast signatures. For each gated cell type, the top 25 genes enriched in
## that type relative to its look-alikes ("up"), and the top 25 enriched in the
## look-alikes relative to that type ("down"); Wilcoxon test (FindMarkers).
## Genes are restricted to those measured in the reference and in every query.
sig_of <- function(a, b, n = n_sig) {
  m <- FindMarkers(pcw3, ident.1 = a, ident.2 = b, only.pos = TRUE,
                   min.pct = sig_min_pct, logfc.threshold = sig_min_lfc, verbose = FALSE)
  head(rownames(m[order(-m$avg_log2FC), ]), n)
}
shared <- Reduce(intersect, c(list(rownames(pcw3)), lapply(mapped, rownames)))
sigs <- setNames(lapply(names(gates), function(g)
  list(up   = intersect(sig_of(g, gates[[g]]), shared),
       down = intersect(sig_of(gates[[g]], g), shared))), names(gates))
print(sapply(sigs, lengths))                                         # genes per side

## Contrast score of a cell = mean log-normalised expression of the "up" genes
## minus mean expression of the "down" genes.
contrast <- function(obj, s, min_genes = 5) {
  dat <- GetAssayData(obj, assay = "RNA", layer = "data")
  up <- intersect(s$up, rownames(dat)); dn <- intersect(s$down, rownames(dat))
  if (length(up) < min_genes || length(dn) < min_genes)
    stop(sprintf("signature too small: %d up / %d down genes", length(up), length(dn)))
  Matrix::colMeans(dat[up, , drop = FALSE]) - Matrix::colMeans(dat[dn, , drop = FALSE])
}

## Gate threshold = 10th percentile of the contrast score among genuine
## reference cells of that type, i.e. a query cell must score at least as high
## as the lowest-scoring 10% of real cells of that type.
thr <- sapply(names(gates), function(g)
  unname(quantile(contrast(pcw3, sigs[[g]])[WhichCells(pcw3, idents = g)], gate_q)))
stopifnot(!anyNA(thr))

## Validation in the reference: fraction of each gated type that passes its own
## gate (90% by construction) and fraction of its look-alikes that pass
## (should be close to 0).
gate_check <- do.call(rbind, lapply(names(gates), function(g) {
  d <- contrast(pcw3, sigs[[g]])
  data.frame(class = g, lookalikes = paste(gates[[g]], collapse = "; "),
             n_up_genes = length(sigs[[g]]$up), n_down_genes = length(sigs[[g]]$down),
             threshold = round(thr[[g]], 3),
             own_class_pass = round(mean(d[WhichCells(pcw3, idents = g)] >= thr[[g]]), 3),
             lookalike_pass = round(mean(d[WhichCells(pcw3, idents = gates[[g]])] >= thr[[g]]), 3))
}))
print(gate_check)

## Pan-endoderm score (SOX17, FOXA2, FOXA1). The reference contains few gut
## endoderm cells, so query gut cells are often mapped to placodal ectoderm (which
## shares epithelial genes) or with low confidence. The threshold is the 10th
## percentile among reference gut cells.
endo_score <- function(obj)
  Matrix::colMeans(GetAssayData(obj, assay = "RNA", layer = "data")[endo_genes, , drop = FALSE])
endo_thr <- unname(quantile(endo_score(pcw3)[WhichCells(pcw3, idents = gut3)], gate_q))
cat("Reference placodal cells passing the endoderm check (expect ~0):",
    round(mean(endo_score(pcw3)[WhichCells(pcw3, idents = "Placodal ectoderm")] >= endo_thr), 3), "\n")


## =============================================================================
## 5. GATING AND RESCUE RULES (applied identically to every query)
## =============================================================================
## Prediction scores of every query cell for every reference cell type
get_scores <- function(m) {
  sc <- as.matrix(GetAssayData(m, assay = "prediction.score.celltype", layer = "data"))
  sc <- sc[rownames(sc) != "max", , drop = FALSE]
  rownames(sc) <- fix_labels(rownames(sc))                     # same spelling as the labels
  stopifnot(all(rownames(sc) %in% ref_levels), identical(colnames(sc), colnames(m)))
  t(sc)
}

## 5a. Gate. A cell predicted as a gated type that fails the gate is reassigned to
##     the highest-scoring look-alike. Any final label whose prediction score is
##     below min_score (0.5) becomes "Unassigned".
gate_query <- function(m) {
  sc    <- get_scores(m)
  pred  <- fix_labels(m$predicted.id)
  final <- pred; status <- rep("kept", length(pred))
  for (g in names(gates)) {
    idx <- which(pred == g); if (!length(idx)) next
    fail <- contrast(m, sigs[[g]])[idx] < thr[[g]]
    if (any(fail)) {
      alt <- gates[[g]]
      final[idx[fail]]  <- alt[max.col(sc[idx[fail], alt, drop = FALSE], ties.method = "first")]
      status[idx[fail]] <- paste("reassigned from", g)
    }
  }
  fs <- sc[cbind(seq_along(final), match(final, colnames(sc)))]
  final[fs < min_score] <- "Unassigned"
  m$predicted.id <- pred
  m$gated.id <- final; m$gate_status <- status
  m
}

## 5b. Endoderm. Cells that failed the placodal gate and express the pan-endoderm
##     programme at reference gut levels are assigned to gut endoderm.
rescue_endoderm <- function(m) {
  idx <- which(m$gate_status == "reassigned from Placodal ectoderm" & endo_score(m) >= endo_thr)
  m$gated.id[idx] <- "Gut endoderm"; m$gate_status[idx] <- "marker-assigned endoderm"
  m
}

## 5c. Look-alike-like failures. A cell left unassigned after failing a gate is
##     assigned to the best-scoring look-alike when its contrast score is negative,
##     i.e. it expresses the look-alike programme more strongly than the gated one.
rescue_competitor <- function(m, classes = c("Pharyngeal mesoderm", "Cranial mesenchyme",
                                             "Forebrain", "Midbrain", "Hindbrain")) {
  sc <- get_scores(m); pred <- as.character(m$predicted.id)
  for (g in classes) {
    idx <- which(pred == g & m$gate_status == paste("reassigned from", g) & m$gated.id == "Unassigned")
    if (!length(idx)) next
    ok <- idx[contrast(m, sigs[[g]])[idx] < 0]
    if (!length(ok)) next
    alt <- gates[[g]]
    m$gated.id[ok]    <- alt[max.col(sc[ok, alt, drop = FALSE], ties.method = "first")]
    m$gate_status[ok] <- paste("competitor-assigned from", g)
  }
  m
}

## 5d. Lineage-level confidence. A prediction below min_score is kept when the
##     summed score across all reference classes of the same lineage reaches
##     min_score (e.g. a cell split between somitic and paraxial mesoderm).
restore_lineage <- function(m) {
  sc   <- get_scores(m)
  pred <- as.character(m$predicted.id)
  idx  <- which(m$gated.id == "Unassigned" & m$gate_status == "kept" & pred %in% names(lin_of))
  if (!length(idx)) return(m)
  grp <- mapply(function(i, p) sum(sc[i, lineages[[lin_of[p]]]]), idx, pred[idx])
  ok  <- idx[grp >= min_score]
  m$gated.id[ok]    <- pred[ok]
  m$gate_status[ok] <- "lineage-confident"
  m
}

## 5e. Remaining low-confidence gut predictions that express the pan-endoderm
##     programme are assigned to gut endoderm.
rescue_lowscore_gut <- function(m) {
  idx <- which(m$gated.id == "Unassigned" & m$gate_status == "kept" &
                 m$predicted.id %in% gut3 & endo_score(m) >= endo_thr)
  m$gated.id[idx] <- "Gut endoderm"; m$gate_status[idx] <- "marker-assigned endoderm"
  m
}

mapped <- lapply(mapped, gate_query)
mapped <- lapply(mapped, rescue_endoderm)
mapped <- lapply(mapped, rescue_competitor)
mapped <- lapply(mapped, restore_lineage)
mapped <- lapply(mapped, rescue_lowscore_gut)

## 5f. Pharyngeal mesoderm. TBX1 can be induced in lateral plate mesoderm by
##     Hedgehog signalling, so a pharyngeal prediction is kept only if the cell
##     meets the pharyngeal gate recalculated WITHOUT TBX1; all other pharyngeal
##     predictions are assigned to anterior LPM.
s_ph    <- sigs[["Pharyngeal mesoderm"]]
s_ph$up <- setdiff(s_ph$up, "TBX1")
thr_ph  <- unname(quantile(contrast(pcw3, s_ph)[WhichCells(pcw3, idents = "Pharyngeal mesoderm")], gate_q))

curate_pharyngeal <- function(m) {
  ph <- which(m$predicted.id == "Pharyngeal mesoderm"); if (!length(ph)) return(m)
  pass <- contrast(m, s_ph)[ph] >= thr_ph
  m$gated.id[ph[pass]]     <- "Pharyngeal mesoderm"
  m$gate_status[ph[pass]]  <- "marker-confirmed pharyngeal"
  m$gated.id[ph[!pass]]    <- "Anterior LPM"
  m$gate_status[ph[!pass]] <- "curated: pharyngeal -> anterior LPM"
  m
}
mapped <- lapply(mapped, curate_pharyngeal)

saveRDS(list(gates = gates, lineages = lineages, signatures = sigs, thresholds = thr,
             pharyngeal_noTBX1 = list(signature = s_ph, threshold = thr_ph),
             endo_genes = endo_genes, endo_threshold = endo_thr,
             min_score = min_score, gate_q = gate_q, n_sig = n_sig, dims = dims),
        file.path(tab_dir, "gating_parameters.rds"))


## =============================================================================
## 6. RESULTS AND SUPPLEMENTARY TABLES
## =============================================================================
## Each query's own annotation (independent of the mapping)
own_anno <- function(m)
  fix_labels(m@meta.data[[if ("Anno_v2" %in% colnames(m@meta.data)) "Anno_v2" else "Anno"]])

## Label shown in the figures. The reference has too few gut cells to transfer
## regional identity, so query cells assigned to any gut class are shown with the
## gut region from their own dataset's annotation (Foregut / Midgut / Hindgut),
## or "Gut endoderm" when their own annotation gives no region.
display_label <- function(m) {
  x <- as.character(m$gated.id)
  own <- own_anno(m)
  g <- x %in% c(gut3, "Gut endoderm")
  x[g] <- ifelse(own[g] %in% gut3, own[g], "Gut endoderm")
  x
}

## Outcome of the gating for each cell
status_cat <- function(m) case_when(
  m$gate_status == "kept" & m$gated.id != "Unassigned"           ~ "assigned (score >= 0.5)",
  m$gate_status == "kept"                                        ~ "unassigned: low score",
  m$gate_status == "lineage-confident"                           ~ "assigned: lineage-level confidence",
  m$gate_status == "marker-assigned endoderm"                    ~ "assigned: endoderm marker check",
  grepl("^competitor-assigned", m$gate_status)                   ~ "reassigned: look-alike profile",
  grepl("^reassigned from", m$gate_status) & m$gated.id == "Unassigned" ~ "unassigned: failed gate",
  grepl("^reassigned from", m$gate_status)                       ~ "reassigned: best look-alike",
  m$gate_status == "marker-confirmed pharyngeal"                 ~ "assigned: pharyngeal check (no TBX1)",
  m$gate_status == "curated: pharyngeal -> anterior LPM"         ~ "reassigned: pharyngeal -> anterior LPM",
  TRUE ~ "other")

## ---- Per-cell results ----------------------------------------------------------
ref_emb <- Embeddings(pcw3, "umap")[, 1:2]
write.csv(data.frame(cell = colnames(pcw3), label = as.character(pcw3[[ref_label]][, 1]),
                     UMAP_1 = ref_emb[, 1], UMAP_2 = ref_emb[, 2]),
          file.path(results_dir, "cells_reference.csv"), row.names = FALSE)

cells_q <- bind_rows(lapply(names(mapped), function(nm) {
  m  <- mapped[[nm]]; md <- m@meta.data
  e  <- Embeddings(m, "ref.umap")[, 1:2]
  data.frame(cell            = colnames(m),
             query           = nm,
             sample          = as.character(if ("sample_id" %in% colnames(md)) md$sample_id
                                                else md$orig.ident),   # sample code
             day             = if ("Day"   %in% colnames(md)) as.character(md$Day)   else NA_character_,
             batch           = if ("batch" %in% colnames(md)) as.character(md$batch) else NA_character_,
             own_annotation  = own_anno(m),
             predicted       = as.character(m$predicted.id),
             predicted_score = round(m$predicted.id.score, 4),
             gated           = as.character(m$gated.id),
             display         = display_label(m),
             outcome         = status_cat(m),
             gate_status     = m$gate_status,
             refUMAP_1       = e[, 1],
             refUMAP_2       = e[, 2])
}))
write.csv(cells_q, file.path(results_dir, "cells_queries.csv"), row.names = FALSE)

## ---- Supplementary tables -------------------------------------------------------
write.csv(gate_check, file.path(tab_dir, "gate_reference_validation.csv"), row.names = FALSE)

## Per gated class and query: cells predicted, cells failing the gate, and
## failures whose profile is closer to the look-alikes (contrast score < 0)
gate_sum <- bind_rows(lapply(names(mapped), function(nm) {
  m <- mapped[[nm]]; pred <- as.character(m$predicted.id)
  bind_rows(lapply(names(gates), function(g) {
    idx <- which(pred == g)
    d   <- if (length(idx)) contrast(m, sigs[[g]])[idx] else numeric(0)
    data.frame(query = nm, class = g, predicted = length(idx),
               failed_gate = sum(d < thr[[g]]), lookalike_profile = sum(d < 0))
  }))
}))
write.csv(gate_sum, file.path(tab_dir, "gate_summary_per_class.csv"), row.names = FALSE)

## Number of cells per gating outcome in each query
outcome_tab <- cells_q %>% dplyr::count(query, outcome) %>%
  pivot_wider(names_from = query, values_from = n, values_fill = 0)
write.csv(outcome_tab, file.path(tab_dir, "gating_outcomes_per_query.csv"), row.names = FALSE)

## Fraction of unassigned cells per query (reported in the figure legend)
unassigned <- cells_q %>% group_by(query) %>%
  summarise(cells = n(), unassigned_pct = round(100 * mean(gated == "Unassigned"), 1))
write.csv(unassigned, file.path(tab_dir, "unassigned_fraction.csv"), row.names = FALSE)
print(unassigned)

## For cells that remain unassigned: the two reference types they were split between
top2_pairs <- bind_rows(lapply(names(mapped), function(nm) {
  m  <- mapped[[nm]]
  ls <- which(m$gated.id == "Unassigned" & m$gate_status == "kept")
  if (!length(ls)) return(NULL)
  sc <- get_scores(m)[ls, , drop = FALSE]
  o  <- t(apply(sc, 1, function(v) names(sort(v, decreasing = TRUE))[1:2]))
  tp <- head(sort(table(paste(o[, 1], "/", o[, 2])), decreasing = TRUE), 15)
  data.frame(query = nm, top_two_types = names(tp), cells = as.integer(tp))
}))
write.csv(top2_pairs, file.path(tab_dir, "unassigned_top2_types.csv"), row.names = FALSE)

## Independent check of the endoderm rule: cells predicted as placodal ectoderm,
## or assigned to gut endoderm, compared with each dataset's own annotation
own_check <- cells_q %>%
  filter(predicted == "Placodal ectoderm" | gated == "Gut endoderm") %>%
  dplyr::count(query, predicted, gated, own_annotation)
write.csv(own_check, file.path(tab_dir, "endoderm_check_vs_own_annotation.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo_01.txt"))
cat("\nDone. Results in:", results_dir, "\n")
