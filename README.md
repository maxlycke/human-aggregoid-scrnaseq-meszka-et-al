# Single-cell analysis of human aggregoids and gastruloids, and reference mapping onto the CS10 human embryo

Analysis code for the single-cell RNA-seq analyses in:

> Igor Meszka, Almira Ibragimova, Max Lycke, Natalia Smirnova, Sergey Ponomartsev,
> Rui Zhang, Tharvesh Moideen Liyakat Ali, Yuliia Boichuk, Brian K. Chung, Jonas Øgaard,
> Espen Melum, Nikolaj Gadegaard, Stefan Krauss.
> **Co-aggregation of pre-conditioned cell populations drives controlled lineage bias
> and formation of gut tube-like structures in human stem cell-based embryo models.**
> Manuscript submitted.

Code: https://github.com/maxlycke/human-aggregoid-scrnaseq-meszka-et-al  
Archived version (v1.0.0): https://doi.org/10.5281/zenodo.25361749

The code has two parts:

- **Figure 3 – aggregoids over time.** Aggregoid cells from days 2–5 are
  integrated into one UMAP and shown per condition (double, triple inner,
  triple edge), together with a marker-gene dot plot, cell-type composition
  over time and marker-gene expression on the UMAP.
- **Figure 4 – comparison with the embryo.** Our aggregoids and the human
  gastruloids of Hamazaki et al. (2024) are projected onto a curated Carnegie
  stage 10 (CS10, post-conception week 3) human embryo reference
  (Zeng et al., 2023). The transferred cell-type labels are checked against
  marker expression, and cell-type composition is compared between systems.

---

## Contents

```
R/
  00_config.R                         shared settings: input paths, parameters, sample codes, colours

  Figure 4 and related supplementary material
  01_reference_mapping.R              reference construction, MapQuery label transfer, marker gating
  02_figure4_umaps.R                  query cells projected onto the reference UMAP
  03_figure4_composition.R            cell-type proportions across systems (bar charts)
  04_supplementary_mapping.R          supplementary figures and tables for the mapping

  Figure 3
  05_figure3_aggregoid_integration.R  aggregoid timepoints integrated (RPCA); UMAP per condition
  06_figure3_composition.R            cell-type composition from day 2 to day 5 (alluvial plots)
  07_figure3_feature_umaps.R          marker-gene expression on the integrated UMAP
  08_figure3_dotplot.R                marker-gene dot plot of the aggregoid cell types

data/                                 input data (not included, see below)
results/                              created by the scripts
```

Every script begins with `source("R/00_config.R")`, so all scripts are run from
the repository root. Each script starts with a header describing what it does,
its inputs and its outputs, and each step is commented in the code.

---

## Requirements

- R ≥ 4.3
- Seurat ≥ 5.0. Versions used for the paper: Figure 3, Seurat 5.3.0 (SeuratObject 5.1.0);
  Figure 4 and supplementary mapping, Seurat [version] (SeuratObject [version])
- CRAN packages: `Matrix`, `dplyr`, `tidyr`, `future`, `ggplot2`, `patchwork`, `ggrepel`, `ggalluvial`
- Optional: `ggrastr` (rasterised points), `Polychrome` (colours for any label without a fixed colour)

```r
install.packages(c("Seurat", "Matrix", "dplyr", "tidyr", "future", "ggplot2",
                   "patchwork", "ggrepel", "ggalluvial", "ggrastr", "Polychrome"))
```

`01_reference_mapping.R` and `05_figure3_aggregoid_integration.R` write
`results/sessionInfo_01.txt` and `results/sessionInfo_05.txt` with the exact
package versions used for a run.

---

## Input data

Place the files below in `data/`, or point to them from a file `R/00_local_paths.R`
that sets `paths` (see `R/00_config.R`; this file is not tracked by git).

| Dataset | Source | Files expected | Required metadata columns |
|---|---|---|---|
| CS10 human embryo reference (Zeng et al., 2023) | GEO [GSE155121](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155121), PCW3 embryo | `data/reference/pcw3_singlet_counts.RDS` (genes × cells count matrix, singlets)<br>`data/reference/pcw3_metadata_curated.csv` | `cell_type_2` (curated cell-type label); row names = cell barcodes |
| Aggregoids (this study) | GEO [accession to be added] | `data/aggregoids/aggregoid_counts.RDS`<br>`data/aggregoids/aggregoid_metadata_curated.csv` | `orig.ident` or `sample_id` (sample code), `Day` (`Day_2` … `Day_5`), `Anno_v2` (or `Anno`) |
| Human gastruloids (Hamazaki et al., 2024) | GEO [GSE208369](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208369) | `data/hamazaki/hamazaki_counts.RDS`<br>`data/hamazaki/hamazaki_metadata_curated.csv` | `batch` (`h96`, `ra96`, `ra120`, …), `Anno_v2` (or `Anno`) |

**Curated annotations.** The cell-type annotations are inputs to this code, not
outputs of it. The reference labels (`cell_type_2`) were obtained by
marker-based curation of the published Zeng et al. annotation (described in the
Methods), and the aggregoid and Hamazaki annotations (`Anno_v2`) were harmonised
between the two datasets. The curated metadata tables are provided in
[Supplementary Table X / Zenodo DOI — to be added].

**Aggregoid sample codes.** Sample codes have the form `<day>_<lineages>_<variant>`:
`_2_1` = double aggregoid, `_3_1` = triple aggregoid, inner phenotype,
`_3_2` = triple aggregoid, edge phenotype. `Day_4` = 96 h, `Day_5` = 120 h.

**Expected cell numbers after QC** (useful as a check):

| | Cells |
|---|---|
| CS10 reference (> 2,500 genes, < 10% mitochondrial reads) | 10,444 (36 cell types) |
| Aggregoids, days 2–5, after removing artefact, ectoderm and notochord cells (Figure 3) | 40,269 |
| Aggregoids 96 h / 120 h (> 1,500 genes; Figure 4) | 9,476 / 10,073 |
| Hamazaki conventional 96 h / RA 96 h / RA 120 h (> 1,500 genes) | 8,018 / 1,195 / 9,988 |

---

## Running the analysis

From the repository root:

```bash
# Figure 4 and supplementary material
Rscript R/01_reference_mapping.R              # mapping and gating; writes results/cells_*.csv
Rscript R/02_figure4_umaps.R
Rscript R/03_figure4_composition.R
Rscript R/04_supplementary_mapping.R

# Figure 3 (independent of 01-04)
Rscript R/05_figure3_aggregoid_integration.R  # integration and UMAP; writes results/cells_aggregoid_integrated.csv
Rscript R/06_figure3_composition.R
Rscript R/07_figure3_feature_umaps.R
Rscript R/08_figure3_dotplot.R
```

`01_reference_mapping.R` and `05_figure3_aggregoid_integration.R` do all the
computation and are the slow, memory-intensive steps. They save their results
(per-cell tables, and for 05 the integrated Seurat object), so the figure
scripts run quickly and can be re-run without repeating the computation.

---

## What the analysis does

### Figure 3: aggregoids from day 2 to day 5

**Integration.** Aggregoid cells from all timepoints (days 2–5) are analysed
without the embryo reference. Cells passing QC (> 1,500 detected genes) are
kept; cells annotated as artefact, and the very small ectoderm and notochord
populations, are removed, and anterior LPM is shown as part of lateral plate
mesoderm. This is done before integration, so these cells do not influence the
analysis. The data are split by day, log-normalised, and 3,000 variable genes
are used for PCA (70 components). Days are integrated with reciprocal PCA
(`IntegrateLayers`, Seurat defaults: anchors found on the 2,000 top-ranked
variable genes with 30 dimensions, `k.weight` = 100), which corrects all 70 PCs.

**UMAP.** Computed on integrated dimensions 1–70 (`n.neighbors` = 30,
`min.dist` = 0.3, seed 42). Cells are coloured by their curated annotation,
with one panel per condition (double, triple inner, triple edge), pooling all
days. The x-axis can be mirrored for orientation (`f3_flip_x` in `00_config.R`;
display only).

**Composition.** For the same cells, the proportion of each cell type per
condition and day is shown as alluvial plots. The bands connect the same cell
type on consecutive days and show changes in composition, not cell lineage.

**Marker dot plot.** For each cell type and marker gene, the dot size shows the
percentage of cells in which the gene is detected, and the colour shows the
average expression scaled across cell types (Seurat `DotPlot`). Genes are grouped
by lineage.

**Marker genes on the UMAP.** Log-normalised expression of selected genes on the same UMAP,
one row per condition. Each gene has one colour scale shared by the three
conditions; cells without detected expression are shown in grey.

### Figure 4: comparison with the CS10 human embryo

**1. Reference.** Cells of the CS10 embryo passing QC are log-normalised;
3,000 variable genes are used for PCA (70 components). A UMAP is computed on
PCs 1–68 (`n.neighbors` = 30, `min.dist` = 0.3, seed 42) and its model is
stored so query cells can be projected into the same embedding.

**2. Label transfer.** Each query (aggregoids 96 h, aggregoids 120 h, Hamazaki
conventional 96 h, RA 96 h, RA 120 h) is log-normalised and mapped separately
with `FindTransferAnchors` (reference PCA, dims 1–68) and `MapQuery`
(`k.weight` = 50). Every query cell receives a prediction score for each
reference cell type and coordinates in the reference UMAP.

**3. Marker gating.** Label transfer always returns the most similar reference
cell type, even when none fits well. For cell types that are easily confused
with neighbouring types (forebrain, midbrain, hindbrain, or placodal ectoderm,
pharyngeal mesoderm, and cranial mesenchyme), a transferred label is kept only if
the cell also expresses that type's own marker programme:

- For each gated type, two 25-gene signatures are derived from the reference:
  genes higher in that type than in its look-alikes, and genes higher in the
  look-alikes (Wilcoxon test, `FindMarkers`).
- A cell's contrast score is the mean expression of the first set minus the
  mean expression of the second.
- The threshold is the 10th percentile of the score among genuine reference
  cells of that type, so 90% of real cells pass; the fraction of look-alike
  reference cells passing is reported in `gate_reference_validation.csv`.
- Cells failing a gate are reassigned to their best-scoring look-alike.
  Any label with a prediction score below 0.5 is set to "Unassigned".

In the Figure 4 UMAPs, the light-grey points behind each query panel are the
embryo reference cells, shown for orientation; they are listed in the legend as
"Embryo reference cells (background)". Query cells without a confident label are
listed separately as "Unassigned (prediction score < 0.5)".

Further rules, applied identically to all queries:

- **Endoderm.** The reference contains few gut endoderm cells. Cells that fail
  the placodal gate, or are low-confidence gut predictions, are assigned to gut
  endoderm if they express SOX17, FOXA2 and FOXA1 at reference gut levels.
- **Lineage-level confidence.** A low-scoring prediction is kept if the summed
  score across closely related reference classes of the same lineage
  (e.g. somitic / dermomyotome / sclerotome) reaches 0.5.
- **Pharyngeal mesoderm.** TBX1 can also be induced in lateral plate mesoderm,
  so pharyngeal predictions are kept only if they pass the pharyngeal gate
  recalculated without TBX1; the remainder are labelled anterior LPM.
- **Gut regions.** In the figures, query cells assigned to gut endoderm are shown
  with the regional identity (foregut / midgut / hindgut) from their own
  dataset's annotation.

**4. Composition.** The Figure 4 bar charts use each dataset's own harmonised
annotation (independent of the mapping) to compare cell-type proportions
between Hamazaki gastruloids and aggregoid conditions at 96 h and 120 h. As in
Figure 3, anterior LPM is counted as lateral plate mesoderm.

All parameters are set in `R/00_config.R`.

---

## Outputs

All outputs are written to `results/` when the scripts are run; they are not
part of the repository.

| File | Content | Manuscript |
|---|---|---|
| **Figure 3** | | |
| `results/figures/Figure3_dotplot.pdf` | marker-gene dot plot of the aggregoid cell types | Figure 3A |
| `results/figures/Figure3_UMAPs_by_condition.pdf` | integrated aggregoid UMAP, one panel per condition | Figure 3B–D |
| `results/figures/Figure3_composition_alluvial.pdf` | cell-type proportions per condition, day 2 to day 5 | Figure 3E |
| `results/figures/Figure3_feature_UMAPs.pdf` | marker-gene expression on the integrated UMAP, per condition | Figure 3F |
| `results/cells_aggregoid_integrated.csv` | aggregoid cells: sample, day, condition, label, integrated UMAP coordinates | — |
| `results/aggregoid_integrated.rds` | integrated aggregoid Seurat object | — |
| `results/tables/figure3_composition_by_day.csv` | cells and % per condition, day and cell type | — |
| `results/tables/aggregoid_cells_per_condition.csv` | cells per condition, day and cell type | — |
| **Figure 4** | | |
| `results/figures/Figure4_UMAPs.pdf` | query cells projected onto the reference UMAP (MapQuery) | Figure 4A–F |
| `results/figures/Figure4_composition.pdf` | cell-type proportions by system, one bar chart per cell type | Figure 4G |
| `results/cells_reference.csv` | reference cells: label, UMAP coordinates | — |
| `results/cells_queries.csv` | query cells: sample, own annotation, transferred label and score, gated label, label shown in figures, gating outcome, reference-UMAP coordinates | — |
| `results/tables/unassigned_fraction.csv` | % unassigned per query | — |
| `results/tables/composition_by_system.csv` | proportions shown in the Figure 4 bar charts | — |
| **Supplementary** | | |
| `results/figures/Supp_gate_validation.pdf` | gate performance in the reference | Figure S[X] |
| `results/figures/Supp_composition_gated.pdf` | composition of each query after gating | Figure S[X] |
| `results/figures/Supp_projections_all_queries.pdf` | all five queries on the reference UMAP | Figure S[X] |
| `results/tables/gate_reference_validation.csv` | signature sizes, thresholds, pass rates | Table S[X] |
| `results/tables/gating_outcomes_per_query.csv` | cells per gating outcome and query | Table S[X] |
| `results/tables/gate_summary_per_class.csv`, `unassigned_top2_types.csv`, `endoderm_check_vs_own_annotation.csv`, `composition_gated.csv`, `composition_raw_mapquery.csv` | supporting tables | — |
| `results/tables/gating_parameters.rds` | signatures and thresholds used | — |

---

## Notes on reproducibility

- UMAP coordinates depend on the random seed and on the Seurat and `uwot`
  versions; with other versions the layout may differ slightly. Cell-type
  labels, prediction scores and compositions do not depend on the UMAP.

---

## References

- Zeng B, et al. The single-cell and spatial transcriptional landscape of human gastrulation and early brain development. *Cell Stem Cell* 30, 851–866 (2023).
- Hamazaki N, et al. Retinoic acid induces human gastruloids with posterior embryo-like structures. *Nat Cell Biol* 26, 1790–1803 (2024).
- Stuart T, et al. Comprehensive integration of single-cell data. *Cell* 177, 1888–1902 (2019).
- Hao Y, et al. Integrated analysis of multimodal single-cell data. *Cell* 184, 3573–3587 (2021).
- Hao Y, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nat Biotechnol* 42, 293–304 (2024).

## License

BSD 3-Clause — see `LICENSE`. The code may be reused and adapted with attribution;
the names of the authors and their institutions may not be used to endorse or
promote derived products without permission.

## Contact

Max Lycke — maxlycke@gmail.com
