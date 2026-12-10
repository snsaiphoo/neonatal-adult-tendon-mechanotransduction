# ============================================================
# 11_neonate_all_UCell_pseudotime_analysis_ADULT_STYLE_FINAL.R
#
# Neonatal fibroblast pseudotime analysis for the same 12 non-NMF UCell
# pathway/signature scores and matching figure layout/style as adult
# Script 16, using the existing State 3-rooted Monocle2 trajectory.
#
# SHARED ONCE (same cells and pseudotime bins for every signature):
#   - Cell-type composition across pseudotime
#   - Total cells per pseudotime bin
#
# GENERATED FOR EACH SIGNATURE:
#   - DDRTree activity map
#   - Overall weighted LOESS plot
#   - Cell-type-specific activity plot
#   - Weighted cell-type contribution plot
#   - Combined activity + contribution figure
#   - Signature-specific summary and validation CSVs
#
# Original UCell metadata column names are retained for all
# calculations. Short labels are used only for figure titles,
# legends, output folders and filenames.
#
# Includes YAP_TEAD_UCell; excludes Module_*_UCell.
# Does not explicitly load Seurat. The Seurat object is read with
# readRDS() and its metadata is accessed directly.
# Pseudotime is an inferred transcriptional ordering, not elapsed time.
# ============================================================

# 1. LIBRARIES
.libPaths(c(
  "~/R/monocle2_legacy",
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(igraph)
library(Biobase)
library(ggplot2)
library(gridExtra)
library(grid)

# 2. SETTINGS AND FILE PATHS
cds_file <- file.path(
  "monocle2_output", "root_comparison", "root_state_3",
  "fibroblast_cds_root_state_3.rds"
)
seurat_file <- "../neonate_trajectory_refined.rds"
output_dir <- file.path(
  "monocle2_output", "root_state_3",
  "mechanotransduction_ADULT_STYLE_FINAL"
)
shared_dir <- file.path(output_dir, "shared_composition_and_counts")

dir.create(shared_dir, recursive = TRUE, showWarnings = FALSE)

n_overall_bins <- 100
n_celltype_bins <- 30
loess_span <- 0.9

# Neonatal annotations (do not substitute adult-only cell types).
celltype_order <- c(
  "Fibroblast",
  "Fibroblast Progenitor",
  "ECM Fibroblast"
)

# Adult Script 16 palette style, adapted to the three neonatal populations.
# Fibroblast uses the adult resident-fibroblast purple; the shared
# progenitor and ECM categories retain their adult colours.
celltype_colours <- c(
  "Fibroblast" = "#C77CFF",
  "Fibroblast Progenitor" = "#00BFC4",
  "ECM Fibroblast" = "#7CAE00"
)

# Adult Script 16 low-to-high gradient for DDRTree activity maps.
activity_colours <- c(
  "#3B0F70", "#782A83", "#BB4777", "#E76F5A", "#F4A259"
)

# Short display names. These do NOT change the original metadata columns.
signature_labels <- c(
  "YAP_TEAD_UCell" = "YAP/TEAD",
  "Integrin_FAK_UCell" = "Integrin/FAK",
  "RhoA_ROCK_UCell" = "RhoA/ROCK",
  "Myofibroblast_UCell" = "Myofibroblast",
  "GOBP_EXTRACELLULAR_STRUCTURE_ORGANIZATION_UCell" = "ECM Organization",
  "GOBP_FIBROBLAST_ACTIVATION_UCell" = "Fibroblast Activation",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION_UCell" = "EMT",
  "HALLMARK_INFLAMMATORY_RESPONSE_UCell" = "Inflammatory Response",
  "HALLMARK_TGF_BETA_SIGNALING_UCell" = "TGFβ Signaling",
  "REACTOME_TGF_BETA_RECEPTOR_SIGNALING_ACTIVATES_SMADS_UCell" = "TGFβ/SMAD Signaling",
  "TGFb_Core_UCell" = "TGFβ Core",
  "TGFb_Inhibitory_UCell" = "TGFβ Inhibitory"
)

# Convert display names to safe ASCII folder/file names.
make_safe_name <- function(x) {
  x <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT")
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  x
}

# 3. LOAD OBJECTS
cat("\nLoading State 3-rooted neonatal Monocle2 trajectory and Seurat object...\n")
if (!file.exists(cds_file)) stop("Could not find trajectory: ", cds_file)
if (!file.exists(seurat_file)) stop("Could not find Seurat object: ", seurat_file)

cds <- readRDS(cds_file)
neonate_obj <- readRDS(seurat_file)
cds_metadata <- as.data.frame(Biobase::pData(cds))
seurat_metadata <- as.data.frame(neonate_obj@meta.data)

# 4. IDENTIFY SIGNATURES AND MATCH CELLS
pathway_ucell_columns <- c(
  "GOBP_EXTRACELLULAR_STRUCTURE_ORGANIZATION_UCell",
  "GOBP_FIBROBLAST_ACTIVATION_UCell",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION_UCell",
  "HALLMARK_INFLAMMATORY_RESPONSE_UCell",
  "HALLMARK_TGF_BETA_SIGNALING_UCell",
  "Integrin_FAK_UCell",
  "Myofibroblast_UCell",
  "REACTOME_TGF_BETA_RECEPTOR_SIGNALING_ACTIVATES_SMADS_UCell",
  "RhoA_ROCK_UCell",
  "TGFb_Core_UCell",
  "TGFb_Inhibitory_UCell",
  "YAP_TEAD_UCell"
)

if (!"final_annotations" %in% colnames(seurat_metadata)) {
  stop("Seurat metadata is missing final_annotations.")
}
if (!"Pseudotime" %in% colnames(cds_metadata)) {
  stop("Monocle2 CDS metadata is missing Pseudotime.")
}

# Confirm that all expected pathway scores have a display label.
unmapped_signatures <- setdiff(pathway_ucell_columns, names(signature_labels))
if (length(unmapped_signatures) > 0) {
  stop(
    "The following detected UCell signatures do not have display names:\n",
    paste(unmapped_signatures, collapse = "\n"),
    "\nPlease add them to signature_labels before running."
  )
}

trajectory_cells <- colnames(cds)
missing_cells <- setdiff(trajectory_cells, rownames(seurat_metadata))
if (length(missing_cells) > 0) {
  stop(length(missing_cells), " trajectory cells are missing from the Seurat object.")
}

# Transfer final annotations and scores using exact barcode matching.
# The Seurat metadata is the source of truth for final_annotations.
cds_metadata$final_annotations <- as.character(
  seurat_metadata[rownames(cds_metadata), "final_annotations"]
)

for (score_name in pathway_ucell_columns) {
  cds_metadata[[score_name]] <- as.numeric(
    seurat_metadata[rownames(cds_metadata), score_name]
  )
}

if (anyNA(cds_metadata$final_annotations)) {
  stop("Some CDS cells could not be matched to Seurat final_annotations.")
}

# Assign a plain data.frame to pData() for Monocle2 compatibility.
pData(cds) <- cds_metadata

cat("\nNon-NMF signatures detected (", length(pathway_ucell_columns), "):\n", sep = "")
print(pathway_ucell_columns)
cat("Matched Monocle2 cells: ", ncol(cds), "\n", sep = "")

# 5. DEFINE ONE SHARED CELL SET AND BINNING SCHEME
metadata_base <- as.data.frame(Biobase::pData(cds))
metadata_base$Pseudotime <- as.numeric(metadata_base$Pseudotime)
metadata_base$final_annotations <- as.character(metadata_base$final_annotations)

metadata_base <- metadata_base[
  metadata_base$final_annotations %in% celltype_order &
    is.finite(metadata_base$Pseudotime),
  , drop = FALSE
]

metadata_base$final_annotations <- factor(
  metadata_base$final_annotations,
  levels = celltype_order
)
metadata_base <- metadata_base[order(metadata_base$Pseudotime), , drop = FALSE]

if (nrow(metadata_base) == 0) {
  stop("No fibroblast cells remain after filtering by final_annotations.")
}

# All signatures must be complete for the exact same cells so the shared
# composition/count plots describe the same cell set as every A/D analysis.
score_missing <- vapply(pathway_ucell_columns, function(s) {
  sum(!is.finite(as.numeric(metadata_base[[s]])))
}, numeric(1))

if (any(score_missing > 0)) {
  print(score_missing)
  stop(
    "At least one signature has missing/non-finite scores. ",
    "Shared composition/count plots would not represent the same cells as every signature analysis."
  )
}

cat("\nShared fibroblast cells used for every signature: ", nrow(metadata_base), "\n", sep = "")
cat("Cell-type counts:\n")
print(table(metadata_base$final_annotations))

celltype_breaks <- seq(
  min(metadata_base$Pseudotime),
  max(metadata_base$Pseudotime),
  length.out = n_celltype_bins + 1
)

metadata_base$bin_id <- cut(
  metadata_base$Pseudotime,
  breaks = celltype_breaks,
  include.lowest = TRUE,
  labels = FALSE
)

bin_midpoints <- (
  head(celltype_breaks, -1) + tail(celltype_breaks, -1)
) / 2
metadata_base$bin_midpoint <- bin_midpoints[metadata_base$bin_id]

# 6. SHARED CELL-TYPE COMPOSITION PLOT (GENERATED ONCE)
shared_counts <- as.data.frame(table(
  bin_id = factor(metadata_base$bin_id, levels = seq_len(n_celltype_bins)),
  final_annotations = factor(metadata_base$final_annotations, levels = celltype_order)
))
colnames(shared_counts) <- c("bin_id", "final_annotations", "n")
shared_counts$bin_id <- as.integer(as.character(shared_counts$bin_id))
shared_counts$final_annotations <- as.character(shared_counts$final_annotations)

shared_total <- aggregate(
  list(Total_Cells = rep(1L, nrow(metadata_base))),
  by = list(bin_id = metadata_base$bin_id),
  FUN = sum
)

all_combinations <- expand.grid(
  bin_id = seq_len(n_celltype_bins),
  final_annotations = celltype_order,
  stringsAsFactors = FALSE
)

shared_composition <- merge(
  all_combinations,
  shared_counts,
  by = c("bin_id", "final_annotations"),
  all.x = TRUE
)
shared_composition$n[is.na(shared_composition$n)] <- 0
shared_composition <- merge(
  shared_composition,
  shared_total,
  by = "bin_id",
  all.x = TRUE
)
shared_composition$Pseudotime <- bin_midpoints[shared_composition$bin_id]
shared_composition$Proportion <- (
  shared_composition$n / shared_composition$Total_Cells
)
shared_composition$final_annotations <- factor(
  shared_composition$final_annotations,
  levels = celltype_order
)

p_composition <- ggplot(
  shared_composition,
  aes(x = Pseudotime, y = Proportion, fill = final_annotations)
) +
  geom_col(
    width = diff(celltype_breaks)[1] * 0.9,
    position = "stack"
  ) +
  scale_fill_manual(values = celltype_colours, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    expand = c(0, 0)
  ) +
  scale_x_continuous(
    limits = range(metadata_base$Pseudotime),
    expand = c(0, 0)
  ) +
  labs(
    title = "Cell-type composition",
    x = "Pseudotime",
    y = "Proportion of cells",
    fill = "Cell type"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

# 7. SHARED TOTAL CELL COUNTS PLOT (GENERATED ONCE)
total_bin_data <- data.frame(
  bin_id = seq_len(n_celltype_bins),
  Total_Cells = as.integer(table(factor(
    metadata_base$bin_id,
    levels = seq_len(n_celltype_bins)
  )))
)
total_bin_data$Pseudotime <- bin_midpoints[total_bin_data$bin_id]

p_counts <- ggplot(
  total_bin_data,
  aes(x = Pseudotime, y = Total_Cells)
) +
  geom_col(
    width = diff(celltype_breaks)[1] * 0.9,
    fill = "#3F83B8"
  ) +
  scale_x_continuous(
    limits = range(metadata_base$Pseudotime),
    expand = c(0, 0)
  ) +
  labs(
    title = "Total cells per pseudotime bin",
    x = "Pseudotime",
    y = "Number of cells"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

shared_composition_counts <- gridExtra::arrangeGrob(
  p_composition,
  p_counts,
  ncol = 1,
  heights = c(1.15, 0.85),
  top = textGrob(
    "Fibroblast composition and cell abundance across pseudotime",
    gp = gpar(fontsize = 16, fontface = "bold")
  )
)

ggsave(
  file.path(shared_dir, "shared_cell_composition_and_counts.png"),
  shared_composition_counts,
  width = 11,
  height = 9,
  dpi = 300
)
write.csv(
  shared_composition,
  file.path(shared_dir, "shared_celltype_composition_30_bins.csv"),
  row.names = FALSE
)
write.csv(
  total_bin_data,
  file.path(shared_dir, "shared_total_cells_per_bin.csv"),
  row.names = FALSE
)

cat("\nSaved shared composition and count plots once in: ", shared_dir, "\n", sep = "")

# 8. SIGNATURE-SPECIFIC ANALYSIS FUNCTION
run_signature_analysis <- function(signature_column) {
  display_name <- unname(signature_labels[signature_column])
  safe_name <- make_safe_name(display_name)
  signature_dir <- file.path(output_dir, safe_name)
  dir.create(signature_dir, recursive = TRUE, showWarnings = FALSE)

  cat("\nAnalysing: ", display_name, " [", signature_column, "]\n", sep = "")

  metadata <- metadata_base
  metadata$Activity_score <- as.numeric(metadata[[signature_column]])

  # 8A. DDRTree activity map
  p_tree <- plot_cell_trajectory(
    cds,
    color_by = signature_column,
    cell_size = 1.2
  ) +
    scale_color_gradientn(
      colours = activity_colours,
      name = paste0(display_name, "\nUCell score")
    ) +
    labs(
      title = paste0(display_name, " activity across the neonatal fibroblast trajectory"),
      subtitle = "State 3-rooted Monocle2 DDRTree",
      x = "DDRTree component 1",
      y = "DDRTree component 2"
    ) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5),
      legend.title = element_text(face = "bold")
    )

  ggsave(
    file.path(signature_dir, paste0("01_", safe_name, "_DDRTree_activity.png")),
    p_tree,
    width = 10,
    height = 8,
    dpi = 300
  )

  # 8B. Overall binned activity and weighted LOESS
  overall_breaks <- seq(
    min(metadata$Pseudotime),
    max(metadata$Pseudotime),
    length.out = n_overall_bins + 1
  )
  metadata$overall_bin <- cut(
    metadata$Pseudotime,
    breaks = overall_breaks,
    include.lowest = TRUE,
    labels = FALSE
  )

  overall_summary <- aggregate(
    Activity_score ~ overall_bin,
    data = metadata,
    FUN = mean
  )
  overall_counts <- aggregate(
    Activity_score ~ overall_bin,
    data = metadata,
    FUN = length
  )
  colnames(overall_counts)[2] <- "n"
  overall_summary <- merge(
    overall_summary,
    overall_counts,
    by = "overall_bin"
  )
  overall_summary$Pseudotime <- vapply(
    overall_summary$overall_bin,
    function(i) mean(overall_breaks[c(i, i + 1)]),
    numeric(1)
  )
  overall_summary <- overall_summary[order(overall_summary$Pseudotime), ]

  write.csv(
    overall_summary,
    file.path(signature_dir, paste0(safe_name, "_overall_binned_scores.csv")),
    row.names = FALSE
  )

  p_overall <- ggplot(
    overall_summary,
    aes(x = Pseudotime, y = Activity_score, weight = n)
  ) +
    geom_smooth(
      method = "loess",
      formula = y ~ x,
      span = loess_span,
      se = TRUE,
      colour = "#08519C",
      fill = "#9ECAE1",
      linewidth = 1.3
    ) +
    labs(
      title = paste0(display_name, " activity across pseudotime"),
      subtitle = paste0(
        "Weighted LOESS fitted to ",
        n_overall_bins,
        " binned mean UCell scores"
      ),
      x = "Pseudotime",
      y = paste0("Mean ", display_name, " UCell score")
    ) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )

  ggsave(
    file.path(signature_dir, paste0("02_", safe_name, "_overall_weighted_LOESS.png")),
    p_overall,
    width = 8,
    height = 6,
    dpi = 300
  )

  # 8C. Cell-type means and weighted contributions.
  celltype_means <- aggregate(
    Activity_score ~ bin_id + final_annotations,
    data = metadata,
    FUN = mean
  )
  colnames(celltype_means)[3] <- "Mean_UCell"

  signature_summary <- merge(
    shared_composition,
    celltype_means,
    by = c("bin_id", "final_annotations"),
    all.x = TRUE
  )

  signature_summary$Contribution <- ifelse(
    signature_summary$n > 0,
    signature_summary$Proportion * signature_summary$Mean_UCell,
    0
  )
  signature_summary$final_annotations <- factor(
    signature_summary$final_annotations,
    levels = celltype_order
  )
  signature_summary <- signature_summary[
    order(signature_summary$bin_id, signature_summary$final_annotations),
  ]

  write.csv(
    signature_summary,
    file.path(signature_dir, paste0(safe_name, "_celltype_binned_summary.csv")),
    row.names = FALSE
  )

  # Validate that summed weighted contributions reconstruct the overall
  # mean score in each bin (subject to numerical precision).
  contribution_check <- aggregate(
    Contribution ~ bin_id,
    data = signature_summary,
    FUN = sum
  )
  overall_check <- aggregate(
    Activity_score ~ bin_id,
    data = metadata,
    FUN = mean
  )
  contribution_check <- merge(
    contribution_check,
    overall_check,
    by = "bin_id"
  )
  contribution_check$Difference <- (
    contribution_check$Contribution - contribution_check$Activity_score
  )
  max_difference <- max(abs(contribution_check$Difference), na.rm = TRUE)

  write.csv(
    contribution_check,
    file.path(signature_dir, paste0(safe_name, "_contribution_validation.csv")),
    row.names = FALSE
  )
  cat("Maximum contribution validation difference: ", max_difference, "\n", sep = "")

  # 8D. Cell-type-specific activity plot.
  p_activity <- ggplot(
    metadata,
    aes(
      x = Pseudotime,
      y = Activity_score,
      colour = final_annotations
    )
  ) +
    geom_smooth(
      method = "loess",
      formula = y ~ x,
      span = loess_span,
      se = FALSE,
      linewidth = 1.15
    ) +
    scale_colour_manual(values = celltype_colours, drop = FALSE) +
    labs(
      title = "Cell-type-specific pathway activity",
      x = "Pseudotime",
      y = paste0(display_name, " UCell score"),
      colour = "Fibroblast population"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "bottom"
    )

  # 8E. Weighted contribution plot.
  p_contribution <- ggplot(
    signature_summary,
    aes(
      x = Pseudotime,
      y = Contribution,
      colour = final_annotations,
      group = final_annotations
    )
  ) +
    geom_smooth(
      method = "loess",
      formula = y ~ x,
      span = loess_span,
      se = FALSE,
      linewidth = 1.15
    ) +
    scale_colour_manual(values = celltype_colours, drop = FALSE) +
    labs(
      title = "Weighted contribution to overall activity",
      x = "Pseudotime",
      y = paste0("Weighted ", display_name, " contribution"),
      colour = "Fibroblast population"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "bottom"
    )

  # Combine only signature-specific plots. Shared composition/count plots
  # are intentionally not repeated for each pathway.
  activity_contribution_figure <- gridExtra::arrangeGrob(
    p_activity,
    p_contribution,
    ncol = 1,
    heights = c(1, 1),
    top = textGrob(
      paste0("Cell-type activity and contributions: ", display_name),
      gp = gpar(fontsize = 16, fontface = "bold")
    )
  )

  ggsave(
    file.path(
      signature_dir,
      paste0("03_", safe_name, "_celltype_activity_and_contribution.png")
    ),
    activity_contribution_figure,
    width = 11,
    height = 9,
    dpi = 300
  )

  cat(
    "Completed: ", display_name,
    " | original column: ", signature_column,
    " | cells: ", nrow(metadata),
    " | output: ", signature_dir, "\n",
    sep = ""
  )

  invisible(max_difference)
}

# 9. RUN ALL NON-NMF UCELL SIGNATURES
for (signature_column in pathway_ucell_columns) {
  run_signature_analysis(signature_column)
}

# 10. RUN SUMMARY
run_summary <- data.frame(
  signature_column = pathway_ucell_columns,
  display_name = unname(signature_labels[pathway_ucell_columns]),
  output_folder = vapply(
    pathway_ucell_columns,
    function(x) make_safe_name(unname(signature_labels[x])),
    character(1)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  run_summary,
  file.path(output_dir, "all_signatures_run_summary.csv"),
  row.names = FALSE
)

cat("\n====================================================\n")
cat("ALL NEONATAL NON-NMF UCELL ANALYSES COMPLETE\n")
cat("Shared composition and cell-count plots generated once.\n")
cat("Signature-specific activity and contribution plots generated separately.\n")
cat("Short display names used for figures and output folders.\n")
cat("Output directory: ", output_dir, "\n", sep = "")
cat("====================================================\n")
