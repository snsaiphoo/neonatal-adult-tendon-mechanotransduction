#!/usr/bin/env Rscript

# ============================================================
# 23_adult_fibroblast_full_DDRTree_NMF.R
#
# Full-trajectory DDRTree visualisation of the 12 focused NMF
# module UCell scores in the adult fibroblast Monocle2 analysis.
#
# Unlike the branch-highlight plots, each figure colours ALL
# trajectory cells by module score on the complete DDRTree.
#
# Run from: monocle_v1/adult_final
# ============================================================

suppressPackageStartupMessages({
  library(SeuratObject)
  library(monocle)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
})

# ----------------------------
# 1. File paths and settings
# ----------------------------

cds_file <- file.path(
  "monocle2_output", "fibroblast_focus",
  "adult_fibro_cds_root_state1.rds"
)

seurat_file <- "adult_trajectory_refined.rds"

branch_file <- file.path(
  "figures", "adult_branch_analysis",
  "adult_fibroblast_branch_assignments.csv"
)

output_dir <- file.path("figures", "adult_full_DDRTree_NMF")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Focused 12 modules, in the agreed original Figure 5 order.
module_ids <- c("Q", "E", "D", "G", "W", "M",
                "B", "Z", "X", "C", "F", "L")

module_cols <- paste0("Module_", module_ids, "_UCell")
module_labels <- paste0("Module ", module_ids)

# Purple-to-orange plasma gradient matching the previously
# approved adult fibroblast DDRTree activity figures.

background_colour <- "grey82"
graph_colour <- "grey25"

# ----------------------------
# 2. Validate input files
# ----------------------------

required_files <- c(cds_file, seurat_file, branch_file)
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "The following required files were not found:\n",
    paste(missing_files, collapse = "\n"),
    "\n\nRun this script from the adult_final directory."
  )
}

message("Loading Monocle2 CDS...")
cds <- readRDS(cds_file)

message("Loading Seurat object...")
seurat_obj <- readRDS(seurat_file)

message("Loading existing branch assignments...")
branch_df <- read_csv(branch_file, show_col_types = FALSE)

# ----------------------------
# 3. Validate metadata columns
# ----------------------------

meta <- seurat_obj@meta.data

missing_modules <- setdiff(module_cols, colnames(meta))
if (length(missing_modules) > 0) {
  stop(
    "Missing expected NMF module score columns in Seurat metadata:\n",
    paste(missing_modules, collapse = ", ")
  )
}

required_branch_cols <- c(
  "cell", "graph_region", "final_annotations",
  "condition", "pseudotime"
)

missing_branch_cols <- setdiff(required_branch_cols, colnames(branch_df))
if (length(missing_branch_cols) > 0) {
  stop(
    "Missing expected columns in branch assignment CSV:\n",
    paste(missing_branch_cols, collapse = ", ")
  )
}

if (is.null(rownames(meta)) || anyDuplicated(rownames(meta))) {
  stop("Seurat metadata row names must be present and unique.")
}

if (anyDuplicated(branch_df$cell)) {
  stop("Branch assignment file contains duplicated cell barcodes.")
}

# ----------------------------
# 4. Extract DDRTree cell coordinates
# ----------------------------

message("Extracting DDRTree cell coordinates...")

cell_coords <- as.data.frame(t(monocle::reducedDimS(cds)))
cell_coords$cell <- rownames(cell_coords)

if (ncol(cell_coords) < 3) {
  stop("Could not identify two DDRTree dimensions from reducedDimS(cds).")
}

colnames(cell_coords)[1:2] <- c("DDRTree1", "DDRTree2")

cell_coords <- cell_coords %>%
  select(cell, DDRTree1, DDRTree2)

if (anyDuplicated(cell_coords$cell)) {
  stop("Duplicated cell names found in Monocle2 DDRTree coordinates.")
}

# ----------------------------
# 5. Match module scores and annotations
# ----------------------------

trajectory_cells <- cell_coords$cell
missing_seurat <- setdiff(trajectory_cells, rownames(meta))

if (length(missing_seurat) > 0) {
  stop(
    length(missing_seurat),
    " trajectory cells were not found in the Seurat object. ",
    "Stopping rather than silently dropping cells."
  )
}

missing_branch <- setdiff(trajectory_cells, branch_df$cell)

if (length(missing_branch) > 0) {
  stop(
    length(missing_branch),
    " trajectory cells were not found in the branch assignment file."
  )
}

meta_use <- meta[trajectory_cells, , drop = FALSE]

score_df <- meta_use %>%
  rownames_to_column("cell") %>%
  select(cell, all_of(module_cols))

plot_df <- cell_coords %>%
  left_join(
    branch_df %>%
      select(cell, graph_region, final_annotations, condition, pseudotime),
    by = "cell"
  ) %>%
  left_join(score_df, by = "cell")

if (nrow(plot_df) != nrow(cell_coords)) {
  stop("Unexpected change in trajectory cell count after metadata joins.")
}

for (module_col in module_cols) {
  if (all(is.na(plot_df[[module_col]]))) {
    stop("All values are missing for ", module_col)
  }
  if (anyNA(plot_df[[module_col]])) {
    stop("Missing values found for ", module_col,
         "; expected a score for every trajectory cell.")
  }
}

message("Matched ", nrow(plot_df), " trajectory cells.")
message("All 12 focused module scores are present.")

# Save the matched data used for plotting.
write_csv(
  plot_df,
  file.path(output_dir, "adult_full_DDRTree_NMF_plot_data.csv")
)

# ----------------------------
# 6. Extract principal graph edges
# ----------------------------

message("Extracting Monocle2 principal graph...")

mst <- cds@minSpanningTree
if (is.null(mst)) {
  stop("cds@minSpanningTree is empty.")
}

edge_matrix <- igraph::as_edgelist(mst, names = TRUE)

if (nrow(edge_matrix) == 0) {
  stop("No edges found in the Monocle2 principal graph.")
}

graph_coords <- as.data.frame(t(monocle::reducedDimK(cds)))
graph_coords$vertex <- rownames(graph_coords)

if (ncol(graph_coords) < 3) {
  stop("Could not identify two principal graph dimensions.")
}

colnames(graph_coords)[1:2] <- c("DDRTree1", "DDRTree2")
graph_coords <- graph_coords %>%
  select(vertex, DDRTree1, DDRTree2)

missing_vertices <- setdiff(
  unique(as.vector(edge_matrix)),
  graph_coords$vertex
)

if (length(missing_vertices) > 0) {
  stop(
    "Could not match all principal graph vertices to reducedDimK(cds):\n",
    paste(missing_vertices, collapse = ", ")
  )
}

edge_df <- tibble(
  vertex1 = edge_matrix[, 1],
  vertex2 = edge_matrix[, 2]
) %>%
  left_join(
    graph_coords %>%
      rename(vertex1 = vertex,
             x = DDRTree1,
             y = DDRTree2),
    by = "vertex1"
  ) %>%
  left_join(
    graph_coords %>%
      rename(vertex2 = vertex,
             xend = DDRTree1,
             yend = DDRTree2),
    by = "vertex2"
  )

if (anyNA(edge_df$x) || anyNA(edge_df$y) ||
    anyNA(edge_df$xend) || anyNA(edge_df$yend)) {
  stop("Missing graph coordinates after matching principal graph edges.")
}

# Save graph coordinates and edges for reproducibility.
write_csv(
  graph_coords,
  file.path(output_dir, "adult_DDRTree_principal_graph_vertices.csv")
)
write_csv(
  edge_df,
  file.path(output_dir, "adult_DDRTree_principal_graph_edges.csv")
)

# ----------------------------
# 7. Create full-trajectory plots
# ----------------------------

# Identify DDRTree branch points from graph topology. The two branch
# points are labelled 1 and 2 from left to right, matching the existing
# mechanotransduction DDRTree figures.
graph_degree <- igraph::degree(mst)
branch_vertex_names <- names(graph_degree)[graph_degree > 2]
branch_points <- graph_coords %>%
  filter(vertex %in% branch_vertex_names) %>%
  arrange(DDRTree1) %>%
  mutate(branch_label = as.character(row_number()))

if (nrow(branch_points) == 0) {
  warning("No degree > 2 branch vertices detected; plots will omit numbered branch points.")
} else if (nrow(branch_points) != 2) {
  warning(
    "Detected ", nrow(branch_points),
    " branch vertices (expected 2). All detected vertices will be labelled."
  )
}

make_full_trajectory_plot <- function(score_column, module_label) {

  plot_data <- plot_df %>%
    mutate(activity_score = as.numeric(.data[[score_column]]))

  if (any(!is.finite(plot_data$DDRTree1)) ||
      any(!is.finite(plot_data$DDRTree2)) ||
      any(!is.finite(plot_data$activity_score))) {
    stop("Non-finite coordinates or scores found for ", score_column)
  }

  p <- ggplot() +
    # All trajectory cells are coloured by the selected module score.
    geom_point(
      data = plot_data,
      aes(x = DDRTree1, y = DDRTree2, colour = activity_score),
      size = 1.2,
      alpha = 0.95
    ) +
    # Overlay the existing Monocle2 principal graph.
    geom_segment(
      data = edge_df,
      aes(x = x, y = y, xend = xend, yend = yend),
      inherit.aes = FALSE,
      colour = "black",
      linewidth = 0.65,
      lineend = "round"
    ) +
    # Number the two branch points as in the mechanotransduction plots.
    {if (nrow(branch_points) > 0) geom_point(
      data = branch_points,
      aes(x = DDRTree1, y = DDRTree2),
      inherit.aes = FALSE,
      shape = 21,
      size = 5.2,
      stroke = 0.5,
      fill = "black",
      colour = "black"
    )} +
    {if (nrow(branch_points) > 0) geom_text(
      data = branch_points,
      aes(x = DDRTree1, y = DDRTree2, label = branch_label),
      inherit.aes = FALSE,
      colour = "white",
      size = 3.2,
      fontface = "bold"
    )} +
    scale_colour_viridis_c(
      option = "plasma",
      name = paste0(module_label, "\nUCell score")
    ) +
    labs(
      title = paste0(module_label, " activity across the adult fibroblast trajectory"),
      subtitle = "State 1-rooted Monocle2 DDRTree",
      x = "DDRTree component 1",
      y = "DDRTree component 2"
    ) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      plot.subtitle = element_text(hjust = 0.5, size = 13),
      legend.title = element_text(face = "bold", size = 11),
      legend.text = element_text(size = 10),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.position = "right"
    )

  return(p)
}

message("Generating full-trajectory plots...")

plot_list <- vector("list", length(module_cols))
names(plot_list) <- module_ids

for (i in seq_along(module_cols)) {

  module_id <- module_ids[i]
  module_col <- module_cols[i]
  module_label <- module_labels[i]

  p <- make_full_trajectory_plot(module_col, module_label)
  plot_list[[module_id]] <- p

  output_file <- file.path(
    output_dir,
    paste0("adult_full_DDRTree_Module_", module_id, ".png")
  )

  ggsave(
    filename = output_file,
    plot = p,
    width = 10,
    height = 8,
    dpi = 300,
    bg = "white"
  )

  message("Saved: ", output_file)
}

# ----------------------------
# 8. Save a multi-page PDF
# ----------------------------

pdf_file <- file.path(
  output_dir,
  "adult_full_DDRTree_all_12_NMF_modules.pdf"
)

grDevices::pdf(
  file = pdf_file,
  width = 10,
  height = 8,
  onefile = TRUE
)

for (module_id in module_ids) {
  print(plot_list[[module_id]])
}

grDevices::dev.off()

# ----------------------------
# 9. Save descriptive score summaries
# ----------------------------

summary_long <- plot_df %>%
  select(
    cell, graph_region, final_annotations,
    condition, pseudotime, all_of(module_cols)
  ) %>%
  pivot_longer(
    cols = all_of(module_cols),
    names_to = "module",
    values_to = "UCell_score"
  ) %>%
  mutate(
    module = factor(
      module,
      levels = module_cols,
      labels = module_labels
    )
  )

region_summary <- summary_long %>%
  group_by(module, graph_region) %>%
  summarise(
    n = sum(!is.na(UCell_score)),
    mean = mean(UCell_score, na.rm = TRUE),
    median = median(UCell_score, na.rm = TRUE),
    sd = sd(UCell_score, na.rm = TRUE),
    .groups = "drop"
  )

celltype_region_summary <- summary_long %>%
  group_by(module, final_annotations, graph_region) %>%
  summarise(
    n = sum(!is.na(UCell_score)),
    mean = mean(UCell_score, na.rm = TRUE),
    median = median(UCell_score, na.rm = TRUE),
    sd = sd(UCell_score, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  region_summary,
  file.path(output_dir, "adult_NMF_module_scores_by_graph_region.csv")
)

write_csv(
  celltype_region_summary,
  file.path(output_dir, "adult_NMF_module_scores_by_celltype_and_region.csv")
)

# ----------------------------
# 10. Completion report
# ----------------------------

message("\n============================================================")
message("Full-trajectory NMF DDRTree plotting complete.")
message("Trajectory cells: ", nrow(plot_df))
message("Focused modules: ", paste(module_ids, collapse = ", "))
message("Principal graph edges: ", nrow(edge_df))
message("Output directory: ", output_dir)
message("Individual PNGs: 12")
message("Combined multi-page PDF: ", pdf_file)
message("============================================================")

