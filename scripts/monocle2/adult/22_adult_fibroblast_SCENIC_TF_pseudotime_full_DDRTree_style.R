#!/usr/bin/env Rscript

# ============================================================
# 24_adult_fibroblast_SCENIC_TF_pseudotime.R
# Adult fibroblast pySCENIC regulon activity across the existing
# Monocle2 DDRTree trajectory and pseudotime.
#
# Uses existing:
#   - State 1-rooted Monocle2 CDS
#   - Graph-region assignments
#   - SCENIC regulon AUC metadata in Seurat object
#
# Does NOT rebuild DDRTree, recalculate SCENIC, or reassign branches.
# Run from: monocle_v1/adult_final
# ============================================================

suppressPackageStartupMessages({
  library(SeuratObject)
  library(monocle)
  library(igraph)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
})

# ----------------------------
# 1. Paths and analysis settings
# ----------------------------
cds_file <- file.path("monocle2_output", "fibroblast_focus",
                      "adult_fibro_cds_root_state1.rds")
seurat_file <- "adult_trajectory_refined.rds"
branch_file <- file.path("figures", "adult_branch_analysis",
                         "adult_fibroblast_branch_assignments.csv")
output_root <- file.path("figures", "adult_SCENIC_TF_pseudotime")
primary_dir <- file.path(output_root, "primary_TFs")
exploratory_dir <- file.path(output_root, "exploratory_TFs")
dir.create(primary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(exploratory_dir, recursive = TRUE, showWarnings = FALSE)

# Four primary and three exploratory candidates agreed for this analysis.
tf_groups <- list(
  primary = c("Dbp", "Foxp1", "Hif1a", "Runx1"),
  exploratory = c("Atf4", "Egr1", "Fos")
)
tf_labels <- c(
  Dbp = "DBP", Foxp1 = "FOXP1", Hif1a = "HIF1A", Runx1 = "RUNX1",
  Atf4 = "ATF4", Egr1 = "EGR1", Fos = "FOS"
)
region_levels <- c("Shared trunk", "Branch point", "Y_24_arm",
                   "Y_29_arm", "Y_43_arm", "Y_107_arm")

# ----------------------------
# 2. Validate and load inputs
# ----------------------------
required_files <- c(cds_file, seurat_file, branch_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing required input file(s):\n", paste(missing_files, collapse = "\n"),
       "\nRun this script from the adult_final directory.")
}

message("Loading existing Monocle2 CDS...")
cds <- readRDS(cds_file)
message("Loading Seurat object...")
seurat_obj <- readRDS(seurat_file)
meta <- seurat_obj@meta.data
message("Loading existing branch assignments...")
branch_df <- read_csv(branch_file, show_col_types = FALSE)

required_branch_cols <- c("cell", "graph_region", "final_annotations",
                          "condition", "pseudotime")
missing_branch_cols <- setdiff(required_branch_cols, colnames(branch_df))
if (length(missing_branch_cols)) {
  stop("Missing branch assignment columns: ", paste(missing_branch_cols, collapse = ", "))
}
if (anyDuplicated(rownames(meta))) stop("Duplicated Seurat cell names.")
if (anyDuplicated(branch_df$cell)) stop("Duplicated cell barcodes in branch file.")

# Resolve actual metadata names by prefix. The source column names may
# include suffixes identifying the regulon/network version.
tf_cols <- vapply(names(tf_labels), function(tf) {
  hits <- grep(paste0("^SCENIC_", tf, "($|[._])"), colnames(meta),
               value = TRUE, ignore.case = TRUE)
  if (length(hits) != 1) {
    stop("Expected exactly one SCENIC metadata column for ", tf,
         "; found: ", ifelse(length(hits), paste(hits, collapse = ", "), "none"))
  }
  hits
}, character(1))

message("Resolved SCENIC metadata columns:")
for (tf in names(tf_cols)) message("  ", tf_labels[[tf]], " = ", tf_cols[[tf]])

# ----------------------------
# 3. Extract DDRTree cell and graph coordinates
# ----------------------------
message("Extracting DDRTree cell coordinates...")
cell_coords <- as.data.frame(t(monocle::reducedDimS(cds)))
cell_coords$cell <- rownames(cell_coords)
if (ncol(cell_coords) < 3) stop("Could not extract two DDRTree dimensions.")
colnames(cell_coords)[1:2] <- c("DDRTree1", "DDRTree2")
cell_coords <- cell_coords %>% select(cell, DDRTree1, DDRTree2)
if (anyDuplicated(cell_coords$cell)) stop("Duplicated DDRTree cell names.")

message("Extracting Monocle2 principal graph...")
mst <- cds@minSpanningTree
if (is.null(mst)) stop("cds@minSpanningTree is empty.")
edge_matrix <- igraph::as_edgelist(mst, names = TRUE)
if (!nrow(edge_matrix)) stop("No edges found in Monocle2 principal graph.")

graph_coords <- as.data.frame(t(monocle::reducedDimK(cds)))
graph_coords$vertex <- rownames(graph_coords)
if (ncol(graph_coords) < 3) stop("Could not extract two graph dimensions.")
colnames(graph_coords)[1:2] <- c("DDRTree1", "DDRTree2")
graph_coords <- graph_coords %>% select(vertex, DDRTree1, DDRTree2)
missing_vertices <- setdiff(unique(as.vector(edge_matrix)), graph_coords$vertex)
if (length(missing_vertices)) {
  stop("Could not match graph vertices to reducedDimK coordinates: ",
       paste(missing_vertices, collapse = ", "))
}
edge_df <- tibble(vertex1 = edge_matrix[, 1], vertex2 = edge_matrix[, 2]) %>%
  left_join(graph_coords %>% rename(vertex1 = vertex, x = DDRTree1,
                                    y = DDRTree2), by = "vertex1") %>%
  left_join(graph_coords %>% rename(vertex2 = vertex, xend = DDRTree1,
                                    yend = DDRTree2), by = "vertex2")
if (anyNA(edge_df)) stop("Missing coordinates in principal graph edge table.")

# ----------------------------
# 4. Match cells, regulon scores and branch metadata
# ----------------------------
trajectory_cells <- cell_coords$cell
if (length(trajectory_cells) != 3022) {
  warning("Expected 3,022 trajectory cells; found ", length(trajectory_cells), ".")
}
missing_seurat <- setdiff(trajectory_cells, rownames(meta))
missing_branch <- setdiff(trajectory_cells, branch_df$cell)
if (length(missing_seurat)) stop(length(missing_seurat), " trajectory cells missing from Seurat metadata.")
if (length(missing_branch)) stop(length(missing_branch), " trajectory cells missing from branch assignments.")

score_df <- meta[trajectory_cells, unname(tf_cols), drop = FALSE] %>%
  rownames_to_column("cell")
names(score_df)[match(unname(tf_cols), names(score_df))] <- paste0("SCENIC_", names(tf_cols))
branch_use <- branch_df %>%
  select(cell, graph_region, final_annotations, condition, pseudotime)
plot_df <- cell_coords %>%
  left_join(branch_use, by = "cell") %>%
  left_join(score_df, by = "cell")
if (nrow(plot_df) != nrow(cell_coords)) stop("Cell count changed during joins.")
if (anyNA(plot_df$graph_region)) stop("Some cells lack graph-region assignments.")
unknown_regions <- setdiff(unique(plot_df$graph_region), region_levels)
if (length(unknown_regions)) stop("Unexpected graph region(s): ", paste(unknown_regions, collapse = ", "))
plot_df <- plot_df %>% mutate(graph_region = factor(graph_region, levels = region_levels))
score_cols <- paste0("SCENIC_", names(tf_cols))
for (sc in score_cols) if (anyNA(plot_df[[sc]])) stop("Missing regulon scores in ", sc)

write_csv(plot_df, file.path(output_root, "adult_SCENIC_TF_matched_plot_data.csv"))
write_csv(graph_coords, file.path(output_root, "adult_SCENIC_TF_graph_vertices.csv"))
write_csv(edge_df, file.path(output_root, "adult_SCENIC_TF_graph_edges.csv"))

# ----------------------------
# 5. Long-format scores and descriptive summaries
# ----------------------------
long_df <- plot_df %>%
  select(cell, DDRTree1, DDRTree2, graph_region, final_annotations,
         condition, pseudotime, all_of(score_cols)) %>%
  pivot_longer(cols = all_of(score_cols), names_to = "tf_col",
               values_to = "regulon_AUC") %>%
  mutate(
    tf_id = sub("^SCENIC_", "", tf_col),
    tf = factor(tf_id, levels = names(tf_labels), labels = unname(tf_labels)),
    analysis_group = if_else(tf_id %in% tf_groups$primary, "Primary", "Exploratory")
  )

summary_region <- long_df %>%
  group_by(analysis_group, tf, graph_region) %>%
  summarise(n = sum(!is.na(regulon_AUC)),
            mean = mean(regulon_AUC, na.rm = TRUE),
            median = median(regulon_AUC, na.rm = TRUE),
            sd = sd(regulon_AUC, na.rm = TRUE),
            min = min(regulon_AUC, na.rm = TRUE),
            max = max(regulon_AUC, na.rm = TRUE), .groups = "drop")
summary_celltype <- long_df %>%
  group_by(analysis_group, tf, final_annotations, graph_region) %>%
  summarise(n = sum(!is.na(regulon_AUC)),
            mean = mean(regulon_AUC, na.rm = TRUE),
            median = median(regulon_AUC, na.rm = TRUE),
            sd = sd(regulon_AUC, na.rm = TRUE), .groups = "drop")
write_csv(summary_region, file.path(output_root, "adult_SCENIC_TF_scores_by_graph_region.csv"))
write_csv(summary_celltype, file.path(output_root, "adult_SCENIC_TF_scores_by_celltype_and_region.csv"))

# ----------------------------
# 6. Standardized full DDRTree regulon overlays
# EXACT plotting structure from 23_adult_fibroblast_full_DDRTree_NMF.R:
# coloured trajectory cells, black principal graph edges, and numbered
# black branch-point markers. Keep the 10 x 8 aspect ratio.
# ----------------------------

graph_degree <- igraph::degree(mst)
branch_vertex_names <- names(graph_degree)[graph_degree > 2]
branch_points <- graph_coords %>%
  filter(vertex %in% branch_vertex_names) %>%
  arrange(DDRTree1) %>%
  mutate(branch_label = as.character(row_number()))

if (nrow(branch_points) == 0) {
  warning("No degree > 2 branch vertices detected; plots will omit numbered branch points.")
} else if (nrow(branch_points) != 2) {
  warning("Detected ", nrow(branch_points),
          " branch vertices (expected 2). All detected vertices will be labelled.")
}

make_full_trajectory_plot <- function(score_column, tf_label) {

  plot_data <- plot_df %>%
    mutate(activity_score = as.numeric(.data[[score_column]]))

  if (any(!is.finite(plot_data$DDRTree1)) ||
      any(!is.finite(plot_data$DDRTree2)) ||
      any(!is.finite(plot_data$activity_score))) {
    stop("Non-finite coordinates or scores found for ", score_column)
  }

  p <- ggplot() +
    # All trajectory cells are coloured by the selected regulon AUC.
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
    # Number branch points exactly as in the full DDRTree NMF figures.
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
      name = paste0(tf_label, "\nRegulon AUC")
    ) +
    labs(
      title = paste0(tf_label, " regulon activity across adult fibroblast trajectory"),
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

# ----------------------------
# 7. Branch-specific DDRTree regulon overlays
# Exact plotting implementation from 22_adult_fibroblast_branch_NMF.R.
# Six panels: Shared trunk, Branch point, Y_24_arm, Y_29_arm,
# Y_43_arm, and Y_107_arm. Grey cells show the full trajectory;
# highlighted cells are coloured by regulon AUC.
# ----------------------------
make_branch_overlay <- function(score_col, tf_label) {
  cell_panel_data <- plot_df %>%
    select(cell, DDRTree1, DDRTree2, graph_region, all_of(score_col))
  names(cell_panel_data)[names(cell_panel_data) == score_col] <- "score"
  cell_panel_data$graph_region <- factor(cell_panel_data$graph_region,
                                          levels = region_levels)

  # Repeat the complete trajectory background in each graph-region facet.
  panel_data <- tidyr::crossing(
    cell_panel_data,
    panel_region = factor(region_levels, levels = region_levels)
  )
  highlight_data <- panel_data %>%
    filter(as.character(graph_region) == as.character(panel_region))

  ggplot() +
    geom_point(data = panel_data,
               aes(DDRTree1, DDRTree2),
               colour = "grey85", size = 0.55, alpha = 0.55) +
    geom_segment(data = edge_df,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 inherit.aes = FALSE, colour = "grey25", linewidth = 0.35) +
    geom_point(data = graph_coords,
               aes(DDRTree1, DDRTree2),
               inherit.aes = FALSE, shape = 21, size = 0.9,
               stroke = 0.2, fill = "white", colour = "grey25") +
    geom_point(data = highlight_data,
               aes(DDRTree1, DDRTree2, colour = score),
               size = 0.8, alpha = 0.95) +
    facet_wrap(~ panel_region, ncol = 2, drop = FALSE) +
    ggplot2::scale_colour_viridis_c(option = "plasma", name = paste0(tf_label, "\nRegulon AUC")) +
    coord_equal() +
    labs(title = paste0(tf_label,
                        " regulon activity across adult fibroblast graph regions"),
         subtitle = "Each panel highlights cells assigned to that graph region; remaining cells are grey",
         x = "DDRTree component 1", y = "DDRTree component 2") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0),
      plot.subtitle = element_text(size = 10, hjust = 0),
      strip.text = element_text(face = "bold", size = 10),
      strip.background = element_rect(fill = "grey95", colour = "grey35",
                                      linewidth = 0.35),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 10),
      legend.text = element_text(size = 9),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 9),
      plot.margin = margin(8, 12, 8, 8)
    )
}

# ----------------------------
# 8. Pseudotime plots, stratified by graph region
# No pooled LOESS is fitted. Individual cells remain visible.
# Each TF retains its own AUC y-axis range.
# ----------------------------
make_pseudotime_plot <- function(data, group_label) {
  ggplot(data, aes(x = pseudotime, y = regulon_AUC)) +
    geom_point(aes(colour = regulon_AUC), size = 0.45, alpha = 0.65) +
    facet_grid(tf ~ graph_region, scales = "free_y", drop = FALSE) +
    ggplot2::scale_colour_viridis_c(option = "plasma", name = "Regulon\nAUC") +
    labs(title = paste0(group_label, " TF regulon activity across adult pseudotime"),
         subtitle = "Cell-level regulon AUC scores shown by graph region; no pooled trend is fitted",
         x = "Monocle2 pseudotime", y = "pySCENIC regulon AUC") +
    theme_classic(base_size = 8) +
    theme(plot.title = element_text(face = "bold", size = 13),
          plot.subtitle = element_text(size = 9),
          strip.text = element_text(face = "bold", size = 7),
          axis.text.x = element_text(size = 6),
          axis.text.y = element_text(size = 6),
          axis.title = element_text(size = 9),
          legend.position = "right",
          plot.margin = margin(8, 10, 8, 8))
}

# ----------------------------
# 9. Generate primary and exploratory outputs separately
# ----------------------------
for (group_name in names(tf_groups)) {
  group_tfs <- tf_groups[[group_name]]
  group_label <- if (group_name == "primary") "Primary" else "Exploratory"
  out_dir <- if (group_name == "primary") primary_dir else exploratory_dir
  group_data <- long_df %>% filter(tf_id %in% group_tfs) %>%
    mutate(tf = factor(as.character(tf), levels = unname(tf_labels[group_tfs])))

  message("Generating ", group_label, " TF figures...")
  for (tf in group_tfs) {
    score_col <- paste0("SCENIC_", tf)
    label <- unname(tf_labels[[tf]])
    p <- make_full_trajectory_plot(score_col, label)
    safe_label <- gsub("[^A-Za-z0-9]+", "_", label)
    ggsave(file.path(out_dir, paste0("DDRTree_SCENIC_", safe_label, ".png")),
           p, width = 10, height = 8, dpi = 300, bg = "white")
    ggsave(file.path(out_dir, paste0("DDRTree_SCENIC_", safe_label, ".pdf")),
           p, width = 10, height = 8, bg = "white")

    # Six-panel branch-specific overlay using the exact NMF branch style.
    branch_dir <- file.path(out_dir, "branch_specific")
    dir.create(branch_dir, recursive = TRUE, showWarnings = FALSE)
    p_branch <- make_branch_overlay(score_col, label)
    ggsave(file.path(branch_dir,
                     paste0("Branch_DDRTree_SCENIC_", safe_label, ".png")),
           p_branch, width = 12, height = 10, dpi = 300, bg = "white")
    ggsave(file.path(branch_dir,
                     paste0("Branch_DDRTree_SCENIC_", safe_label, ".pdf")),
           p_branch, width = 12, height = 10, bg = "white")
  }

  # One faceted pseudotime figure per group; TF rows, graph-region columns.
  p_time <- make_pseudotime_plot(group_data, group_label)
  n_tf <- length(group_tfs)
  ggsave(file.path(out_dir, paste0("SCENIC_TF_pseudotime_by_region_", group_name, ".png")),
         p_time, width = 17, height = max(8, n_tf * 2.0), dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0("SCENIC_TF_pseudotime_by_region_", group_name, ".pdf")),
         p_time, width = 17, height = max(8, n_tf * 2.0), bg = "white")

  write_csv(summary_region %>% filter(as.character(tf) %in% unname(tf_labels[group_tfs])),
            file.path(out_dir, paste0("SCENIC_TF_region_summary_", group_name, ".csv")))
  write_csv(summary_celltype %>% filter(as.character(tf) %in% unname(tf_labels[group_tfs])),
            file.path(out_dir, paste0("SCENIC_TF_celltype_region_summary_", group_name, ".csv")))
}

# Combined long table is useful for later TF/signature comparisons.
write_csv(long_df, file.path(output_root, "adult_SCENIC_TF_long_scores.csv"))

message("\n============================================================")
message("Adult SCENIC TF pseudotime analysis complete.")
message("Trajectory cells: ", nrow(plot_df))
message("Primary TFs: ", paste(tf_groups$primary, collapse = ", "))
message("Exploratory TFs: ", paste(tf_groups$exploratory, collapse = ", "))
message("Output directory: ", output_root)
message("Each TF: full DDRTree PNG/PDF and six-panel branch-specific PNG/PDF.")
message("Each group: pseudotime-by-region PNG/PDF and descriptive summaries.")
message("No trajectory reconstruction, SCENIC recalculation, or pooled LOESS was performed.")
message("============================================================")
