#!/usr/bin/env Rscript

# ============================================================
# 09_neonate_fibroblast_branch_investigation_FINAL.R
#
# Investigate the topology of the EXISTING State 3-rooted
# neonatal fibroblast Monocle2 DDRTree before any branch-specific
# mechanotransduction analysis.
#
# This script does NOT rerun DDRTree, re-root the CDS, assign
# biological lineages, or analyze UCell/NMF/SCENIC scores.
# It identifies graph vertices by degree:
#   degree 1  = terminal endpoint
#   degree 2  = connecting vertex
#   degree >2 = candidate graph branch point
#
# Run from:
# /home/ssaiphoo/scratch/monocle_v1/neo_final/fibroblast_trajectory
# ============================================================

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

suppressPackageStartupMessages({
  library(monocle)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tibble)
  library(igraph)
})

# ----------------------------
# 1. Paths and settings
# ----------------------------

cds_file <- file.path(
  "monocle2_output", "root_comparison", "root_state_3",
  "fibroblast_cds_root_state_3.rds"
)

output_dir <- file.path(
  "monocle2_output", "root_state_3",
  "branch_investigation_FINAL"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

plot_width <- 10
plot_height <- 8
plot_dpi <- 300

# ----------------------------
# 2. Load and validate CDS
# ----------------------------

if (!file.exists(cds_file)) {
  stop(
    "Could not find the State 3-rooted CDS: ", cds_file,
    "\nRun this script from the fibroblast_trajectory directory."
  )
}

message("Loading existing State 3-rooted neonatal fibroblast CDS...")
cds <- readRDS(cds_file)

if (is.null(cds@minSpanningTree)) {
  stop("The CDS does not contain a principal graph in @minSpanningTree.")
}

mst <- cds@minSpanningTree
if (!igraph::is_igraph(mst)) stop("@minSpanningTree is not an igraph object.")

# ----------------------------
# 3. Extract cell and graph coordinates
# ----------------------------

message("Extracting DDRTree cell coordinates...")
cell_mat <- monocle::reducedDimS(cds)
if (is.null(cell_mat) || nrow(cell_mat) < 2 || ncol(cell_mat) == 0) {
  stop("reducedDimS(cds) does not contain usable DDRTree coordinates.")
}

cell_coords <- as.data.frame(t(cell_mat))
if (ncol(cell_coords) < 2) stop("Fewer than two cell-coordinate dimensions found.")
colnames(cell_coords)[1:2] <- c("DDRTree1", "DDRTree2")
cell_coords$cell <- rownames(cell_coords)
cell_coords <- cell_coords %>% select(cell, DDRTree1, DDRTree2)

message("Extracting principal graph vertex coordinates...")
vertex_mat <- monocle::reducedDimK(cds)
if (is.null(vertex_mat) || nrow(vertex_mat) < 2 || ncol(vertex_mat) == 0) {
  stop("reducedDimK(cds) does not contain usable principal graph coordinates.")
}

vertex_coords <- as.data.frame(t(vertex_mat))
if (ncol(vertex_coords) < 2) stop("Fewer than two graph-coordinate dimensions found.")
colnames(vertex_coords)[1:2] <- c("DDRTree1", "DDRTree2")
vertex_coords$vertex <- rownames(vertex_coords)
vertex_coords <- vertex_coords %>% select(vertex, DDRTree1, DDRTree2)

# ----------------------------
# 4. Calculate graph topology
# ----------------------------

message("Calculating vertex degrees and candidate branch points...")
vertex_degree <- igraph::degree(mst, mode = "all")
vertex_names <- names(vertex_degree)

if (is.null(vertex_names) || any(!vertex_names %in% vertex_coords$vertex)) {
  stop(
    "Graph vertex names could not all be matched to reducedDimK coordinates.\n",
    "Inspect names(igraph::degree(mst)) and rownames(t(reducedDimK(cds)))."
  )
}

vertex_table <- tibble(
  vertex = vertex_names,
  degree = as.integer(vertex_degree)
) %>%
  left_join(vertex_coords, by = "vertex") %>%
  mutate(
    topology_class = case_when(
      degree == 1 ~ "Terminal endpoint",
      degree == 2 ~ "Connecting vertex",
      degree > 2 ~ "Candidate branch point",
      degree == 0 ~ "Isolated vertex",
      TRUE ~ "Other"
    )
  ) %>%
  arrange(desc(degree), DDRTree1)

branch_points <- vertex_table %>%
  filter(degree > 2) %>%
  arrange(DDRTree1) %>%
  mutate(branch_id = paste0("BP", row_number()))

endpoints <- vertex_table %>%
  filter(degree == 1) %>%
  arrange(DDRTree1) %>%
  mutate(endpoint_id = paste0("END", row_number()))

edge_matrix <- igraph::as_edgelist(mst, names = TRUE)
if (nrow(edge_matrix) == 0) stop("The principal graph has no edges.")

edge_table <- tibble(
  vertex1 = edge_matrix[, 1],
  vertex2 = edge_matrix[, 2]
) %>%
  left_join(
    vertex_coords %>% rename(vertex1 = vertex, x = DDRTree1, y = DDRTree2),
    by = "vertex1"
  ) %>%
  left_join(
    vertex_coords %>% rename(vertex2 = vertex, xend = DDRTree1, yend = DDRTree2),
    by = "vertex2"
  )

if (any(!is.finite(as.matrix(edge_table[, c("x", "y", "xend", "yend")]))) ) {
  stop("Non-finite coordinates found for one or more principal graph edges.")
}

# ----------------------------
# 5. Attach available CDS metadata
# ----------------------------

cell_meta <- as.data.frame(Biobase::pData(cds))
cell_meta$cell <- rownames(cell_meta)

cell_plot <- cell_coords %>%
  left_join(cell_meta, by = "cell")

# Keep plot labels grounded in metadata actually present in the CDS.
state_col <- if ("State" %in% colnames(cell_plot)) "State" else NULL
condition_candidates <- c("condition", "orig.ident", "Condition")
condition_col <- condition_candidates[condition_candidates %in% colnames(cell_plot)][1]
if (length(condition_col) == 0 || is.na(condition_col)) condition_col <- NULL
annotation_candidates <- c("final_annotations", "cell_type", "celltype")
annotation_col <- annotation_candidates[annotation_candidates %in% colnames(cell_plot)][1]
if (length(annotation_col) == 0 || is.na(annotation_col)) annotation_col <- NULL

# ----------------------------
# 6. Save topology tables and summary
# ----------------------------

readr::write_csv(vertex_table, file.path(output_dir, "neonate_DDRTree_vertex_degree_table.csv"))
readr::write_csv(branch_points, file.path(output_dir, "neonate_DDRTree_candidate_branch_points.csv"))
readr::write_csv(endpoints, file.path(output_dir, "neonate_DDRTree_terminal_endpoints.csv"))
readr::write_csv(edge_table, file.path(output_dir, "neonate_DDRTree_principal_graph_edges.csv"))
readr::write_csv(cell_plot, file.path(output_dir, "neonate_DDRTree_cell_coordinates_metadata.csv"))

component_count <- igraph::components(mst)$no
summary_lines <- c(
  "Neonatal fibroblast Monocle2 DDRTree topology investigation",
  paste0("CDS: ", cds_file),
  paste0("Cells represented in reducedDimS: ", nrow(cell_coords)),
  paste0("Principal graph vertices: ", igraph::vcount(mst)),
  paste0("Principal graph edges: ", igraph::ecount(mst)),
  paste0("Connected graph components: ", component_count),
  paste0("Candidate branch points (degree > 2): ", nrow(branch_points)),
  paste0("Terminal endpoints (degree = 1): ", nrow(endpoints)),
  "",
  "Candidate branch points are graph-topology features only; they are not, by themselves, evidence of distinct biological lineages."
)
writeLines(summary_lines, file.path(output_dir, "neonate_DDRTree_topology_summary.txt"))

# ----------------------------
# 7. Plot principal graph with candidate branch points/endpoints
# ----------------------------

p_topology <- ggplot() +
  geom_point(
    data = cell_coords,
    aes(x = DDRTree1, y = DDRTree2),
    colour = "grey82", size = 0.45, alpha = 0.55
  ) +
  geom_segment(
    data = edge_table,
    aes(x = x, y = y, xend = xend, yend = yend),
    colour = "black", linewidth = 0.85
  ) +
  geom_point(
    data = vertex_table,
    aes(x = DDRTree1, y = DDRTree2),
    colour = "black", size = 1.8
  ) +
  geom_point(
    data = branch_points,
    aes(x = DDRTree1, y = DDRTree2),
    colour = "red3", size = 4
  ) +
  geom_text(
    data = branch_points,
    aes(x = DDRTree1, y = DDRTree2, label = paste0(branch_id, "\n", vertex)),
    colour = "red3", size = 3.2, fontface = "bold", vjust = -0.8
  ) +
  geom_point(
    data = endpoints,
    aes(x = DDRTree1, y = DDRTree2),
    colour = "dodgerblue3", size = 3.2, shape = 17
  ) +
  geom_text(
    data = endpoints,
    aes(x = DDRTree1, y = DDRTree2, label = paste0(endpoint_id, "\n", vertex)),
    colour = "dodgerblue4", size = 2.9, vjust = 1.5
  ) +
  coord_equal() +
  theme_classic(base_size = 12) +
  labs(
    title = "Neonatal fibroblast DDRTree topology",
    subtitle = "Red = candidate branch points (degree > 2); blue = terminal endpoints (degree = 1)",
    x = "DDRTree 1", y = "DDRTree 2"
  )

ggsave(
  file.path(output_dir, "01_neonate_DDRTree_branch_point_investigation.png"),
  p_topology, width = plot_width, height = plot_height, dpi = plot_dpi
)
ggsave(
  file.path(output_dir, "01_neonate_DDRTree_branch_point_investigation.pdf"),
  p_topology, width = plot_width, height = plot_height
)

# ----------------------------
# 8. Optional metadata overlay plots
# ----------------------------

make_metadata_plot <- function(data, column, title, filename) {
  if (is.null(column) || !column %in% colnames(data)) return(invisible(NULL))
  data[[column]] <- as.factor(data[[column]])
  p <- ggplot(data, aes(x = DDRTree1, y = DDRTree2, colour = .data[[column]])) +
    geom_point(size = 0.5, alpha = 0.75) +
    coord_equal() +
    theme_classic(base_size = 12) +
    labs(title = title, colour = column, x = "DDRTree 1", y = "DDRTree 2")
  ggsave(file.path(output_dir, filename), p,
         width = plot_width, height = plot_height, dpi = plot_dpi)
  ggsave(file.path(output_dir, sub("\\.png$", ".pdf", filename)), p,
         width = plot_width, height = plot_height)
}

make_metadata_plot(cell_plot, state_col, "Neonatal fibroblast DDRTree by Monocle2 state",
                   "02_neonate_DDRTree_by_state.png")
make_metadata_plot(cell_plot, condition_col, "Neonatal fibroblast DDRTree by condition",
                   "03_neonate_DDRTree_by_condition.png")
make_metadata_plot(cell_plot, annotation_col, "Neonatal fibroblast DDRTree by final annotation",
                   "04_neonate_DDRTree_by_final_annotation.png")

# ----------------------------
# 9. Console report
# ----------------------------

message("\n========== NEONATAL DDRTree TOPOLOGY ==========")
message("Cells: ", nrow(cell_coords))
message("Vertices: ", igraph::vcount(mst))
message("Edges: ", igraph::ecount(mst))
message("Connected components: ", component_count)
message("Candidate branch points (degree > 2): ", nrow(branch_points))
message("Terminal endpoints (degree = 1): ", nrow(endpoints))

if (nrow(branch_points) > 0) {
  message("\nCandidate branch points:")
  print(branch_points %>% select(branch_id, vertex, degree, DDRTree1, DDRTree2))
} else {
  message("\nNo vertices with degree > 2 were detected in this graph.")
}

if (nrow(endpoints) > 0) {
  message("\nTerminal endpoints:")
  print(endpoints %>% select(endpoint_id, vertex, degree, DDRTree1, DDRTree2))
}

message("\nOutputs written to: ", normalizePath(output_dir, mustWork = FALSE))
message("Review the topology plot and CSV tables before running the branch-specific mechanotransduction script.")
