
# ============================================================
# 20_assign_adult_fibroblast_branches.R
#
# Assign adult fibroblast cells to Monocle2 graph regions:
#   - Y_24 arm
#   - Y_29 arm
#   - Y_43 arm
#   - Y_107 arm
#   - Shared trunk
#   - Branch points
#
# Uses the existing Monocle2 trajectory.
# Does NOT rerun DDRTree.
# ============================================================

suppressPackageStartupMessages({
  library(monocle)
  library(igraph)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(readr)
})

# ------------------------------------------------------------
# 1. File paths
# ------------------------------------------------------------

cds_file <- "monocle2_output/fibroblast_focus/adult_fibro_cds_root_state1.rds"

mapping_file <- "adult_fibroblast_cell_graph_mapping.csv"

output_dir <- "figures/adult_branch_analysis"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load existing CDS and cell-to-vertex mapping
# ------------------------------------------------------------

message("Loading Monocle2 CDS...")
cds <- readRDS(cds_file)

message("Loading cell-to-vertex mapping...")
cell_mapping <- read_csv(mapping_file, show_col_types = FALSE)

required_columns <- c(
  "cell",
  "projected_vertex",
  "pseudotime",
  "State",
  "final_annotations",
  "condition"
)

missing_columns <- setdiff(required_columns, colnames(cell_mapping))

if (length(missing_columns) > 0) {
  stop(
    "Missing columns in mapping file: ",
    paste(missing_columns, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 3. Extract graph and identify branch points/endpoints
# ------------------------------------------------------------

graph <- cds@minSpanningTree

branch_points <- c("Y_23", "Y_124")

endpoints <- c("Y_24", "Y_29", "Y_43", "Y_107")

graph_vertices <- igraph::V(graph)$name

required_vertices <- c(branch_points, endpoints)

if (!all(required_vertices %in% graph_vertices)) {
  stop("One or more expected branch points/endpoints are missing from the graph.")
}

message("Graph contains ", length(graph_vertices), " vertices.")

# ------------------------------------------------------------
# 4. Identify the four terminal arms
# ------------------------------------------------------------

# Each arm is the shortest path from its branch point
# to its terminal endpoint.
#
# The starting branch point is excluded from the arm.
# The other branch point is not included in an arm.
#
# This preserves the shared trunk between Y_23 and Y_124.

get_arm_vertices <- function(graph, start_vertex, end_vertex) {

  path <- igraph::shortest_paths(
    graph,
    from = start_vertex,
    to = end_vertex,
    output = "vpath"
  )$vpath[[1]]

  path_names <- igraph::as_ids(path)

  # Remove the starting branch point
  path_names <- setdiff(path_names, start_vertex)

  # Do not assign the other branch point to an arm
  path_names <- setdiff(path_names, setdiff(branch_points, start_vertex))

  path_names
}

arm_Y24 <- get_arm_vertices(graph, "Y_23", "Y_24")
arm_Y29 <- get_arm_vertices(graph, "Y_23", "Y_29")
arm_Y43 <- get_arm_vertices(graph, "Y_124", "Y_43")
arm_Y107 <- get_arm_vertices(graph, "Y_124", "Y_107")

arm_vertices <- list(
  Y_24_arm = arm_Y24,
  Y_29_arm = arm_Y29,
  Y_43_arm = arm_Y43,
  Y_107_arm = arm_Y107
)

# Check that terminal arms do not overlap
all_arm_vertices <- unlist(arm_vertices)

if (anyDuplicated(all_arm_vertices) > 0) {
  stop("Terminal arm vertex sets overlap. Inspect graph topology before proceeding.")
}

# Shared trunk = all remaining vertices excluding branch points
shared_trunk <- setdiff(
  graph_vertices,
  c(all_arm_vertices, branch_points)
)

message("Vertices per terminal arm:")
print(sapply(arm_vertices, length))

message("Shared trunk vertices: ", length(shared_trunk))

# ------------------------------------------------------------
# 5. Assign each cell to a graph region
# ------------------------------------------------------------

assign_region <- function(vertex) {

  if (is.na(vertex) || !vertex %in% graph_vertices) {
    return("Unassigned")
  }

  if (vertex == "Y_23" || vertex == "Y_124") {
    return("Branch point")
  }

  for (arm_name in names(arm_vertices)) {
    if (vertex %in% arm_vertices[[arm_name]]) {
      return(arm_name)
    }
  }

  if (vertex %in% shared_trunk) {
    return("Shared trunk")
  }

  return("Unassigned")
}

cell_mapping <- cell_mapping %>%
  mutate(
    graph_region = vapply(
      projected_vertex,
      assign_region,
      character(1)
    )
  )

# Set a consistent plotting order
region_order <- c(
  "Shared trunk",
  "Branch point",
  "Y_24_arm",
  "Y_29_arm",
  "Y_43_arm",
  "Y_107_arm",
  "Unassigned"
)

cell_mapping$graph_region <- factor(
  cell_mapping$graph_region,
  levels = region_order
)

# ------------------------------------------------------------
# 6. Validate assignments
# ------------------------------------------------------------

message("\nCell counts by graph region:")
print(
  cell_mapping %>%
    count(graph_region, name = "n_cells") %>%
    arrange(graph_region)
)

message("\nCell counts by graph region and annotation:")
print(
  cell_mapping %>%
    count(graph_region, final_annotations) %>%
    arrange(graph_region, desc(n))
)

message("\nCell counts by graph region and condition:")
print(
  cell_mapping %>%
    count(graph_region, condition) %>%
    arrange(graph_region, condition)
)

# ------------------------------------------------------------
# 7. Save cell-level branch assignments
# ------------------------------------------------------------

write_csv(
  cell_mapping,
  file.path(output_dir, "adult_fibroblast_branch_assignments.csv")
)

# ------------------------------------------------------------
# 8. Generate cell count tables
# ------------------------------------------------------------

celltype_counts <- cell_mapping %>%
  count(graph_region, final_annotations, name = "n_cells")

condition_counts <- cell_mapping %>%
  count(graph_region, condition, name = "n_cells")

write_csv(
  celltype_counts,
  file.path(output_dir, "branch_celltype_counts.csv")
)

write_csv(
  condition_counts,
  file.path(output_dir, "branch_condition_counts.csv")
)

# Cell-type proportions within each graph region
celltype_proportions <- celltype_counts %>%
  group_by(graph_region) %>%
  mutate(
    proportion = n_cells / sum(n_cells)
  ) %>%
  ungroup()

condition_proportions <- condition_counts %>%
  group_by(graph_region) %>%
  mutate(
    proportion = n_cells / sum(n_cells)
  ) %>%
  ungroup()

write_csv(
  celltype_proportions,
  file.path(output_dir, "branch_celltype_proportions.csv")
)

write_csv(
  condition_proportions,
  file.path(output_dir, "branch_condition_proportions.csv")
)

# ------------------------------------------------------------
# 9. Plot cell-type composition by graph region
# ------------------------------------------------------------

celltype_colors <- c(
  "Activated Fibroblast" = "#D96B5F",
  "ECM Fibroblast" = "#D9A441",
  "Fibroblast Progenitor" = "#548B78",
  "Resident Fibroblast" = "#8B6BAE"
)

p_celltype <- ggplot(
  celltype_proportions,
  aes(
    x = graph_region,
    y = proportion,
    fill = final_annotations
  )
) +
  geom_col(width = 0.75, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = celltype_colors) +
  scale_y_continuous(
    labels = scales::percent_format(),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Adult Fibroblast Composition Across Graph Regions",
    x = "Monocle2 Graph Region",
    y = "Cell-type Proportion",
    fill = "Fibroblast Population"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      color = "black"
    ),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(
  file.path(output_dir, "branch_celltype_composition.png"),
  p_celltype,
  width = 9,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(output_dir, "branch_celltype_composition.pdf"),
  p_celltype,
  width = 9,
  height = 6
)

# ------------------------------------------------------------
# 10. Plot condition composition by graph region
# ------------------------------------------------------------

condition_colors <- c(
  "Control" = "#3F83B8",
  "Injured" = "#C6533B"
)

p_condition <- ggplot(
  condition_proportions,
  aes(
    x = graph_region,
    y = proportion,
    fill = condition
  )
) +
  geom_col(width = 0.75, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = condition_colors) +
  scale_y_continuous(
    labels = scales::percent_format(),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Control and Injured Cell Composition Across Graph Regions",
    x = "Monocle2 Graph Region",
    y = "Condition Proportion",
    fill = "Condition"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      color = "black"
    ),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(
  file.path(output_dir, "branch_condition_composition.png"),
  p_condition,
  width = 9,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(output_dir, "branch_condition_composition.pdf"),
  p_condition,
  width = 9,
  height = 6
)

# ------------------------------------------------------------
# 11. Save summary report
# ------------------------------------------------------------

summary_table <- cell_mapping %>%
  group_by(graph_region) %>%
  summarise(
    total_cells = n(),
    median_pseudotime = median(pseudotime, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  summary_table,
  file.path(output_dir, "branch_region_summary.csv")
)

message("\nBranch assignment analysis complete.")
message("Output directory: ", output_dir)
