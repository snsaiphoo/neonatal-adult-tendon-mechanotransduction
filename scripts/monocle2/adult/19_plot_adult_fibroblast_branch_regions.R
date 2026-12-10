
# ============================================================
# 21_plot_adult_fibroblast_branch_regions.R
#
# Visualize adult fibroblast graph regions on the existing
# Monocle2 DDRTree trajectory.
#
# Does not rerun or modify DDRTree.
# ============================================================

suppressPackageStartupMessages({
  library(monocle)
  library(igraph)
  library(dplyr)
  library(ggplot2)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

cds_file <- "monocle2_output/fibroblast_focus/adult_fibro_cds_root_state1.rds"

mapping_file <- "figures/adult_branch_analysis/adult_fibroblast_branch_assignments.csv"

output_dir <- "figures/adult_branch_analysis"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load data
# ------------------------------------------------------------

message("Loading CDS and branch assignments...")

cds <- readRDS(cds_file)

cell_mapping <- read_csv(
  mapping_file,
  show_col_types = FALSE
)

graph <- cds@minSpanningTree

# ------------------------------------------------------------
# 3. Extract DDRTree cell coordinates
# ------------------------------------------------------------

cell_coords <- t(as.matrix(reducedDimS(cds)))

if (ncol(cell_coords) != 2) {
  stop("Expected two DDRTree dimensions for cell coordinates.")
}

cell_coords <- as.data.frame(cell_coords)

colnames(cell_coords) <- c("Dim1", "Dim2")

cell_coords$cell <- rownames(cell_coords)

if (is.null(cell_coords$cell) ||
    any(is.na(cell_coords$cell))) {
  stop("Cell coordinate row names are missing.")
}

# ------------------------------------------------------------
# 4. Extract principal graph coordinates
# ------------------------------------------------------------

graph_matrix <- as.matrix(cds@reducedDimK)

if (nrow(graph_matrix) != 2 ||
    ncol(graph_matrix) != igraph::vcount(graph)) {
  stop(
    "Unexpected reducedDimK dimensions. ",
    "Inspect reducedDimK and graph vertex ordering."
  )
}

graph_coords <- as.data.frame(t(graph_matrix))

colnames(graph_coords) <- c("Dim1", "Dim2")

graph_coords$vertex <- igraph::V(graph)$name

# ------------------------------------------------------------
# 5. Build graph edge coordinates
# ------------------------------------------------------------

edge_list <- igraph::as_data_frame(
  graph,
  what = "edges"
)

edge_coords <- edge_list %>%
  transmute(
    from = as.character(from),
    to = as.character(to)
  ) %>%
  left_join(
    graph_coords %>%
      transmute(
        from = vertex,
        x = Dim1,
        y = Dim2
      ),
    by = "from"
  ) %>%
  left_join(
    graph_coords %>%
      transmute(
        to = vertex,
        xend = Dim1,
        yend = Dim2
      ),
    by = "to"
  )

if (anyNA(edge_coords[, c("x", "y", "xend", "yend")])) {
  stop("Some graph edges could not be matched to graph coordinates.")
}

# ------------------------------------------------------------
# 6. Match cell coordinates to branch assignments
# ------------------------------------------------------------

plot_data <- cell_coords %>%
  inner_join(
    cell_mapping %>%
      select(cell, graph_region),
    by = "cell"
  )

if (nrow(plot_data) != nrow(cell_mapping)) {
  warning(
    "Some mapping rows did not match DDRTree cell coordinates. ",
    "Check cell barcode consistency."
  )
}

plot_data$graph_region <- factor(
  plot_data$graph_region,
  levels = c(
    "Shared trunk",
    "Branch point",
    "Y_24_arm",
    "Y_29_arm",
    "Y_43_arm",
    "Y_107_arm"
  )
)

# ------------------------------------------------------------
# 7. Define graph vertex labels with manual positions
# ------------------------------------------------------------

branch_df <- graph_coords %>%
  filter(vertex %in% c("Y_23", "Y_124")) %>%
  mutate(vertex_type = "Branch point")

endpoint_df <- graph_coords %>%
  filter(vertex %in% c("Y_24", "Y_29", "Y_43", "Y_107")) %>%
  mutate(vertex_type = "Endpoint")

special_vertices <- bind_rows(
  branch_df,
  endpoint_df
) %>%
  mutate(
    label_x = case_when(
      vertex == "Y_24"  ~ Dim1 - 0.4,
      vertex == "Y_23"  ~ Dim1 + 0.5,
      vertex == "Y_29"  ~ Dim1 - 0.5,
      vertex == "Y_124" ~ Dim1 - 0.3,
      vertex == "Y_43"  ~ Dim1 + 0.8,
      vertex == "Y_107" ~ Dim1,
      TRUE ~ Dim1
    ),
    label_y = case_when(
      vertex == "Y_24"  ~ Dim2 + 0.6,
      vertex == "Y_23"  ~ Dim2 + 0.5,
      vertex == "Y_29"  ~ Dim2 + 0.6,
      vertex == "Y_124" ~ Dim2 + 1.8,
      vertex == "Y_43"  ~ Dim2 - 1.8,
      vertex == "Y_107" ~ Dim2 + 0.7,
      TRUE ~ Dim2
    )
  )

# Connector lines between actual vertices and labels
label_connectors <- special_vertices %>%
  filter(vertex %in% c("Y_124", "Y_43"))

# ------------------------------------------------------------
# 8. Colours
# ------------------------------------------------------------

region_colors <- c(
  "Shared trunk" = "#A6A6A6",
  "Branch point" = "#D73027",
  "Y_24_arm" = "#3F83B8",
  "Y_29_arm" = "#8B6BAE",
  "Y_43_arm" = "#D9A441",
  "Y_107_arm" = "#D96B5F"
)

# ------------------------------------------------------------
# 9. Plot
# ------------------------------------------------------------

p <- ggplot() +

  geom_point(
    data = plot_data,
    aes(
      x = Dim1,
      y = Dim2,
      color = graph_region
    ),
    size = 0.65,
    alpha = 0.65
  ) +

  geom_segment(
    data = edge_coords,
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend
    ),
    inherit.aes = FALSE,
    color = "grey20",
    linewidth = 0.65
  ) +

  geom_point(
    data = branch_df,
    aes(x = Dim1, y = Dim2),
    shape = 21,
    size = 5,
    fill = "#D73027",
    color = "black",
    stroke = 0.8
  ) +

  geom_point(
    data = endpoint_df,
    aes(x = Dim1, y = Dim2),
    shape = 22,
    size = 4.5,
    fill = "#F4D35E",
    color = "black",
    stroke = 0.8
  ) +
# Connector lines for Y_124 and Y_43
geom_segment(
  data = label_connectors,
  aes(
    x = Dim1,
    y = Dim2,
    xend = label_x,
    yend = label_y
  ),
  inherit.aes = FALSE,
  color = "grey30",
  linewidth = 0.4
) +

# Vertex labels
geom_label(
  data = special_vertices,
  aes(
    x = label_x,
    y = label_y,
    label = vertex
  ),
  size = 3.2,
  fontface = "bold",
  label.size = 0.2,
  fill = "white",
  color = "black"
) +
  scale_color_manual(
    values = region_colors,
    drop = FALSE
  ) +

  labs(
    title = "Adult Fibroblast Trajectory: Graph Region Assignment",
    subtitle = "Cells coloured by projected principal-graph region",
    x = "DDRTree Dimension 1",
    y = "DDRTree Dimension 2",
    color = "Graph Region"
  ) +

  coord_equal() +

  theme_classic(base_size = 12) +

  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    legend.position = "right",
    axis.title = element_text(face = "bold")
  )

# ------------------------------------------------------------
# 10. Save
# ------------------------------------------------------------

ggsave(
  file.path(output_dir, "adult_DDRTree_branch_region_assignment.png"),
  p,
  width = 10,
  height = 8,
  dpi = 600
)

ggsave(
  file.path(output_dir, "adult_DDRTree_branch_region_assignment.pdf"),
  p,
  width = 10,
  height = 8
)

message("Branch-region visualization complete.")
message("Saved to: ", output_dir)
