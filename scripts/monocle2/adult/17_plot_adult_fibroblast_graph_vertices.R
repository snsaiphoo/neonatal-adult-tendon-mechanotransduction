
# ============================================================
# 19_plot_adult_fibroblast_graph_vertices.R
#
# Visualize Monocle2 branch points and terminal endpoints
# on the existing adult fibroblast DDRTree.
# ============================================================

suppressPackageStartupMessages({
  library(monocle)
  library(ggplot2)
  library(igraph)
})

# ------------------------------------------------------------
# 1. Load existing CDS
# ------------------------------------------------------------

cds <- readRDS(file.path(
  "monocle2_output",
  "fibroblast_focus",
  "adult_fibro_cds_root_state1.rds"
))

graph <- cds@minSpanningTree

# ------------------------------------------------------------
# 2. Extract DDRTree coordinates
# ------------------------------------------------------------

coords <- t(reducedDimS(cds))

coords <- as.data.frame(coords)

colnames(coords)[1:2] <- c("Dim1", "Dim2")

coords$cell <- rownames(coords)

# ------------------------------------------------------------
# 3. Extract principal graph coordinates
# ------------------------------------------------------------

graph_coords <- t(cds@reducedDimK)

graph_coords <- as.data.frame(graph_coords)

colnames(graph_coords)[1:2] <- c("Dim1", "Dim2")

graph_coords$vertex <- igraph::V(graph)$name

# ------------------------------------------------------------
# 4. Identify branch points and endpoints
# ------------------------------------------------------------

degrees <- igraph::degree(graph)

branch_points <- names(degrees[degrees > 2])
endpoints <- names(degrees[degrees == 1])

branch_df <- graph_coords[
  graph_coords$vertex %in% branch_points,
]

endpoint_df <- graph_coords[
  graph_coords$vertex %in% endpoints,
]

# ------------------------------------------------------------
# 5. Extract graph edges for plotting
# ------------------------------------------------------------

edge_list <- igraph::as_data_frame(
  graph,
  what = "edges"
)

edge_df <- merge(
  edge_list,
  graph_coords,
  by.x = "from",
  by.y = "vertex"
)

colnames(edge_df)[
  colnames(edge_df) == "Dim1"
] <- "x"

colnames(edge_df)[
  colnames(edge_df) == "Dim2"
] <- "y"

edge_df <- merge(
  edge_df,
  graph_coords,
  by.x = "to",
  by.y = "vertex"
)

colnames(edge_df)[
  colnames(edge_df) == "Dim1"
] <- "xend"

colnames(edge_df)[
  colnames(edge_df) == "Dim2"
] <- "yend"

# ------------------------------------------------------------
# 6. Create vertex annotation
# ------------------------------------------------------------

vertex_df <- rbind(
  transform(
    branch_df,
    vertex_type = "Branch point"
  ),
  transform(
    endpoint_df,
    vertex_type = "Terminal endpoint"
  )
)

# ------------------------------------------------------------
# 7. Plot
# ------------------------------------------------------------

p <- ggplot() +

  # Cells
  geom_point(
    data = coords,
    aes(x = Dim1, y = Dim2),
    color = "grey75",
    size = 0.45,
    alpha = 0.65
  ) +

  # Principal graph edges
  geom_segment(
    data = edge_df,
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend
    ),
    color = "#555555",
    linewidth = 0.65
  ) +

  # Branch points
  geom_point(
    data = branch_df,
    aes(x = Dim1, y = Dim2),
    shape = 21,
    size = 5,
    fill = "#D94841",
    color = "black",
    stroke = 0.8
  ) +

  # Endpoint vertices
  geom_point(
    data = endpoint_df,
    aes(x = Dim1, y = Dim2),
    shape = 22,
    size = 4,
    fill = "#3985B9",
    color = "black",
    stroke = 0.8
  ) +

  # Vertex labels
  geom_text(
    data = vertex_df,
    aes(
      x = Dim1,
      y = Dim2,
      label = vertex
    ),
    nudge_y = 0.25,
    size = 3.5,
    fontface = "bold"
  ) +

  scale_fill_manual(
    values = c(
      "Branch point" = "#D94841",
      "Terminal endpoint" = "#3985B9"
    )
  ) +

  labs(
    title = "Adult Fibroblast Monocle2 Trajectory",
    subtitle = "Branch points and terminal endpoints",
    x = "DDRTree Dimension 1",
    y = "DDRTree Dimension 2"
  ) +

  theme_classic(base_size = 13) +

  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "none"
  )

# ------------------------------------------------------------
# 8. Save figure
# ------------------------------------------------------------

output_dir <- "figures/adult_trajectory_structure"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  file.path(
    output_dir,
    "adult_DDRTree_branch_points_endpoints.png"
  ),
  plot = p,
  width = 11,
  height = 8,
  dpi = 400
)

ggsave(
  file.path(
    output_dir,
    "adult_DDRTree_branch_points_endpoints.pdf"
  ),
  plot = p,
  width = 11,
  height = 8
)

print(p)

cat("\nSaved annotated DDRTree plots.\n")
