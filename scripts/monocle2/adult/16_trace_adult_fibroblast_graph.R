
# ============================================================
# 18_trace_adult_fibroblast_graph.R
#
# Map cell projections to principal graph vertices and
# inspect paths between branch points and endpoints.
# ============================================================

suppressPackageStartupMessages({
  library(monocle)
  library(igraph)
})

# Load CDS
cds <- readRDS(file.path(
  "monocle2_output",
  "fibroblast_focus",
  "adult_fibro_cds_root_state1.rds"
))

graph <- cds@minSpanningTree
aux <- cds@auxOrderingData[["DDRTree"]]

# ------------------------------------------------------------
# 1. Map projected vertex indices to graph vertex names
# ------------------------------------------------------------

closest_vertex <- aux$pr_graph_cell_proj_closest_vertex

projected_indices <- as.integer(closest_vertex[, 1])

graph_names <- igraph::V(graph)$name

cat("\n========== VERTEX INDEX MAPPING ==========\n")

cat("First 15 projected indices and graph names:\n")

print(data.frame(
  cell = rownames(closest_vertex)[1:15],
  vertex_index = projected_indices[1:15],
  vertex_name = graph_names[projected_indices[1:15]]
))

# Check valid indices
stopifnot(
  all(projected_indices >= 1),
  all(projected_indices <= length(graph_names))
)

projected_names <- graph_names[projected_indices]

# Number of cells assigned to each graph vertex
vertex_counts <- sort(
  table(projected_names),
  decreasing = TRUE
)

cat("\n========== CELL COUNTS PER GRAPH VERTEX ==========\n")
print(vertex_counts)

# ------------------------------------------------------------
# 2. Identify branch points and terminal endpoints
# ------------------------------------------------------------

degrees <- igraph::degree(graph)

branch_points <- names(degrees[degrees > 2])
endpoints <- names(degrees[degrees == 1])

cat("\nBranch points:\n")
print(branch_points)

cat("\nTerminal endpoints:\n")
print(endpoints)

# ------------------------------------------------------------
# 3. Inspect neighbouring vertices of branch points
# ------------------------------------------------------------

cat("\n========== BRANCH POINT NEIGHBOURS ==========\n")

for (bp in branch_points) {

  bp_index <- match(bp, graph_names)

  neighbours <- igraph::neighbors(graph, bp_index)

  neighbour_names <- graph_names[as.integer(neighbours)]

  cat("\nBranch point:", bp, "\n")
  cat("Neighbours:", paste(neighbour_names, collapse = ", "), "\n")
}

# ------------------------------------------------------------
# 4. Calculate shortest paths from branch points
#    to every terminal endpoint
# ------------------------------------------------------------

cat("\n========== BRANCH POINT TO ENDPOINT PATHS ==========\n")

for (bp in branch_points) {

  for (ep in endpoints) {

    path <- igraph::shortest_paths(
      graph,
      from = bp,
      to = ep,
      output = "vpath"
    )$vpath[[1]]

    path_names <- graph_names[as.integer(path)]

    cat("\n", bp, " -> ", ep, "\n", sep = "")
    cat("Number of vertices:", length(path_names), "\n")
    cat(paste(path_names, collapse = " -> "), "\n")
  }
}

# ------------------------------------------------------------
# 5. Inspect which cells project directly onto branch points
# ------------------------------------------------------------

cat("\n========== CELLS PROJECTED ONTO BRANCH POINTS ==========\n")

for (bp in branch_points) {

  cells <- rownames(closest_vertex)[projected_names == bp]

  cat("\n", bp, ": ", length(cells), " cells\n", sep = "")

  if (length(cells) > 0) {
    print(head(cells, 10))
  }
}

# ------------------------------------------------------------
# 6. Save cell-to-vertex mapping for later use
# ------------------------------------------------------------

cell_mapping <- data.frame(
  cell = rownames(closest_vertex),
  projected_vertex_index = projected_indices,
  projected_vertex = projected_names,
  pseudotime = pData(cds)[rownames(closest_vertex), "Pseudotime"],
  State = pData(cds)[rownames(closest_vertex), "State"],
  final_annotations = pData(cds)[rownames(closest_vertex), "final_annotations"],
  condition = pData(cds)[rownames(closest_vertex), "condition"],
  stringsAsFactors = FALSE
)

write.csv(
  cell_mapping,
  "adult_fibroblast_cell_graph_mapping.csv",
  row.names = FALSE
)

cat("\nSaved: adult_fibroblast_cell_graph_mapping.csv\n")
cat("\nGRAPH INSPECTION COMPLETE\n")
