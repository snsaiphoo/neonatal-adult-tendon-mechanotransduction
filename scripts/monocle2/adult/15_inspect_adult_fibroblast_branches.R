
# ============================================================
# 17_inspect_adult_fibroblast_branches.R
#
# Inspect the existing State 1-rooted Monocle2 trajectory.
# No changes are made to the original CDS object.
# ============================================================

suppressPackageStartupMessages({
  library(monocle)
  library(igraph)
})

# ------------------------------------------------------------
# 1. Load existing trajectory
# ------------------------------------------------------------

cds_file <- file.path(
  "monocle2_output",
  "fibroblast_focus",
  "adult_fibro_cds_root_state1.rds"
)

cds <- readRDS(cds_file)

cat("\n========== TRAJECTORY SUMMARY ==========\n")
cat("Number of cells:", ncol(cds), "\n")
cat("Number of genes:", nrow(cds), "\n")

cat("\nCell annotations:\n")
print(table(pData(cds)$final_annotations))

cat("\nConditions:\n")
print(table(pData(cds)$condition))

cat("\nMonocle2 states:\n")
print(table(pData(cds)$State))

# ------------------------------------------------------------
# 2. Extract principal graph
# ------------------------------------------------------------

graph <- cds@minSpanningTree

cat("\n========== PRINCIPAL GRAPH ==========\n")
cat("Graph class:", class(graph), "\n")
cat("Number of vertices:", igraph::vcount(graph), "\n")
cat("Number of edges:", igraph::ecount(graph), "\n")
cat("Connected components:", igraph::components(graph)$no, "\n")

# Vertex names and degrees
vertex_info <- data.frame(
  vertex = igraph::V(graph)$name,
  degree = igraph::degree(graph),
  stringsAsFactors = FALSE
)

vertex_info <- vertex_info[
  order(vertex_info$degree, decreasing = TRUE),
]

cat("\n========== BRANCH POINTS ==========\n")
print(vertex_info[vertex_info$degree > 2, ])

cat("\n========== TERMINAL ENDPOINTS ==========\n")
print(vertex_info[vertex_info$degree == 1, ])

# ------------------------------------------------------------
# 3. Inspect cell-to-graph projection
# ------------------------------------------------------------

aux <- cds@auxOrderingData[["DDRTree"]]

cat("\n========== DDRTREE AUXILIARY DATA ==========\n")
print(names(aux))

closest_vertex <- aux$pr_graph_cell_proj_closest_vertex

cat("\nClosest vertex object class:\n")
print(class(closest_vertex))

cat("\nClosest vertex dimensions:\n")
print(dim(closest_vertex))

cat("\nFirst entries:\n")
print(head(closest_vertex))

cat("\nColumn names:\n")
print(head(colnames(closest_vertex)))

cat("\nRow names:\n")
print(rownames(closest_vertex))

# ------------------------------------------------------------
# 4. Check cell barcode correspondence
# ------------------------------------------------------------

cell_names <- colnames(cds)

projection_cells <- colnames(closest_vertex)

cat("\n========== CELL MATCHING ==========\n")
cat("CDS cells:", length(cell_names), "\n")
cat("Projection cells:", length(projection_cells), "\n")

cat(
  "Matching cell names:",
  sum(cell_names %in% projection_cells),
  "\n"
)

cat(
  "CDS cells missing from projection:",
  sum(!cell_names %in% projection_cells),
  "\n"
)

# ------------------------------------------------------------
# 5. Inspect stored branch-point information
# ------------------------------------------------------------

cat("\n========== STORED BRANCH POINTS ==========\n")
print(aux$branch_points)

cat("\n========== STORED ROOT CELL ==========\n")
print(aux$root_cell)

cat("\n========== INSPECTION COMPLETE ==========\n")
