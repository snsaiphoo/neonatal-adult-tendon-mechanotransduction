# ============================================================
# 06_adult_fibroblast_topology.R
#
# Purpose:
# Quantify DDRTree topology and assess the distribution
# of fibroblast annotations across experimental conditions.
#
# ============================================================

# 1. Load libraries ------------------------------------------

.libPaths(c(
  "~/R/monocle2_legacy",
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(dplyr)
library(igraph)
library(monocle)
library(Biobase)
library(Matrix)
library(ggplot2)


# 2. Load focused DDRTree object -----------------------------

output_dir <- "monocle2_output/fibroblast_focus"

adult_fibro_cds <- readRDS(
  file.path(output_dir, "adult_fibro_cds_ddrtree.rds")
)


# 3. Examine DDRTree graph topology --------------------------

graph <- minSpanningTree(adult_fibro_cds)

cat("\nDDRTree topology\n")
cat("Vertices:", igraph::vcount(graph), "\n")
cat("Edges:", igraph::ecount(graph), "\n")
cat("Connected components:", igraph::clusters(graph)$no, "\n")

vertex_degrees <- igraph::degree(graph)

cat("\nVertex degree distribution:\n")
print(table(vertex_degrees))

cat("\nNumber of branch vertices (degree >= 3):",
    sum(vertex_degrees >= 3), "\n")

cat("Number of endpoints (degree = 1):",
    sum(vertex_degrees == 1), "\n")


# 4. Annotation counts by condition -------------------------

annotation_condition <- table(
  pData(adult_fibro_cds)$final_annotations,
  pData(adult_fibro_cds)$condition
)

cat("\nCell counts by annotation and condition:\n")
print(annotation_condition)


# 5. Calculate condition proportions within each annotation -

annotation_condition_prop <- prop.table(
  annotation_condition,
  margin = 1
)

cat("\nCondition proportions within each annotation:\n")
print(round(annotation_condition_prop, 3))


# 7. Examine Monocle states -------------------------------

state_annotation <- table(
  pData(adult_fibro_cds)$State,
  pData(adult_fibro_cds)$final_annotations
)

cat("\nCell counts by Monocle state and annotation:\n")
print(state_annotation)

state_condition <- table(
  pData(adult_fibro_cds)$State,
  pData(adult_fibro_cds)$condition
)

cat("\nCell counts by Monocle state and condition:\n")
print(state_condition)

# Save state summaries
write.csv(
  as.data.frame.matrix(state_annotation),
  file.path(output_dir, "state_annotation_counts.csv")
)

write.csv(
  as.data.frame.matrix(state_condition),
  file.path(output_dir, "state_condition_counts.csv")
)


# 6. Save results --------------------------------------------

write.csv(
  as.data.frame.matrix(annotation_condition),
  file.path(output_dir, "annotation_condition_counts.csv")
)

write.csv(
  as.data.frame.matrix(annotation_condition_prop),
  file.path(output_dir, "annotation_condition_proportions.csv")
)

topology_summary <- data.frame(
  vertices = igraph::vcount(graph),
  edges = igraph::ecount(graph),
  connected_components = igraph::clusters(graph)$no,
  branch_vertices = sum(vertex_degrees >= 3),
  endpoints = sum(vertex_degrees == 1)
)

write.csv(
  topology_summary,
  file.path(output_dir, "ddrtree_topology_summary.csv"),
  row.names = FALSE
)

cat("\nTopology summaries saved successfully.\n")

