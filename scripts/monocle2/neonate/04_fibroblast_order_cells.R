
#!/usr/bin/env Rscript

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(Biobase)
library(dplyr)
library(ggplot2)

input_file <- "monocle2_output/fibroblast_cds_ddrtree.rds"
output_dir <- "monocle2_output"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading fibroblast CellDataSet...\n")

fibroblast_cds <- readRDS(input_file)

cat("Ordering fibroblast cells...\n")

fibroblast_cds <- orderCells(fibroblast_cds)

cat("Pseudotime summary:\n")
print(summary(pData(fibroblast_cds)$Pseudotime))

cat("\nState distribution:\n")
print(table(pData(fibroblast_cds)$State))

cat("\nCell type by state:\n")
print(table(
  pData(fibroblast_cds)$final_annotations,
  pData(fibroblast_cds)$State
))

cat("\nCondition by state:\n")
print(table(
  pData(fibroblast_cds)$condition,
  pData(fibroblast_cds)$State
))

# Save ordered CDS
saveRDS(
  fibroblast_cds,
  file.path(output_dir, "fibroblast_cds_ordered.rds")
)

# Save cell-level pseudotime metadata
pseudotime_df <- pData(fibroblast_cds) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Cell")

write.csv(
  pseudotime_df,
  file.path(output_dir, "fibroblast_pseudotime_metadata.csv"),
  row.names = FALSE
)

# Plot by cell annotation
p1 <- plot_cell_trajectory(
  fibroblast_cds,
  color_by = "final_annotations"
)

ggsave(
  file.path(output_dir, "fibroblast_trajectory_celltype.png"),
  p1,
  width = 9,
  height = 7,
  dpi = 300
)

# Plot by condition
p2 <- plot_cell_trajectory(
  fibroblast_cds,
  color_by = "condition"
)

ggsave(
  file.path(output_dir, "fibroblast_trajectory_condition.png"),
  p2,
  width = 9,
  height = 7,
  dpi = 300
)

p3 <- plot_cell_trajectory(
  fibroblast_cds,
  color_by = "Pseudotime"
)

ggsave(
  file.path(output_dir, "fibroblast_trajectory_pseudotime.png"),
  p3,
  width = 9,
  height = 7,
  dpi = 300
)

cat("\n============================================\n")
cat("Fibroblast cell ordering complete!\n")
cat("Cells:", ncol(fibroblast_cds), "\n")
cat("============================================\n")
