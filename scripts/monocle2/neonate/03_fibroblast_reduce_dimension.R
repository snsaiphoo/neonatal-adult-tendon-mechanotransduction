
#!/usr/bin/env Rscript

# ============================================================
# 03_fibroblast_reduce_dimension.R
#
# Purpose:
#   Perform DDRTree dimensionality reduction on the
#   neonatal fibroblast-specific CellDataSet.
# ============================================================

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(Biobase)

input_file <- "monocle2_output/fibroblast_cds_ordering_genes.rds"
output_dir <- "monocle2_output"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading fibroblast CellDataSet...\n")

fibroblast_cds <- readRDS(input_file)

cat("Cells:", ncol(fibroblast_cds), "\n")
cat("Genes:", nrow(fibroblast_cds), "\n")

cat(
  "Ordering genes:",
  sum(fData(fibroblast_cds)$use_for_ordering, na.rm = TRUE),
  "\n"
)

# ------------------------------------------------------------
# 1. DDRTree dimensionality reduction
# ------------------------------------------------------------

cat("\nRunning fibroblast DDRTree dimensionality reduction...\n")

fibroblast_cds <- reduceDimension(
  fibroblast_cds,
  max_components = 2,
  method = "DDRTree",
  norm_method = "log",
  scaling = TRUE,
  verbose = TRUE
)

cat("\nDDRTree reduction completed!\n")

# ------------------------------------------------------------
# 2. Save reduced CellDataSet
# ------------------------------------------------------------

saveRDS(
  fibroblast_cds,
  file.path(output_dir, "fibroblast_cds_ddrtree.rds")
)

cat("\n============================================\n")
cat("Fibroblast DDRTree reduction complete!\n")
cat("Cells:", ncol(fibroblast_cds), "\n")
cat("Genes:", nrow(fibroblast_cds), "\n")
cat("============================================\n")
