
#!/usr/bin/env Rscript

# ============================================================
# 02_fibroblast_ordering_genes.R
#
# Purpose:
#   Estimate gene dispersions and select ordering genes
#   for the neonatal fibroblast Monocle2 trajectory.
# ============================================================

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(Biobase)
library(dplyr)

input_file <- "monocle2_output/initial_fibroblast_cds.rds"
output_dir <- "monocle2_output"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Load CellDataSet
# ------------------------------------------------------------

cat("Loading fibroblast CellDataSet...\n")

fibroblast_cds <- readRDS(input_file)

cat("Cells:", ncol(fibroblast_cds), "\n")
cat("Genes:", nrow(fibroblast_cds), "\n")

# ------------------------------------------------------------
# 2. Estimate dispersions
# ------------------------------------------------------------

cat("\nEstimating gene dispersions...\n")

fibroblast_cds <- estimateDispersions(
  fibroblast_cds,
  cores = 1
)

cat("Dispersion estimation completed!\n")

# ------------------------------------------------------------
# 3. Generate dispersion table
# ------------------------------------------------------------

cat("\nGenerating dispersion table...\n")

disp_table <- dispersionTable(fibroblast_cds)

write.csv(
  disp_table,
  file.path(output_dir, "fibroblast_dispersion_table.csv"),
  row.names = FALSE
)

cat("\nDispersion table dimensions:\n")
print(dim(disp_table))

# ------------------------------------------------------------
# 4. Select ordering genes
# ------------------------------------------------------------

cat("\nSelecting ordering genes...\n")

ordering_genes <- subset(
  disp_table,
  mean_expression >= 0.1 &
    dispersion_empirical >= dispersion_fit
)

cat("\nNumber of ordering genes:\n")
print(nrow(ordering_genes))

# ------------------------------------------------------------
# 5. Apply ordering filter
# ------------------------------------------------------------

fibroblast_cds <- setOrderingFilter(
  fibroblast_cds,
  ordering_genes$gene_id
)

# ------------------------------------------------------------
# 6. Save results
# ------------------------------------------------------------

write.csv(
  ordering_genes,
  file.path(output_dir, "fibroblast_ordering_genes.csv"),
  row.names = FALSE
)

saveRDS(
  fibroblast_cds,
  file.path(output_dir, "fibroblast_cds_ordering_genes.rds")
)

cat("\n============================================\n")
cat("Fibroblast ordering-gene selection complete!\n")
cat("Ordering genes:", nrow(ordering_genes), "\n")
cat("============================================\n")
