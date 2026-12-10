
#!/usr/bin/env Rscript

# ============================================================
# 01_create_fibroblast_cds.R
#
# Purpose:
#   Create a fibroblast-specific Monocle2 CellDataSet
#   from the original neonatal Seurat object.
#
# Included populations:
#   - ECM Fibroblast
#   - Fibroblast
#   - Fibroblast Progenitor
# ============================================================

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(SeuratObject)
library(monocle)
library(Biobase)
library(Matrix)

# ------------------------------------------------------------
# 1. File paths
# ------------------------------------------------------------

input_file <- "../neonate_trajectory_refined.rds"
output_dir <- "monocle2_output"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load original neonatal Seurat object
# ------------------------------------------------------------

cat("Loading original neonatal Seurat object...\n")

neonate_obj <- readRDS(input_file)

cat("Original dimensions:\n")
print(dim(neonate_obj))

# ------------------------------------------------------------
# 3. Identify fibroblast populations
# ------------------------------------------------------------

fibroblast_types <- c(
  "ECM Fibroblast",
  "Fibroblast",
  "Fibroblast Progenitor"
)

if (!"final_annotations" %in% colnames(neonate_obj@meta.data)) {
  stop("final_annotations column not found.")
}

cat("\nOriginal cell-type distribution:\n")
print(table(neonate_obj$final_annotations))

# Select fibroblast-associated cells
fibroblast_cells <- colnames(neonate_obj)[
  neonate_obj$final_annotations %in% fibroblast_types
]

if (length(fibroblast_cells) == 0) {
  stop("No fibroblast-associated cells found.")
}

cat("\nSelected fibroblast cells:", length(fibroblast_cells), "\n")

# ------------------------------------------------------------
# 4. Subset Seurat object
# ------------------------------------------------------------

fibroblast_obj <- subset(
  neonate_obj,
  cells = fibroblast_cells
)

cat("\nFibroblast subset dimensions:\n")
print(dim(fibroblast_obj))

cat("\nCell-type distribution:\n")
print(table(fibroblast_obj$final_annotations))

cat("\nCondition distribution:\n")
print(table(fibroblast_obj$condition))

cat("\nCell type by condition:\n")
print(table(
  fibroblast_obj$final_annotations,
  fibroblast_obj$condition
))

# ------------------------------------------------------------
# 5. Extract raw RNA counts
# ------------------------------------------------------------

cat("\nExtracting raw RNA counts...\n")

counts <- LayerData(
  fibroblast_obj,
  assay = "RNA",
  layer = "counts"
)

cat("Count matrix dimensions:\n")
print(dim(counts))

# ------------------------------------------------------------
# 6. Prepare cell metadata
# ------------------------------------------------------------

cat("\nPreparing cell metadata...\n")

cell_metadata <- fibroblast_obj@meta.data

cell_metadata <- cell_metadata[
  colnames(counts),
  ,
  drop = FALSE
]

stopifnot(identical(
  rownames(cell_metadata),
  colnames(counts)
))

pd <- new(
  "AnnotatedDataFrame",
  data = cell_metadata
)

# ------------------------------------------------------------
# 7. Prepare gene metadata
# ------------------------------------------------------------

cat("\nPreparing gene metadata...\n")

gene_metadata <- data.frame(
  gene_short_name = rownames(counts),
  row.names = rownames(counts)
)

fd <- new(
  "AnnotatedDataFrame",
  data = gene_metadata
)

# ------------------------------------------------------------
# 8. Create Monocle2 CellDataSet
# ------------------------------------------------------------

cat("\nCreating fibroblast CellDataSet...\n")

fibroblast_cds <- newCellDataSet(
  counts,
  phenoData = pd,
  featureData = fd,
  expressionFamily = negbinomial.size(),
  lowerDetectionLimit = 0.5
)

# ------------------------------------------------------------
# 9. Estimate size factors
# ------------------------------------------------------------

cat("\nEstimating size factors...\n")

fibroblast_cds <- estimateSizeFactors(fibroblast_cds)

sf <- pData(fibroblast_cds)$Size_Factor

if (any(!is.finite(sf)) || any(sf <= 0)) {
  stop("Invalid size factors detected.")
}

cat("Size factors verified.\n")

# ------------------------------------------------------------
# 10. Report metadata
# ------------------------------------------------------------

cat("\nUCell columns:\n")

ucell_columns <- grep(
  "_UCell$",
  colnames(pData(fibroblast_cds)),
  value = TRUE
)

print(ucell_columns)

cat("\nSCENIC columns:\n")

scenic_columns <- grep(
  "^SCENIC_",
  colnames(pData(fibroblast_cds)),
  value = TRUE
)

cat("Number of SCENIC columns:", length(scenic_columns), "\n")

# ------------------------------------------------------------
# 11. Save CellDataSet
# ------------------------------------------------------------

saveRDS(
  fibroblast_cds,
  file.path(output_dir, "initial_fibroblast_cds.rds")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "01_fibroblast_cds_sessionInfo.txt")
)

cat("\n============================================\n")
cat("Fibroblast CellDataSet successfully created!\n")
cat("Cells:", ncol(fibroblast_cds), "\n")
cat("Genes:", nrow(fibroblast_cds), "\n")
cat("============================================\n")
