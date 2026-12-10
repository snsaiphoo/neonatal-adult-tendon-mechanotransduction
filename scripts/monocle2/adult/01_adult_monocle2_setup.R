# ============================================================
# 01_adult_monocle2_setup.R
#
# Adult tendon injury trajectory analysis using Monocle2
#
# Dataset: Adult tendon
# Conditions: Control (WT) and Injured
#
# Input:
#   adult_trajectory_refined.rds
#
# Output:
#   adult_cds_initial.rds
#
# Monocle version: 2.38.0
# Seurat version: 5.5.1
# ============================================================


# ============================================================
# 1. Load packages
# ============================================================

library(Seurat)
library(monocle)
library(Biobase)
library(Matrix)


# ============================================================
# 2. Define directories
# ============================================================

data_dir <- getwd()

output_dir <- file.path(data_dir, "monocle2_output")

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}


# ============================================================
# 3. Load refined adult Seurat object
# ============================================================

adult_obj <- readRDS(
  file.path(data_dir, "adult_trajectory_refined.rds")
)

dim(adult_obj)

table(Idents(adult_obj))


# ============================================================
# 4. Extract raw RNA counts
# ============================================================

adult_counts <- GetAssayData(
  adult_obj,
  assay = "RNA",
  layer = "counts"
)

dim(adult_counts)

# Confirm non-negative integer counts

stopifnot(min(adult_counts) >= 0)

stopifnot(
  all(adult_counts@x == round(adult_counts@x))
)


# ============================================================
# 5. Extract cell metadata
# ============================================================

adult_pd <- adult_obj@meta.data

# Confirm barcode alignment

stopifnot(
  identical(
    colnames(adult_counts),
    rownames(adult_pd)
  )
)

# Confirm required metadata columns

required_columns <- c(
  "final_annotations",
  "condition",
  "dataset",
  "YAP_TEAD_UCell",
  "Integrin_FAK_UCell",
  "TGFb_Core_UCell"
)

stopifnot(
  all(required_columns %in% colnames(adult_pd))
)

# Check missing annotations and conditions

stopifnot(
  sum(is.na(adult_pd$final_annotations)) == 0
)

stopifnot(
  sum(is.na(adult_pd$condition)) == 0
)


# ============================================================
# 6. Create Monocle2 phenotype data
# ============================================================

pd <- new(
  "AnnotatedDataFrame",
  data = adult_pd
)


# ============================================================
# 7. Create Monocle2 feature data
# ============================================================

gene_annotation <- data.frame(
  gene_short_name = rownames(adult_counts),
  row.names = rownames(adult_counts)
)

fd <- new(
  "AnnotatedDataFrame",
  data = gene_annotation
)


# ============================================================
# 8. Construct Monocle2 CellDataSet
# ============================================================

adult_cds <- newCellDataSet(
  adult_counts,
  phenoData = pd,
  featureData = fd,
  expressionFamily = negbinomial.size(),
  lowerDetectionLimit = 0.5
)


# ============================================================
# 9. Verify CellDataSet
# ============================================================

adult_cds

dim(exprs(adult_cds))

table(pData(adult_cds)$final_annotations)

table(pData(adult_cds)$condition)


# ============================================================
# 10. Save initial Monocle2 object
# ============================================================

saveRDS(
  adult_cds,
  file = file.path(
    output_dir,
    "adult_cds_initial.rds"
  )
)

cat(
  "\nAdult Monocle2 CellDataSet successfully created!\n"
)
