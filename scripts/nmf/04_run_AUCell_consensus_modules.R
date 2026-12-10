#!/usr/bin/env Rscript

# ============================================================
# AUCell scoring of pooled NMF consensus modules
# Input: annotated Seurat object (RNA assay, normalized data layer)
# Signatures: 27 modules from all_12 consensus
# Output: new Seurat object with 27 AUCell metadata columns
# ============================================================

options(stringsAsFactors = FALSE)
set.seed(123456)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(AUCell)
  library(Matrix)
  library(BiocParallel)
})

# ============================================================
# 1. Project configuration
# ============================================================

project_dir <- "/scratch/ssaiphoo/nmf_full"

input_file <- file.path(
  project_dir,
  "nmf_full_data",
  "nmf_fibro_tc_subset.rds"
)

modules_file <- file.path(
  project_dir,
  "results",
  "all_12",
  "consensus",
  "consensus_modules.rds"
)

output_dir <- file.path(
  project_dir,
  "results",
  "all_12",
  "consensus",
  "AUCell"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

output_object <- file.path(
  project_dir,
  "nmf_full_data",
  "nmf_fibro_tc_subset_AUCell_scored.rds"
)

output_auc <- file.path(output_dir, "AUCell_scores_27_modules.rds")
output_matching <- file.path(output_dir, "AUCell_module_gene_matching.csv")
output_detection <- file.path(output_dir, "AUCell_detected_gene_summary.csv")
log_file <- file.path(output_dir, "AUCell_run_info.txt")

assay_name <- "RNA"
expression_layer <- "data"
auc_fraction <- 0.05
random_seed <- 123456

# Use the number of CPUs allocated by SLURM; default to 4 interactively.
n_cores <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")))
if (is.na(n_cores) || n_cores < 1) n_cores <- 1L

# ============================================================
# 2. Logging and input validation
# ============================================================

log_message <- function(...) {
  message_text <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste0(..., collapse = "")
  )
  cat(message_text, "\n")
  cat(message_text, "\n", file = log_file, append = TRUE)
  flush.console()
}

writeLines(
  c(
    paste("AUCell run started:", Sys.time()),
    paste("Input Seurat object:", input_file),
    paste("Consensus modules:", modules_file),
    paste("Output Seurat object:", output_object),
    paste("Assay:", assay_name),
    paste("Expression layer:", expression_layer),
    paste("AUCell top-rank fraction:", auc_fraction),
    paste("Random seed:", random_seed),
    paste("Allocated CPUs:", n_cores),
    "-----------------------------------------------"
  ),
  log_file
)

if (!file.exists(input_file)) {
  stop("Input Seurat object not found: ", input_file)
}
if (!file.exists(modules_file)) {
  stop("Consensus modules file not found: ", modules_file)
}
if (file.exists(output_object)) {
  stop(
    "Output object already exists; refusing to overwrite it: ",
    output_object,
    "\nMove or rename the existing output before rerunning."
  )
}

# ============================================================
# 3. Load Seurat object and normalized expression matrix
# ============================================================

log_message("Loading annotated Seurat object.")
obj <- readRDS(input_file)

if (!inherits(obj, "Seurat")) {
  stop("The input RDS is not a Seurat object.")
}
if (!assay_name %in% Assays(obj)) {
  stop("Assay not found in Seurat object: ", assay_name)
}
if (!expression_layer %in% Layers(obj[[assay_name]])) {
  stop(
    "RNA data layer not found. Available layers: ",
    paste(Layers(obj[[assay_name]]), collapse = ", ")
  )
}

expr_mat <- GetAssayData(
  obj,
  assay = assay_name,
  layer = expression_layer
)

if (is.null(rownames(expr_mat)) || is.null(colnames(expr_mat))) {
  stop("Expression matrix must have gene and cell names.")
}
if (anyDuplicated(rownames(expr_mat))) {
  stop("Duplicated gene names detected in the expression matrix.")
}
if (!identical(colnames(expr_mat), colnames(obj))) {
  stop("Expression matrix cell order does not match the Seurat object.")
}

log_message(
  "Expression matrix loaded: ", nrow(expr_mat), " genes x ",
  ncol(expr_mat), " cells; class = ", class(expr_mat)[1]
)

# AUCell recommends checking the number of detected genes per cell
# relative to aucMaxRank. The standard AUCell default is the top 5%.
auc_max_rank <- ceiling(auc_fraction * nrow(expr_mat))
detected_per_cell <- Matrix::colSums(expr_mat > 0)

detection_summary <- data.frame(
  metric = c(
    "aucMaxRank",
    "minimum_detected_genes",
    "q25_detected_genes",
    "median_detected_genes",
    "mean_detected_genes",
    "q75_detected_genes",
    "maximum_detected_genes",
    "percent_cells_with_detected_genes_at_least_aucMaxRank"
  ),
  value = c(
    auc_max_rank,
    min(detected_per_cell),
    unname(stats::quantile(detected_per_cell, 0.25)),
    stats::median(detected_per_cell),
    mean(detected_per_cell),
    unname(stats::quantile(detected_per_cell, 0.75)),
    max(detected_per_cell),
    100 * mean(detected_per_cell >= auc_max_rank)
  )
)

write.csv(detection_summary, output_detection, row.names = FALSE)
log_message(
  "AUCell aucMaxRank = ", auc_max_rank,
  " (", auc_fraction * 100, "% of ", nrow(expr_mat), " genes)."
)
log_message(
  "Cells with at least aucMaxRank detected genes: ",
  round(100 * mean(detected_per_cell >= auc_max_rank), 2), "%"
)

# ============================================================
# 4. Load and validate the 27 consensus modules
# ============================================================

log_message("Loading 27 all_12 consensus modules.")
modules <- readRDS(modules_file)

if (!is.list(modules) || length(modules) != 27) {
  stop("Expected exactly 27 consensus modules; found: ", length(modules))
}
if (is.null(names(modules)) || any(is.na(names(modules)) | names(modules) == "")) {
  stop("Consensus modules must have non-empty names.")
}

modules <- lapply(modules, function(genes) {
  genes <- trimws(as.character(genes))
  unique(genes[!is.na(genes) & genes != ""])
})

if (any(lengths(modules) == 0)) {
  stop("At least one consensus module is empty after cleaning.")
}

seurat_genes <- rownames(expr_mat)
matched_modules <- lapply(modules, function(genes) intersect(genes, seurat_genes))

matching_summary <- data.frame(
  Module = names(modules),
  Module_Size = lengths(modules),
  Matched_Genes = lengths(matched_modules),
  Missing_Genes = lengths(modules) - lengths(matched_modules),
  Match_Percent = round(100 * lengths(matched_modules) / lengths(modules), 2),
  stringsAsFactors = FALSE
)

write.csv(matching_summary, output_matching, row.names = FALSE)

log_message("Consensus modules loaded: ", length(modules))
log_message(
  "Total unique genes across modules: ",
  length(unique(unlist(modules, use.names = FALSE)))
)
log_message(
  "Minimum module gene-match percentage: ",
  min(matching_summary$Match_Percent), "%"
)

if (any(matching_summary$Missing_Genes > 0)) {
  stop(
    "Some consensus module genes are absent from the Seurat expression matrix. ",
    "Review: ", output_matching
  )
}

# ============================================================
# 5. Build per-cell gene rankings
# ============================================================

log_message("Building AUCell gene rankings.")
set.seed(random_seed)

workers <- max(1L, min(n_cores, 8L))
bp_param <- BiocParallel::MulticoreParam(
  workers = workers,
  progressbar = TRUE
)

rankings <- AUCell::AUCell_buildRankings(
  exprMat = expr_mat,
  plotStats = FALSE,
  splitByBlocks = TRUE,
  BPPARAM = bp_param,
  verbose = TRUE
)

log_message("AUCell rankings completed.")

# ============================================================
# 6. Calculate AUC for all consensus modules
# ============================================================

log_message(
  "Calculating AUCell scores for ", length(matched_modules), " modules."
)

cells_auc <- AUCell::AUCell_calcAUC(
  geneSets = matched_modules,
  rankings = rankings,
  nCores = 1,
  normAUC = TRUE,
  aucMaxRank = auc_max_rank,
  verbose = TRUE
)

auc_matrix <- AUCell::getAUC(cells_auc)

if (!all(names(matched_modules) %in% rownames(auc_matrix))) {
  stop("One or more consensus modules are missing from the AUCell score matrix.")
}
if (!all(colnames(obj) %in% colnames(auc_matrix))) {
  stop("One or more Seurat cells are missing from the AUCell score matrix.")
}

auc_matrix <- auc_matrix[names(matched_modules), colnames(obj), drop = FALSE]

# Add one metadata column per module, preserving original cell order.
auc_metadata <- as.data.frame(t(auc_matrix), check.names = FALSE)
colnames(auc_metadata) <- paste0("AUCell_", names(matched_modules))
rownames(auc_metadata) <- colnames(obj)

if (!identical(rownames(auc_metadata), colnames(obj))) {
  stop("AUCell metadata rows are not aligned with Seurat cell order.")
}

existing_score_columns <- intersect(colnames(auc_metadata), colnames(obj[[]]))
if (length(existing_score_columns) > 0) {
  stop(
    "AUCell metadata columns already exist in the input object: ",
    paste(existing_score_columns, collapse = ", ")
  )
}

obj <- SeuratObject::AddMetaData(
  object = obj,
  metadata = auc_metadata
)

# Save the AUC matrix separately for convenient downstream use.
saveRDS(auc_matrix, output_auc, compress = "gzip")

# ============================================================
# 7. Validate and save scored Seurat object
# ============================================================

score_columns <- paste0("AUCell_", names(matched_modules))
if (!all(score_columns %in% colnames(obj[[]]))) {
  stop("Not all AUCell score columns were added to Seurat metadata.")
}

if (!"umap" %in% Reductions(obj)) {
  stop("Original UMAP reduction is unexpectedly missing.")
}

log_message("Saving AUCell-scored Seurat object.")
saveRDS(obj, output_object, compress = "gzip")

log_message("AUCell scoring completed successfully.")
log_message("Cells scored: ", ncol(obj))
log_message("Consensus modules scored: ", length(score_columns))
log_message("AUCell metadata columns added: ", length(score_columns))
log_message("Original UMAP retained: TRUE")
log_message("Output Seurat object: ", output_object)
log_message("AUC matrix: ", output_auc)
log_message("Gene matching report: ", output_matching)
log_message("Detected-gene summary: ", output_detection)

cat("\nAUCell scoring completed successfully.\n")
cat("Scored Seurat object: ", output_object, "\n", sep = "")
cat("AUC matrix: ", output_auc, "\n", sep = "")

rm(expr_mat, rankings, cells_auc, auc_matrix, auc_metadata, obj)
invisible(gc())
