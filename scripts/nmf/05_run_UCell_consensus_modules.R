#!/usr/bin/env Rscript

# ============================================================
# UCell scoring of pooled NMF consensus modules
# Input: annotated combined neonatal + adult tendon Seurat object
# Signatures: 27 consensus modules from the all_12 analysis
# Expression: normalized RNA data layer
# Output: separate Seurat object with UCell scores in metadata
# ============================================================

options(stringsAsFactors = FALSE)
set.seed(123456)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(UCell)
  library(Matrix)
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
  "UCell"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

output_object <- file.path(
  project_dir,
  "nmf_full_data",
  "nmf_fibro_tc_subset_UCell_scored.rds"
)

output_scores <- file.path(output_dir, "UCell_scores_27_modules.rds")
output_matching <- file.path(output_dir, "UCell_module_gene_matching.csv")
output_detection <- file.path(output_dir, "UCell_detected_gene_summary.csv")
output_summary <- file.path(output_dir, "UCell_score_summary.csv")
log_file <- file.path(output_dir, "UCell_run_info.txt")

assay_name <- "RNA"
expression_layer <- "data"
max_rank <- 1500L
chunk_size <- 100L
random_seed <- 123456L
n_cores <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8")))
if (is.na(n_cores) || n_cores < 1L) n_cores <- 1L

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
    paste("UCell run started:", Sys.time()),
    paste("Input Seurat object:", input_file),
    paste("Consensus modules:", modules_file),
    paste("Output Seurat object:", output_object),
    paste("Assay:", assay_name),
    paste("Expression layer:", expression_layer),
    paste("UCell maxRank:", max_rank),
    paste("Chunk size:", chunk_size),
    paste("Allocated CPUs:", n_cores),
    "Scoring method: UCell normalized Mann-Whitney U statistic",
    "Ranks are computed independently within each cell",
    "Original Seurat object is not modified",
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
if (!"umap" %in% Reductions(obj)) {
  stop("The input Seurat object does not contain a UMAP reduction.")
}

original_cells <- colnames(obj)
original_metadata_columns <- colnames(obj[[]])
original_umap <- Embeddings(obj, "umap")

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
if (!identical(colnames(expr_mat), original_cells)) {
  stop("Expression matrix cell order does not match the Seurat object.")
}

log_message(
  "Expression matrix loaded: ", nrow(expr_mat), " genes x ",
  ncol(expr_mat), " cells; class = ", class(expr_mat)[1]
)

# ============================================================
# 3. Load and validate 27 consensus modules
# ============================================================

log_message("Loading all_12 consensus modules.")
modules <- readRDS(modules_file)

if (!is.list(modules) || length(modules) != 27L) {
  stop(
    "Expected exactly 27 consensus modules; found: ",
    length(modules)
  )
}
if (is.null(names(modules)) || any(is.na(names(modules)) | names(modules) == "")) {
  stop("Consensus modules must have non-empty names.")
}

modules <- lapply(modules, function(genes) {
  genes <- trimws(as.character(genes))
  unique(genes[!is.na(genes) & genes != ""])
})

if (any(lengths(modules) == 0L)) {
  stop("At least one consensus module is empty after cleaning.")
}

seurat_genes <- rownames(expr_mat)
matched_modules <- lapply(modules, function(genes) {
  intersect(genes, seurat_genes)
})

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
  "Unique genes across modules: ",
  length(unique(unlist(modules, use.names = FALSE)))
)
log_message(
  "Minimum module gene-match percentage: ",
  min(matching_summary$Match_Percent), "%"
)

if (any(matching_summary$Matched_Genes == 0L)) {
  stop("At least one module has no genes matching the Seurat object.")
}
if (any(matching_summary$Missing_Genes > 0L)) {
  stop(
    "Some consensus module genes are absent from the Seurat expression matrix. ",
    "Review: ", output_matching
  )
}

# ============================================================
# 4. Detection-depth summary
# ============================================================

log_message("Summarizing detected genes per cell.")
detected_per_cell <- Matrix::colSums(expr_mat > 0)

detection_summary <- data.frame(
  metric = c(
    "maxRank",
    "minimum_detected_genes",
    "q25_detected_genes",
    "median_detected_genes",
    "mean_detected_genes",
    "q75_detected_genes",
    "maximum_detected_genes",
    "percent_cells_with_detected_genes_at_least_maxRank"
  ),
  value = c(
    max_rank,
    min(detected_per_cell),
    unname(stats::quantile(detected_per_cell, 0.25)),
    stats::median(detected_per_cell),
    mean(detected_per_cell),
    unname(stats::quantile(detected_per_cell, 0.75)),
    max(detected_per_cell),
    100 * mean(detected_per_cell >= max_rank)
  )
)
write.csv(detection_summary, output_detection, row.names = FALSE)

log_message("UCell maxRank = ", max_rank)
log_message(
  "Cells with at least maxRank detected genes: ",
  round(100 * mean(detected_per_cell >= max_rank), 2), "%"
)

# ============================================================
# 5. Calculate UCell scores
# ============================================================

log_message("Calculating UCell scores for 27 consensus modules.")
log_message("Using assay = ", assay_name, ", slot/layer = ", expression_layer)
log_message("Using ", n_cores, " CPU workers and chunk.size = ", chunk_size)

obj <- UCell::AddModuleScore_UCell(
  obj = obj,
  features = matched_modules,
  maxRank = max_rank,
  chunk.size = chunk_size,
  ncores = n_cores,
  storeRanks = FALSE,
  assay = assay_name,
  slot = expression_layer,
  ties.method = "average",
  missing_genes = "impute",
  force.gc = TRUE,
  name = "_UCell"
)

# Identify newly added UCell columns without assuming their exact naming.
new_metadata_columns <- setdiff(colnames(obj[[]]), original_metadata_columns)
score_columns <- grep("_UCell$", new_metadata_columns, value = TRUE)

if (length(score_columns) != 27L) {
  stop(
    "Expected 27 newly added UCell metadata columns; found: ",
    length(score_columns),
    ". New metadata columns: ", paste(new_metadata_columns, collapse = ", ")
  )
}

if (!identical(colnames(obj), original_cells)) {
  stop("Cell names or ordering changed during UCell scoring.")
}
if (!isTRUE(all.equal(original_umap, Embeddings(obj, "umap")))) {
  stop("Original UMAP coordinates changed during UCell scoring.")
}

u_score_matrix <- as.matrix(obj[[]][, score_columns, drop = FALSE])
rownames(u_score_matrix) <- colnames(obj)
saveRDS(u_score_matrix, output_scores, compress = "gzip")

score_summary <- data.frame(
  Score = score_columns,
  Minimum = vapply(obj[[]][, score_columns, drop = FALSE], min, numeric(1), na.rm = TRUE),
  Median = vapply(obj[[]][, score_columns, drop = FALSE], stats::median, numeric(1), na.rm = TRUE),
  Mean = vapply(obj[[]][, score_columns, drop = FALSE], mean, numeric(1), na.rm = TRUE),
  Maximum = vapply(obj[[]][, score_columns, drop = FALSE], max, numeric(1), na.rm = TRUE),
  stringsAsFactors = FALSE
)
write.csv(score_summary, output_summary, row.names = FALSE)

# ============================================================
# 6. Save scored Seurat object
# ============================================================

log_message("Saving UCell-scored Seurat object.")
saveRDS(obj, output_object, compress = "gzip")

log_message("UCell scoring completed successfully.")
log_message("Cells scored: ", ncol(obj))
log_message("Consensus modules scored: ", length(score_columns))
log_message("UCell metadata columns added: ", length(score_columns))
log_message("Original UMAP retained: TRUE")
log_message("Output Seurat object: ", output_object)
log_message("UCell score matrix: ", output_scores)
log_message("Gene matching report: ", output_matching)
log_message("Detected-gene summary: ", output_detection)
log_message("Score summary: ", output_summary)

cat("\nUCell scoring completed successfully.\n")
cat("Scored Seurat object: ", output_object, "\n", sep = "")
cat("UCell score matrix: ", output_scores, "\n", sep = "")

rm(expr_mat, obj, u_score_matrix)
invisible(gc())
