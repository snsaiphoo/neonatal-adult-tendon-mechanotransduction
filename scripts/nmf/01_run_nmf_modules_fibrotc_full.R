#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(NMF)
})

# ============================================================
# NMF gene-module identification
# Input: combined neonatal + adult tendon Seurat object
# Method: nsNMF
# Ranks: 25 to 5, descending
# Input matrix: ScaleData expression with negative values truncated to zero
#
# Every rank is saved, regardless of acceptance status.
# Acceptance criterion: every module has >= minimum_genes genes.
# A failed rank is recorded as REJECTED, but does not stop the sweep.
# ============================================================

# ============================================================
# 1. COMMAND-LINE ARGUMENTS
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Usage: Rscript run_nmf_modules_fibrotc_full.R <input_rds> <output_dir>")
}

# Input Seurat object
input_file <- normalizePath(args[1], mustWork = TRUE)

# Output directory
output_dir <- args[2]

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

output_dir <- normalizePath(output_dir, mustWork = TRUE)

log_file <- file.path(output_dir, "nmf_run_info.txt")
summary_file <- file.path(output_dir, "rank_summary.csv")

assay <- "RNA"
n_features <- 2000
min_rank <- 5
max_rank <- 25
seed_use <- 123456
minimum_genes <- 5
nmf_method <- "nsnmf"
nmf_nrun <- 1

# 2. Logging
log_message <- function(...) {
  msg <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste0(..., collapse = "")
  )
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
  flush.console()
}

checkpoint_files <- file.path(
  output_dir,
  paste0("nmf_rank_", min_rank:max_rank, ".rds")
)
has_checkpoints <- any(file.exists(checkpoint_files))

if (!file.exists(log_file) || !has_checkpoints) {
  writeLines(
    c(
      paste("Run started:", Sys.time()),
      paste("Input:", input_file),
      paste("Output:", output_dir),
      paste("Rank range:", min_rank, "to", max_rank),
      paste("Variable genes:", n_features),
      paste("NMF method:", nmf_method),
      paste("NMF runs per rank:", nmf_nrun),
      paste("Base seed:", seed_use),
      paste("Minimum module size:", minimum_genes),
      "Input: ScaleData RNA expression; negative values truncated to zero",
      "Preprocessing: ScaleData with negative values truncated to zero",
      "Module assignment: original ranked-gene rule",
      "Acceptance: all modules must meet minimum module size",
      "All ranks are saved regardless of acceptance status",
      "-----------------------------------------------"
    ),
    log_file
  )
} else {
  log_message("Existing checkpoints detected; checking ranks.")
}

# 3. Load Seurat object
log_message("Checking input file.")
if (!file.exists(input_file)) {
  stop("Input file does not exist: ", input_file)
}

log_message("Loading combined Seurat object.")
obj <- readRDS(input_file)

if (!assay %in% Assays(obj)) {
  stop("Assay not found: ", assay)
}

DefaultAssay(obj) <- assay
log_message(
  "Cells: ", ncol(obj),
  " | Features: ", nrow(obj),
  " | Assay: ", assay
)

# 4. Join Seurat v5 RNA layers
log_message("Checking RNA assay layers.")
rna_layers <- Layers(obj[[assay]])
log_message("RNA layers before joining: ", paste(rna_layers, collapse = ", "))

if (length(rna_layers) > 1) {
  log_message("Joining RNA assay layers.")
  obj[[assay]] <- JoinLayers(obj[[assay]])
}

log_message(
  "RNA layers after joining: ",
  paste(Layers(obj[[assay]]), collapse = ", ")
)

# 5. Normalize expression
log_message("Running NormalizeData.")
obj <- NormalizeData(
  obj,
  assay = assay,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

# 6. Select variable genes
log_message("Finding variable features.")
obj <- FindVariableFeatures(
  obj,
  assay = assay,
  selection.method = "vst",
  nfeatures = n_features,
  verbose = FALSE
)

var_genes <- VariableFeatures(obj, assay = assay)
if (length(var_genes) == 0) {
  stop("No variable genes were selected.")
}

log_message("Selected ", length(var_genes), " variable genes.")
write.csv(
  data.frame(gene = var_genes),
  file.path(output_dir, "variable_genes.csv"),
  row.names = FALSE
)

# 7. Scale variable genes, matching the original function.
# ScaleData centers/scales each gene; negative scaled values are then
# truncated to zero to create the nonnegative NMF input matrix.
log_message("Running ScaleData on the selected variable genes.")
obj <- ScaleData(
  obj,
  assay = assay,
  features = var_genes,
  do.center = TRUE,
  do.scale = TRUE,
  verbose = FALSE
)

log_message("Extracting scaled expression from the scale.data layer.")
scaled_expr <- GetAssayData(obj, assay = assay, layer = "scale.data")
scaled_expr <- scaled_expr[var_genes, , drop = FALSE]

if (any(!is.finite(scaled_expr))) {
  stop("Non-finite scaled expression values detected.")
}

log_message(
  "Scaled expression matrix: ", nrow(scaled_expr),
  " genes x ", ncol(scaled_expr), " cells."
)

rm(obj)
invisible(gc())

log_message("Converting scaled expression matrix to dense format.")
nmf_mat <- as.matrix(scaled_expr)
rm(scaled_expr)
invisible(gc())

n_negative <- sum(nmf_mat < 0)
log_message("Negative scaled values before truncation: ", n_negative)

# Match the original function: replace all negative scaled values with zero.
nmf_mat[nmf_mat < 0] <- 0

if (any(nmf_mat < 0)) {
  stop("NMF input contains negative values after truncation.")
}
if (any(!is.finite(nmf_mat))) {
  stop("NMF input contains non-finite values.")
}

log_message(
  "NMF matrix ready after truncation: ", nrow(nmf_mat),
  " genes x ", ncol(nmf_mat), " cells."
)

# 8. Original ranked-gene module-assignment rule
extract_modules <- function(model) {
  mat <- NMF::basis(model)

  if (is.null(rownames(mat))) {
    stop("NMF basis matrix is missing gene names.")
  }

  module_names <- paste0("Module", seq_len(ncol(mat)))
  colnames(mat) <- module_names

  # Rank genes within each module by decreasing basis loading.
  ranked_genes <- lapply(seq_len(ncol(mat)), function(j) {
    rownames(mat)[order(mat[, j], decreasing = TRUE)]
  })
  names(ranked_genes) <- module_names

  # Assign each gene to its strongest-loading module.
  best_module <- max.col(mat, ties.method = "first")
  names(best_module) <- rownames(mat)

  # Retain genes until the first gene whose strongest assignment
  # belongs to another module. This preserves the original rule.
  modules <- lapply(seq_along(ranked_genes), function(j) {
    genes <- ranked_genes[[j]]
    first_other <- which(best_module[genes] != j)[1]

    if (length(first_other) == 0 || is.na(first_other)) {
      return(genes)
    } else if (first_other == 1) {
      return(character(0))
    } else {
      return(genes[seq_len(first_other - 1)])
    }
  })

  names(modules) <- module_names
  modules
}

# 9. Rebuild rank summary from all saved checkpoints
rebuild_rank_summary <- function() {
  checkpoint_paths <- list.files(
    output_dir,
    pattern = "^nmf_rank_[0-9]+\\.rds$",
    full.names = TRUE
  )

  summary_rows <- lapply(checkpoint_paths, function(path) {
    checkpoint <- tryCatch(
      readRDS(path),
      error = function(e) {
        log_message(
          "WARNING: Could not read checkpoint ", basename(path),
          ": ", conditionMessage(e)
        )
        NULL
      }
    )

    if (is.null(checkpoint) ||
        is.null(checkpoint$modules) ||
        is.null(checkpoint$rank)) {
      return(NULL)
    }

    module_sizes <- if (!is.null(checkpoint$module_sizes)) {
      checkpoint$module_sizes
    } else {
      lengths(checkpoint$modules)
    }

    rank_value <- checkpoint$rank
    n_passing <- sum(module_sizes >= minimum_genes)
    accepted <- n_passing == rank_value

    seed_value <- NA_integer_
    if (!is.null(checkpoint$parameters$seed)) {
      seed_value <- checkpoint$parameters$seed
    }

    data.frame(
      rank = rank_value,
      total_modules = length(module_sizes),
      modules_ge_minimum = n_passing,
      modules_lt_minimum = sum(module_sizes < minimum_genes),
      empty_modules = sum(module_sizes == 0),
      rank_accepted = accepted,
      seed = seed_value,
      stringsAsFactors = FALSE
    )
  })

  summary_rows <- Filter(Negate(is.null), summary_rows)
  if (length(summary_rows) == 0) {
    return(invisible(NULL))
  }

  rank_summary <- do.call(rbind, summary_rows)
  rank_summary <- rank_summary[order(rank_summary$rank), , drop = FALSE]
  rownames(rank_summary) <- NULL

  write.csv(rank_summary, summary_file, row.names = FALSE)
  invisible(rank_summary)
}

# Rebuild summary from existing checkpoints before resuming.
rebuild_rank_summary()

# 10. Run ranks in ascending order, saving every completed rank
for (rank in seq(max_rank, min_rank, by = -1)) {
  rank_start <- Sys.time()

  log_message("-----------------------------------------------")
  log_message("Starting NMF rank = ", rank)

  checkpoint_file <- file.path(
    output_dir,
    paste0("nmf_rank_", rank, ".rds")
  )
  modules_file <- file.path(
    output_dir,
    paste0("nmf_rank_", rank, "_modules.csv")
  )

  # Skip only if both outputs exist.
  if (file.exists(checkpoint_file) && file.exists(modules_file)) {
    log_message(
      "Checkpoint and module CSV exist for rank ", rank,
      "; skipping."
    )
    next
  }

  # Preserve the current script's rank-specific seed scheme.
  rank_seed <- seed_use
  set.seed(rank_seed)

  log_message(
    "Fitting nsNMF: rank = ", rank,
    " | seed = ", rank_seed
  )

  res <- NMF::nmf(
    nmf_mat,
    rank = rank,
    method = nmf_method,
    nrun = nmf_nrun,
    .opt = "vP8",
    seed = rank_seed
  )

  log_message("NMF fit completed for rank ", rank, ".")

  modules <- extract_modules(res)
  module_sizes <- lengths(modules)

  log_message("Module sizes: ", paste(module_sizes, collapse = ", "))

  # Original acceptance criterion: all modules >= minimum_genes.
  n_modules_passing <- sum(module_sizes >= minimum_genes)
  rank_accepted <- n_modules_passing == rank

  log_message(
    "Modules with at least ", minimum_genes, " genes: ",
    n_modules_passing, "/", rank
  )
  log_message(
    "Rank ", rank, " status: ",
    if (rank_accepted) "ACCEPTED" else "REJECTED"
  )

  if (any(module_sizes == 0)) {
    log_message(
      "WARNING: Empty modules: ",
      paste(names(modules)[module_sizes == 0], collapse = ", ")
    )
  }

  if (any(module_sizes < minimum_genes)) {
    log_message(
      "WARNING: Modules below minimum size: ",
      paste(names(modules)[module_sizes < minimum_genes], collapse = ", ")
    )
  }

  # Save checkpoint regardless of acceptance status.
  checkpoint <- list(
    rank = rank,
    model = res,
    modules = modules,
    module_sizes = module_sizes,
    n_modules_passing = n_modules_passing,
    rank_accepted = rank_accepted,
    variable_genes = var_genes,
    parameters = list(
      assay = assay,
      n_features = n_features,
      seed = rank_seed,
      method = nmf_method,
      nrun = nmf_nrun,
      input = "ScaleData RNA expression; negative values truncated to zero",
      minimum_genes = minimum_genes
    )
  )

  tmp_checkpoint <- paste0(checkpoint_file, ".tmp")
  saveRDS(checkpoint, file = tmp_checkpoint)

  if (!file.rename(tmp_checkpoint, checkpoint_file)) {
    stop("Failed to finalize checkpoint: ", checkpoint_file)
  }

  log_message("Saved checkpoint: ", checkpoint_file)

  # Save long-format gene assignments.
  # Empty modules contribute zero rows to this CSV but remain
  # represented in the checkpoint and rank summary.
  module_dfs <- lapply(names(modules), function(module_name) {
    genes <- modules[[module_name]]

    if (length(genes) == 0) {
      return(NULL)
    }

    data.frame(
      module = rep(module_name, length(genes)),
      gene = genes,
      stringsAsFactors = FALSE
    )
  })

  module_dfs <- Filter(Negate(is.null), module_dfs)

  if (length(module_dfs) > 0) {
    modules_df <- do.call(rbind, module_dfs)
  } else {
    modules_df <- data.frame(
      module = character(0),
      gene = character(0)
    )
  }

  write.csv(modules_df, modules_file, row.names = FALSE)
  log_message("Saved modules: ", modules_file)

  # Update the cumulative summary after each rank.
  rebuild_rank_summary()

  rank_elapsed <- as.numeric(
    difftime(Sys.time(), rank_start, units = "mins")
  )

  log_message(
    "Completed rank ", rank,
    " in ", round(rank_elapsed, 2), " minutes."
  )

  # Stop at the first rank where every module has >= 5 genes
  if (rank_accepted) {
    log_message(
      "First accepted rank found: ", rank,
      ". Stopping rank sweep."
    )
  break
  }
}

# 11. Finish
log_message("-----------------------------------------------")
log_message("NMF rank sweep completed.")
log_message("Rank summary: ", summary_file)
log_message("Output directory: ", output_dir)
