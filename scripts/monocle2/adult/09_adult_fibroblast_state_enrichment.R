
# ============================================================
# 09_adult_fibroblast_state_enrichment.R
#
# Calculate average expression and detection percentage
# for genes across Monocle2 States 1-5.
#
# Rank candidate state-enriched genes.
# ============================================================


# 1. Load packages --------------------------------------------

.libPaths(c(
  "~/R/monocle2_legacy",
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(Biobase)
library(Matrix)
library(dplyr)


# 2. Directories ----------------------------------------------

output_dir <- "monocle2_output/fibroblast_focus"

dir.create(
  file.path(output_dir, "state_markers"),
  showWarnings = FALSE,
  recursive = TRUE
)


# 3. Load trajectory and differential expression results ------

adult_fibro_cds <- readRDS(
  file.path(
    output_dir,
    "adult_fibro_cds_preliminary_states.rds"
  )
)

state_markers <- read.csv(
  file.path(output_dir, "state_differential_expression.csv"),
  row.names = 1,
  check.names = FALSE
)

# Expression matrix
expr <- exprs(adult_fibro_cds)

# Cell metadata
metadata <- pData(adult_fibro_cds)

states <- sort(unique(as.character(metadata$State)))

cat("States:", paste(states, collapse = ", "), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Cells:", ncol(expr), "\n")


# 4. Calculate expression summaries ---------------------------

mean_expression <- matrix(
  NA_real_,
  nrow = nrow(expr),
  ncol = length(states),
  dimnames = list(rownames(expr), states)
)

pct_expression <- mean_expression

for (s in states) {

  cat("Calculating expression for State", s, "\n")

  cells <- which(as.character(metadata$State) == s)

  state_expr <- expr[, cells, drop = FALSE]
  
  mean_expression[, s] <- Matrix::rowSums(state_expr) /
  ncol(state_expr)

  pct_expression[, s] <- (
    Matrix::rowSums(state_expr != 0) / ncol(state_expr)
  ) * 100
  
}


# 5. Create combined expression table --------------------------

gene_info <- data.frame(
  gene_id = rownames(expr),
  stringsAsFactors = FALSE
)

# Add gene symbols from differential expression results
gene_info$gene_short_name <- state_markers[
  match(gene_info$gene_id, rownames(state_markers)),
  "gene_short_name"
]

gene_info$qval <- state_markers[
  match(gene_info$gene_id, rownames(state_markers)),
  "qval"
]

expression_summary <- gene_info

for (s in states) {

  expression_summary[[paste0("State", s, "_mean")]] <-
    mean_expression[, s]

  expression_summary[[paste0("State", s, "_pct")]] <-
    pct_expression[, s]
}


# 6. Calculate state enrichment -------------------------------

for (s in states) {

  other_states <- setdiff(states, s)

  other_means <- mean_expression[, other_states, drop = FALSE]

  max_other_mean <- apply(
    other_means,
    1,
    max
  )

  expression_summary[[paste0("State", s, "_enrichment")]] <-
    mean_expression[, s] - max_other_mean
}


# 7. Save complete expression summary -------------------------

write.csv(
  expression_summary,
  file.path(output_dir, "state_markers",
            "all_genes_state_expression_summary.csv"),
  row.names = FALSE
)


# 8. Generate candidate markers for each state ----------------

for (s in states) {

  enrichment_column <- paste0("State", s, "_enrichment")
  mean_column <- paste0("State", s, "_mean")
  pct_column <- paste0("State", s, "_pct")

  candidates <- expression_summary %>%
    filter(
      !is.na(qval),
      qval < 0.05,
      .data[[mean_column]] >= 0.1,
      .data[[enrichment_column]] > 0
    ) %>%
    arrange(desc(.data[[enrichment_column]]))

  top_candidates <- head(candidates, 25)

  write.csv(
    top_candidates,
    file.path(
      output_dir,
      "state_markers",
      paste0("state_", s, "_top_markers.csv")
    ),
    row.names = FALSE
  )

  cat("\n------------------------------------\n")
  cat("TOP MARKERS: STATE", s, "\n")
  cat("------------------------------------\n")

  print(
    top_candidates %>%
      select(
        gene_short_name,
        qval,
        all_of(mean_column),
        all_of(pct_column),
        all_of(enrichment_column)
      )
  )
}


cat("\nState-specific expression summaries saved.\n")
