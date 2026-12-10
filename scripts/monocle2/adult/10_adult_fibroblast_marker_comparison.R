
# ============================================================
# 10_adult_fibroblast_marker_comparison.R
#
# Compare representative fibroblast marker genes across:
# 1. Cell annotations
# 2. Control vs Injured
# 3. Monocle2 states
# 4. Annotation within each condition
# ============================================================


# 1. Packages -------------------------------------------------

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
library(ggplot2)


# 2. Load object ----------------------------------------------

output_dir <- "monocle2_output/fibroblast_focus"

adult_fibro_cds <- readRDS(
  file.path(
    output_dir,
    "adult_fibro_cds_preliminary_states.rds"
  )
)

expr <- exprs(adult_fibro_cds)
metadata <- pData(adult_fibro_cds)
features <- fData(adult_fibro_cds)


# 3. Select genes ---------------------------------------------

genes_to_check <- c(
  "Dcn", "Pi16", "Myoc", "Mfap5",
  "Prg4", "Fn1", "Has1",
  "Col3a1", "Lum", "Igf1", "Dpt",
  "Col1a1", "Postn", "Tnc", "Col12a1",
  "Gsn", "Mgp", "Lama2"
)

# Match gene symbols to expression matrix rows
gene_symbols <- as.character(features$gene_short_name)

gene_indices <- match(
  genes_to_check,
  gene_symbols
)

missing_genes <- genes_to_check[is.na(gene_indices)]

if (length(missing_genes) > 0) {
  cat(
    "\nGenes not found:",
    paste(missing_genes, collapse = ", "),
    "\n"
  )
}

gene_indices <- gene_indices[!is.na(gene_indices)]

selected_symbols <- gene_symbols[gene_indices]

gene_expr <- expr[gene_indices, , drop = FALSE]

rownames(gene_expr) <- selected_symbols


# 4. Summary function -----------------------------------------

summarize_expression <- function(group_variable, comparison_name) {

  groups <- unique(as.character(group_variable))

  results <- list()

  for (g in groups) {

    cells <- which(as.character(group_variable) == g)

    if (length(cells) == 0) next

    subset_expr <- gene_expr[, cells, drop = FALSE]

    mean_values <- Matrix::rowSums(subset_expr) /
      length(cells)

    pct_values <- Matrix::rowSums(subset_expr != 0) /
      length(cells) * 100

    results[[g]] <- data.frame(
      comparison = comparison_name,
      group = g,
      gene = rownames(gene_expr),
      mean_expression = as.numeric(mean_values),
      percent_expressing = as.numeric(pct_values)
    )
  }

  bind_rows(results)
}


# 5. Generate comparisons -------------------------------------

annotation_results <- summarize_expression(
  metadata$final_annotations,
  "Cell annotation"
)

condition_results <- summarize_expression(
  metadata$condition,
  "Condition"
)

state_results <- summarize_expression(
  metadata$State,
  "Monocle2 state"
)

annotation_condition_results <- summarize_expression(
  paste(
    metadata$final_annotations,
    metadata$condition,
    sep = " | "
  ),
  "Annotation by condition"
)


# 6. Combine and save -----------------------------------------

all_results <- bind_rows(
  annotation_results,
  condition_results,
  state_results,
  annotation_condition_results
)

comparison_dir <- file.path(
  output_dir,
  "marker_comparison"
)

dir.create(
  comparison_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

write.csv(
  all_results,
  file.path(
    comparison_dir,
    "fibroblast_marker_comparison.csv"
  ),
  row.names = FALSE
)


# 7. Create state expression heatmap --------------------------

state_plot_data <- state_results

p_state <- ggplot(
  state_plot_data,
  aes(
    x = group,
    y = gene,
    fill = log1p(mean_expression)
  )
) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    name = "log1p(mean expression)"
  ) +
  labs(
    title = "Fibroblast marker expression across Monocle2 states",
    x = "Monocle2 state",
    y = "Gene"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 0),
    panel.grid = element_blank()
  )

ggsave(
  file.path(comparison_dir, "marker_expression_by_state.png"),
  p_state,
  width = 9,
  height = 7,
  dpi = 300
)


# 8. Create annotation expression heatmap ----------------------

p_annotation <- ggplot(
  annotation_results,
  aes(
    x = group,
    y = gene,
    fill = log1p(mean_expression)
  )
) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    name = "log1p(mean expression)"
  ) +
  labs(
    title = "Fibroblast marker expression across annotations",
    x = "Cell annotation",
    y = "Gene"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid = element_blank()
  )

ggsave(
  file.path(comparison_dir, "marker_expression_by_annotation.png"),
  p_annotation,
  width = 10,
  height = 7,
  dpi = 300
)


cat("\nMarker comparison complete.\n")
cat("Results saved in:", comparison_dir, "\n")
