
# ============================================================
# 11_adult_fibroblast_condition_comparison.R
#
# Compare representative marker expression between Control
# and Injured cells within each fibroblast annotation.
#
# Conditions:
#   Control
#   Injured (7 dpi)
#
# Annotations:
#   Resident Fibroblast
#   Activated Fibroblast
#   ECM Fibroblast
#   Fibroblast Progenitor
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


# 3. Define genes and groups ----------------------------------

genes_to_check <- c(
  "Myoc",
  "Pi16",
  "Mgp",
  "Col1a1",
  "Col3a1",
  "Postn",
  "Tnc",
  "Prg4"
)

annotation_order <- c(
  "Resident Fibroblast",
  "Activated Fibroblast",
  "ECM Fibroblast",
  "Fibroblast Progenitor"
)

condition_order <- c(
  "Control",
  "Injured"
)


# 4. Match gene symbols ---------------------------------------

gene_symbols <- as.character(features$gene_short_name)

gene_indices <- match(
  genes_to_check,
  gene_symbols
)

missing_genes <- genes_to_check[is.na(gene_indices)]

if (length(missing_genes) > 0) {
  cat(
    "\nMissing genes:",
    paste(missing_genes, collapse = ", "),
    "\n"
  )
}

gene_indices <- gene_indices[!is.na(gene_indices)]

selected_symbols <- gene_symbols[gene_indices]

gene_expr <- expr[gene_indices, , drop = FALSE]

rownames(gene_expr) <- selected_symbols


# 5. Prepare metadata -----------------------------------------

metadata$final_annotations <- as.character(
  metadata$final_annotations
)

metadata$condition <- as.character(
  metadata$condition
)

metadata$final_annotations <- factor(
  metadata$final_annotations,
  levels = annotation_order
)

metadata$condition <- factor(
  metadata$condition,
  levels = condition_order
)


# 6. Summarize expression within each group -------------------

results <- list()
result_index <- 1

for (annotation in annotation_order) {

  for (condition in condition_order) {

    cells <- which(
      metadata$final_annotations == annotation &
        metadata$condition == condition
    )

    if (length(cells) == 0) next

    subset_expr <- gene_expr[, cells, drop = FALSE]

    mean_values <- Matrix::rowSums(subset_expr) /
      length(cells)

    pct_values <- Matrix::rowSums(subset_expr != 0) /
      length(cells) * 100

    results[[result_index]] <- data.frame(
      annotation = annotation,
      condition = condition,
      n_cells = length(cells),
      gene = rownames(gene_expr),
      mean_expression = as.numeric(mean_values),
      percent_expressing = as.numeric(pct_values)
    )

    result_index <- result_index + 1
  }
}

comparison_results <- bind_rows(results)


# 7. Save results ---------------------------------------------

comparison_dir <- file.path(
  output_dir,
  "condition_comparison"
)

dir.create(
  comparison_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

write.csv(
  comparison_results,
  file.path(
    comparison_dir,
    "marker_expression_by_annotation_condition.csv"
  ),
  row.names = FALSE
)


# 8. Print cell counts ----------------------------------------

cat("\nCELL COUNTS BY ANNOTATION AND CONDITION\n")

print(
  as.data.frame(
    table(
      metadata$final_annotations,
      metadata$condition
    )
  )
)


# 9. Print expression summary ---------------------------------

cat("\nMARKER EXPRESSION SUMMARY\n")

print(
  comparison_results %>%
    arrange(gene, annotation, condition),
  row.names = FALSE
)


# 10. Heatmap: mean expression --------------------------------

comparison_results$group <- factor(
  paste(
    comparison_results$annotation,
    comparison_results$condition,
    sep = "\n"
  ),
  levels = unlist(
    lapply(
      annotation_order,
      function(x) {
        paste(x, condition_order, sep = "\n")
      }
    )
  )
)

p_mean <- ggplot(
  comparison_results,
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
    title = "Fibroblast marker expression by annotation and condition",
    x = "Cell annotation and condition",
    y = "Gene"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

ggsave(
  file.path(
    comparison_dir,
    "marker_expression_by_annotation_condition.png"
  ),
  p_mean,
  width = 11,
  height = 6,
  dpi = 300
)


# 11. Heatmap: percentage expressing ---------------------------

p_pct <- ggplot(
  comparison_results,
  aes(
    x = group,
    y = gene,
    fill = percent_expressing
  )
) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    name = "% expressing",
    limits = c(0, 100)
  ) +
  labs(
    title = "Percentage of cells expressing each marker",
    x = "Cell annotation and condition",
    y = "Gene"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

ggsave(
  file.path(
    comparison_dir,
    "marker_detection_by_annotation_condition.png"
  ),
  p_pct,
  width = 11,
  height = 6,
  dpi = 300
)


cat("\nComparison complete.\n")
cat("Results saved to:", comparison_dir, "\n")
