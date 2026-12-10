
#!/usr/bin/env Rscript

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(Biobase)
library(Matrix)
library(dplyr)
library(ggplot2)
library(tibble)

input_file <- "monocle2_output/fibroblast_cds_ordered.rds"
output_dir <- "monocle2_output"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading ordered fibroblast CellDataSet...\n")

cds <- readRDS(input_file)

# ------------------------------------------------------------
# 1. Candidate marker genes
# ------------------------------------------------------------

marker_genes <- c(
  "Dcn", "Lum", "Col1a1", "Col1a2",
  "Col3a1", "Fn1", "Postn",
  "Acta2", "Tagln", "Cthrc1",
  "Tnmd", "Scx", "Mkx"
)

fd <- fData(cds)

if ("gene_short_name" %in% colnames(fd)) {
  gene_symbols <- as.character(fd$gene_short_name)
} else {
  gene_symbols <- rownames(fd)
}

gene_indices <- match(marker_genes, gene_symbols)

gene_map <- data.frame(
  gene = marker_genes,
  feature_row = gene_indices
)

cat("\nGene availability:\n")
print(gene_map)

present_genes <- marker_genes[!is.na(gene_indices)]
missing_genes <- marker_genes[is.na(gene_indices)]

if (length(present_genes) == 0) {
  stop("None of the requested marker genes were found.")
}

write.csv(
  gene_map,
  file.path(output_dir, "fibroblast_marker_gene_availability.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 2. Extract normalized expression
# ------------------------------------------------------------

cat("\nExtracting normalized expression...\n")

counts <- exprs(cds)[
  gene_indices[!is.na(gene_indices)],
  ,
  drop = FALSE
]

rownames(counts) <- present_genes

sf <- sizeFactors(cds)

if (is.null(sf) || any(!is.finite(sf)) || any(sf <= 0)) {
  stop("Invalid or missing size factors.")
}

normalized_expression <- log2(
  t(as.matrix(counts)) /
    sf[colnames(counts)] + 1
)

expression_df <- as.data.frame(normalized_expression)

expression_df$Cell <- rownames(expression_df)

pd <- pData(cds) %>%
  as.data.frame() %>%
  rownames_to_column("Cell")

expression_df <- merge(
  expression_df,
  pd[, c(
    "Cell",
    "State",
    "condition",
    "final_annotations"
  )],
  by = "Cell",
  sort = FALSE
)

expression_df$State <- as.character(expression_df$State)

# ------------------------------------------------------------
# 3. Average expression by state
# ------------------------------------------------------------

cat("\nCalculating average expression by state...\n")

state_expression <- expression_df %>%
  group_by(State) %>%
  summarise(
    cell_count = n(),
    across(
      all_of(present_genes),
      ~ mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

write.csv(
  state_expression,
  file.path(output_dir, "fibroblast_marker_expression_by_state.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 4. Expression by state, condition and cell type
# ------------------------------------------------------------

grouped_expression <- expression_df %>%
  group_by(State, condition, final_annotations) %>%
  summarise(
    cell_count = n(),
    across(
      all_of(present_genes),
      ~ mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

write.csv(
  grouped_expression,
  file.path(output_dir, "fibroblast_marker_expression_by_group.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Control ECM Fibroblasts
# ------------------------------------------------------------

cat("\nInspecting Control ECM Fibroblasts...\n")

control_ecm <- expression_df %>%
  filter(
    condition == "Control",
    final_annotations == "ECM Fibroblast"
  ) %>%
  group_by(State) %>%
  summarise(
    cell_count = n(),
    across(
      all_of(present_genes),
      ~ mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

print(control_ecm)

write.csv(
  control_ecm,
  file.path(output_dir, "control_ecm_fibroblast_marker_expression.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Base R helper for long-format heatmap data
# ------------------------------------------------------------

make_heatmap_data <- function(data, genes) {

  expression_matrix <- as.matrix(
    data[, genes, drop = FALSE]
  )

  result <- data.frame(
    State = rep(data$State, times = length(genes)),
    Gene = rep(genes, each = nrow(data)),
    Expression = as.vector(expression_matrix)
  )

  result$Z_score <- ave(
    result$Expression,
    result$Gene,
    FUN = function(x) {
      if (sd(x, na.rm = TRUE) > 0) {
        as.numeric(scale(x))
      } else {
        rep(0, length(x))
      }
    }
  )

  result
}

# ------------------------------------------------------------
# 7. All-cell marker heatmap
# ------------------------------------------------------------

heatmap_df <- make_heatmap_data(
  state_expression,
  present_genes
)

p_heatmap <- ggplot(
  heatmap_df,
  aes(x = State, y = Gene, fill = Z_score)
) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient2(
    low = "navy",
    mid = "white",
    high = "firebrick",
    midpoint = 0,
    name = "Expression\nZ-score"
  ) +
  labs(
    title = "Fibroblast marker expression across trajectory states",
    x = "Monocle2 State",
    y = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    axis.text = element_text(color = "black")
  )

ggsave(
  file.path(output_dir, "fibroblast_marker_expression_heatmap.png"),
  p_heatmap,
  width = 8,
  height = 6,
  dpi = 300
)

# ------------------------------------------------------------
# 8. Control ECM Fibroblast heatmap
# ------------------------------------------------------------

if (nrow(control_ecm) > 0) {

  control_heatmap_df <- make_heatmap_data(
    control_ecm,
    present_genes
  )

  p_control_heatmap <- ggplot(
    control_heatmap_df,
    aes(x = State, y = Gene, fill = Z_score)
  ) +
    geom_tile(color = "white", linewidth = 0.4) +
    scale_fill_gradient2(
      low = "navy",
      mid = "white",
      high = "firebrick",
      midpoint = 0,
      name = "Expression\nZ-score"
    ) +
    labs(
      title = "Marker expression in Control ECM Fibroblasts",
      x = "Monocle2 State",
      y = NULL
    ) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      axis.text = element_text(color = "black")
    )

  ggsave(
    file.path(
      output_dir,
      "control_ecm_fibroblast_marker_heatmap.png"
    ),
    p_control_heatmap,
    width = 8,
    height = 6,
    dpi = 300
  )
}

# ------------------------------------------------------------
# 9. Final report
# ------------------------------------------------------------

cat("\n============================================\n")
cat("MARKER INSPECTION COMPLETE\n")
cat("============================================\n")

cat("\nGenes found:\n")
print(present_genes)

cat("\nGenes missing:\n")
print(missing_genes)

cat("\nControl ECM Fibroblast counts by state:\n")

print(
  expression_df %>%
    filter(
      condition == "Control",
      final_annotations == "ECM Fibroblast"
    ) %>%
    count(State)
)

cat("\nOutput directory:", output_dir, "\n")
