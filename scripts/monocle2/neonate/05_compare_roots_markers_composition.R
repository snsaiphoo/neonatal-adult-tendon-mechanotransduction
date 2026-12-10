
#!/usr/bin/env Rscript

# ============================================================
# 05_compare_roots_markers_composition.R
#
# Compare Monocle2 fibroblast trajectories:
#   - Root State 3
#   - Root State 4
#
# Outputs:
#   1. Marker expression trends across pseudotime
#   2. Condition composition across trajectory states
#   3. CSV files containing the underlying data
#
# Uses the original fibroblast DDRTree structure.
# Does not rerun dimensionality reduction.
# ============================================================

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(Biobase)
library(ggplot2)
library(Matrix)

# ------------------------------------------------------------
# 1. DIRECTORIES AND INPUT FILES
# ------------------------------------------------------------

output_dir <- "monocle2_output"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

root3_file <- file.path(
  output_dir,
  "fibroblast_cds_root_state_3.rds"
)

root4_file <- file.path(
  output_dir,
  "fibroblast_cds_root_state_4.rds"
)

if (!file.exists(root3_file)) {
  stop("Cannot find Root State 3 RDS: ", root3_file)
}

if (!file.exists(root4_file)) {
  stop("Cannot find Root State 4 RDS: ", root4_file)
}

# ------------------------------------------------------------
# 2. MARKER GENES
# ------------------------------------------------------------

marker_genes <- c(
  "Dcn",
  "Lum",
  "Col1a1",
  "Col1a2",
  "Col3a1",
  "Fn1",
  "Postn",
  "Acta2",
  "Tagln",
  "Cthrc1",
  "Tnmd",
  "Scx",
  "Mkx"
)

# ------------------------------------------------------------
# 3. LOAD TRAJECTORIES
# ------------------------------------------------------------

cat("\nLoading Root State 3...\n")
cds_root3 <- readRDS(root3_file)

cat("Loading Root State 4...\n")
cds_root4 <- readRDS(root4_file)

cat("\nRoot State 3 cells:", ncol(cds_root3), "\n")
cat("Root State 4 cells:", ncol(cds_root4), "\n")

# ------------------------------------------------------------
# 4. FUNCTION TO EXTRACT MARKER EXPRESSION
# ------------------------------------------------------------

extract_marker_data <- function(cds, root_label) {

  metadata <- as.data.frame(pData(cds))

  required_columns <- c(
    "Pseudotime",
    "State",
    "final_annotations",
    "condition"
  )

  missing_columns <- setdiff(
    required_columns,
    colnames(metadata)
  )

  if (length(missing_columns) > 0) {
    stop(
      "Missing metadata columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  # Confirm gene availability
  available_genes <- intersect(
    marker_genes,
    rownames(exprs(cds))
  )

  missing_genes <- setdiff(
    marker_genes,
    available_genes
  )

  if (length(missing_genes) > 0) {
    warning(
      "Missing genes in ",
      root_label,
      ": ",
      paste(missing_genes, collapse = ", ")
    )
  }

  if (length(available_genes) == 0) {
    stop("None of the requested marker genes were found.")
  }

  # Extract expression matrix
  expression_matrix <- exprs(cds)[
    available_genes,
    ,
    drop = FALSE
  ]

  # Normalize using Monocle size factors
  sf <- sizeFactors(cds)

  if (is.null(sf) || any(!is.finite(sf)) || any(sf <= 0)) {
    stop("Invalid size factors in ", root_label)
  }

  normalized_expression <- sweep(
    as.matrix(expression_matrix),
    2,
    sf,
    "/"
  )

  normalized_expression <- log1p(
    normalized_expression
  )

  # Normalize pseudotime to a 0-1 scale
  metadata$pseudotime_scaled <-
    (metadata$Pseudotime - min(metadata$Pseudotime, na.rm = TRUE)) /
    (max(metadata$Pseudotime, na.rm = TRUE) -
       min(metadata$Pseudotime, na.rm = TRUE))

  # Prepare long-format data without tidyr
  result_list <- vector(
    "list",
    length(available_genes)
  )

  for (i in seq_along(available_genes)) {

    gene <- available_genes[i]

    result_list[[i]] <- data.frame(
      root = root_label,
      cell_id = colnames(cds),
      gene = gene,
      expression = as.numeric(
        normalized_expression[gene, ]
      ),
      pseudotime = metadata$Pseudotime,
      pseudotime_scaled = metadata$pseudotime_scaled,
      State = as.character(metadata$State),
      condition = as.character(metadata$condition),
      final_annotations = as.character(
        metadata$final_annotations
      ),
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, result_list)
}

# ------------------------------------------------------------
# 5. EXTRACT BOTH ROOTS
# ------------------------------------------------------------

cat("\nExtracting marker expression...\n")

marker_data_root3 <- extract_marker_data(
  cds_root3,
  "Root State 3"
)

marker_data_root4 <- extract_marker_data(
  cds_root4,
  "Root State 4"
)

marker_data <- rbind(
  marker_data_root3,
  marker_data_root4
)

write.csv(
  marker_data,
  file.path(
    output_dir,
    "root3_root4_marker_expression.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. SUMMARIZE EXPRESSION IN PSEUDOTIME BINS
# ------------------------------------------------------------

cat("\nSummarizing expression across pseudotime...\n")

marker_data$pseudotime_bin <- cut(
  marker_data$pseudotime_scaled,
  breaks = seq(0, 1, length.out = 21),
  include.lowest = TRUE,
  labels = FALSE
)

expression_summary <- aggregate(
  expression ~ root + gene + pseudotime_bin,
  data = marker_data,
  FUN = mean
)

expression_summary$bin_midpoint <-
  (expression_summary$pseudotime_bin - 0.5) / 20

write.csv(
  expression_summary,
  file.path(
    output_dir,
    "root3_root4_marker_expression_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. PLOT MARKER EXPRESSION TRENDS
# ------------------------------------------------------------

cat("\nGenerating marker expression plot...\n")

p_markers <- ggplot(
  marker_data,
  aes(
    x = pseudotime_scaled,
    y = expression
  )
) +
  geom_smooth(
    method = "loess",
    formula = y ~ x,
    span = 0.65,
    se = FALSE,
    colour = "#276A9B",
    linewidth = 0.9
  ) +
  facet_grid(
    gene ~ root,
    scales = "free_y"
  ) +
  scale_x_continuous(
    breaks = seq(0, 1, 0.25),
    labels = seq(0, 1, 0.25)
  ) +
  labs(
    title = "Fibroblast marker expression across pseudotime",
    subtitle = "Comparison of Root State 3 and Root State 4",
    x = "Scaled pseudotime",
    y = "Log-normalized expression"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 17
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 11
    ),
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    axis.title = element_text(
      face = "bold"
    ),
    axis.text = element_text(
      colour = "black"
    ),
    panel.spacing = unit(0.8, "lines")
  )

ggsave(
  filename = file.path(
    output_dir,
    "root3_root4_marker_expression_trends.png"
  ),
  plot = p_markers,
  width = 12,
  height = 15,
  dpi = 300
)

# ------------------------------------------------------------
# 8. FUNCTION TO SUMMARIZE CONDITION COMPOSITION
# ------------------------------------------------------------

get_condition_composition <- function(cds, root_label) {

  metadata <- as.data.frame(pData(cds))

  required_columns <- c(
    "State",
    "condition"
  )

  if (!all(required_columns %in% colnames(metadata))) {
    stop("Required state or condition metadata is missing.")
  }

  metadata$root <- root_label
  metadata$State <- as.character(metadata$State)
  metadata$condition <- as.character(metadata$condition)

  # Count cells within each state and condition
  counts <- aggregate(
    rep(1, nrow(metadata)),
    by = list(
      root = metadata$root,
      State = metadata$State,
      condition = metadata$condition
    ),
    FUN = sum
  )

  colnames(counts)[4] <- "cell_count"

  # Calculate percentages within each state
  totals <- aggregate(
    cell_count ~ root + State,
    data = counts,
    FUN = sum
  )

  counts <- merge(
    counts,
    totals,
    by = c("root", "State"),
    suffixes = c("", "_total")
  )

  counts$percent_within_state <-
    100 * counts$cell_count / counts$cell_count_total

  counts
}

# ------------------------------------------------------------
# 9. CONDITION COMPOSITION FOR BOTH ROOTS
# ------------------------------------------------------------

cat("\nCalculating condition composition...\n")

composition_root3 <- get_condition_composition(
  cds_root3,
  "Root State 3"
)

composition_root4 <- get_condition_composition(
  cds_root4,
  "Root State 4"
)

composition_data <- rbind(
  composition_root3,
  composition_root4
)

write.csv(
  composition_data,
  file.path(
    output_dir,
    "root3_root4_condition_composition.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. PLOT CONDITION COMPOSITION
# ------------------------------------------------------------

cat("\nGenerating condition composition plot...\n")

p_composition <- ggplot(
  composition_data,
  aes(
    x = State,
    y = percent_within_state,
    fill = condition
  )
) +
  geom_col(
    width = 0.75,
    colour = "white",
    linewidth = 0.3
  ) +
  facet_wrap(
    ~ root,
    ncol = 2
  ) +
  scale_fill_manual(
    values = c(
      "Control" = "#F8766D",
      "Injured" = "#00BFC4"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  labs(
    title = "Condition composition across fibroblast trajectory states",
    subtitle = "Percentage of Control and Injured cells within each state",
    x = "Monocle2 trajectory state",
    y = "Cells within state (%)",
    fill = "Condition"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 16
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 11
    ),
    strip.text = element_text(
      face = "bold",
      size = 13
    ),
    axis.title = element_text(
      face = "bold"
    ),
    axis.text = element_text(
      colour = "black"
    ),
    legend.position = "right"
  )

ggsave(
  filename = file.path(
    output_dir,
    "root3_root4_condition_composition.png"
  ),
  plot = p_composition,
  width = 10,
  height = 6,
  dpi = 300
)

# ------------------------------------------------------------
# 11. SAVE SEPARATE ROOT COMPOSITION PLOTS
# ------------------------------------------------------------

for (root_label in unique(composition_data$root)) {

  root_data <- composition_data[
    composition_data$root == root_label,
  ]

  root_plot <- ggplot(
    root_data,
    aes(
      x = State,
      y = percent_within_state,
      fill = condition
    )
  ) +
    geom_col(
      width = 0.75,
      colour = "white"
    ) +
    scale_fill_manual(
      values = c(
        "Control" = "#F8766D",
        "Injured" = "#00BFC4"
      )
    ) +
    scale_y_continuous(
      limits = c(0, 100),
      breaks = seq(0, 100, 20),
      expand = c(0, 0)
    ) +
    labs(
      title = paste(
        "Condition composition -",
        root_label
      ),
      x = "Monocle2 trajectory state",
      y = "Cells within state (%)",
      fill = "Condition"
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      axis.title = element_text(
        face = "bold"
      ),
      axis.text = element_text(
        colour = "black"
      )
    )

  filename <- if (root_label == "Root State 3") {
    "root3_condition_composition.png"
  } else {
    "root4_condition_composition.png"
  }

  ggsave(
    file.path(output_dir, filename),
    root_plot,
    width = 7,
    height = 6,
    dpi = 300
  )
}

# ------------------------------------------------------------
# 12. PRINT SUMMARY
# ------------------------------------------------------------

cat("\n============================================\n")
cat("ROOT COMPARISON COMPLETE\n")
cat("============================================\n")

cat("\nMarker genes analyzed:\n")
print(unique(marker_data$gene))

cat("\nCondition composition:\n")
print(composition_data)

cat("\nOutput files saved in:", output_dir, "\n")

cat("\nGenerated files:\n")
cat(" - root3_root4_marker_expression.csv\n")
cat(" - root3_root4_marker_expression_summary.csv\n")
cat(" - root3_root4_marker_expression_trends.png\n")
cat(" - root3_root4_condition_composition.csv\n")
cat(" - root3_root4_condition_composition.png\n")
cat(" - root3_condition_composition.png\n")
cat(" - root4_condition_composition.png\n")

cat("\n============================================\n")
