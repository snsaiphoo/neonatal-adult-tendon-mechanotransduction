# ============================================================
# 04_adult_ddrtree.R
#
# Purpose:
# Perform DDRTree dimensionality reduction for adult tendon
# Monocle2 trajectory analysis.
#
# Input:
#   monocle2_output/adult_cds_ordering_genes.rds
#
# Output:
#   monocle2_output/adult_cds_ddrtree.rds
#   monocle2_output/plots/
# ============================================================


# 1. Load required packages ----------------------------------

.libPaths(c(
  "~/R/monocle2_legacy",
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(dplyr)
library(igraph)
library(monocle)
library(Biobase)
library(Matrix)
library(ggplot2)


# 2. Define directories ---------------------------------------

output_dir <- "monocle2_output"

plot_dir <- file.path(output_dir, "plots")

dir.create(
  plot_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# 3. Load ordering-gene CellDataSet ----------------------------

adult_cds <- readRDS(
  file.path(
    output_dir,
    "adult_cds_ordering_genes.rds"
  )
)

cat("\nLoaded adult Monocle2 object.\n")

cat("Cells:", ncol(adult_cds), "\n")
cat("Genes:", nrow(adult_cds), "\n")

cat(
  "Ordering genes:",
  sum(fData(adult_cds)$use_for_ordering),
  "\n"
)


# 4. Run DDRTree ----------------------------------------------

set.seed(123)

cat("\nRunning DDRTree dimensionality reduction...\n")

adult_cds <- reduceDimension(
  adult_cds,
  max_components = 2,
  method = "DDRTree",
  norm_method = "log",
  pseudo_expr = 1
)

cat("\nDDRTree completed successfully.\n")


# 5. Save DDRTree object --------------------------------------

saveRDS(
  adult_cds,
  file = file.path(
    output_dir,
    "adult_cds_ddrtree.rds"
  )
)

cat("\nSaved DDRTree CellDataSet.\n")


# 6. Generate initial DDRTree plot ----------------------------

p1 <- plot_cell_trajectory(
  adult_cds,
  color_by = "final_annotations"
) +
  ggtitle("Adult Tendon DDRTree - Cell Annotations") +
  theme_classic()

ggsave(
  filename = file.path(
    plot_dir,
    "adult_ddrtree_cell_annotations.png"
  ),
  plot = p1,
  width = 10,
  height = 8,
  dpi = 300
)


# 7. Plot trajectory by condition -----------------------------

p2 <- plot_cell_trajectory(
  adult_cds,
  color_by = "condition"
) +
  ggtitle("Adult Tendon DDRTree - Condition") +
  theme_classic()

ggsave(
  filename = file.path(
    plot_dir,
    "adult_ddrtree_condition.png"
  ),
  plot = p2,
  width = 10,
  height = 8,
  dpi = 300
)


# 8. Plot trajectory by cell state ----------------------------

p3 <- plot_cell_trajectory(
  adult_cds,
  color_by = "State"
) +
  ggtitle("Adult Tendon DDRTree - Cell States") +
  theme_classic()

ggsave(
  filename = file.path(
    plot_dir,
    "adult_ddrtree_states.png"
  ),
  plot = p3,
  width = 10,
  height = 8,
  dpi = 300
)


cat("\nAll DDRTree plots saved successfully!\n")
