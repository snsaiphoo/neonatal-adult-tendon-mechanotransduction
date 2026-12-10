
# ============================================================
# 05_adult_fibroblast_ddrtree_plots.R
#
# Purpose:
# Visualize the focused adult fibroblast DDRTree trajectory
# by cell annotation and experimental condition.
#
# Populations:
#   - Resident Fibroblast
#   - Activated Fibroblast
#   - ECM Fibroblast
#   - Fibroblast Progenitor
#
# Conditions:
#   - Control
#   - Injured (7 dpi)
#
# ============================================================

# 1. Load required libraries ---------------------------------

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


# 2. Define directories --------------------------------------

output_dir <- "monocle2_output/fibroblast_focus"

dir.create(
  file.path(output_dir, "plots"),
  recursive = TRUE,
  showWarnings = FALSE
)


# 3. Load focused DDRTree object -----------------------------

adult_fibro_cds <- readRDS(
  file.path(
    output_dir,
    "adult_fibro_cds_ddrtree.rds"
  )
)

cat("Loaded focused fibroblast DDRTree object\n")
cat("Cells:", ncol(adult_fibro_cds), "\n")
cat("Genes:", nrow(adult_fibro_cds), "\n")


# 4. Plot DDRTree by fibroblast annotation -------------------

p_annotation <- plot_cell_trajectory(
  adult_fibro_cds,
  color_by = "final_annotations",
  show_branch_points = TRUE,
  show_state_number = FALSE
)

print(p_annotation)

ggsave(
  file.path(output_dir, "plots",
            "DDRTree_by_annotation.png"),
  plot = p_annotation,
  width = 9,
  height = 7,
  dpi = 300
)


# 5. Plot DDRTree by experimental condition ------------------

p_condition <- plot_cell_trajectory(
  adult_fibro_cds,
  color_by = "condition",
  show_branch_points = TRUE,
  show_state_number = FALSE
)

print(p_condition)

ggsave(
  file.path(output_dir, "plots",
            "DDRTree_by_condition.png"),
  plot = p_condition,
  width = 9,
  height = 7,
  dpi = 300
)

# 6. Save session object -------------------------------------

saveRDS(
  adult_fibro_cds,
  file.path(output_dir,
            "adult_fibro_cds_ddrtree.rds")
)

cat("\nDDRTree plots saved successfully.\n")
