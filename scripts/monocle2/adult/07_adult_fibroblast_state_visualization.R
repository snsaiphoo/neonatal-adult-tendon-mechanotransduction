
# ============================================================
# 07_adult_fibroblast_state_visualization.R
#
# Purpose:
# Visualize Monocle2 state assignments on the focused
# adult fibroblast DDRTree.
# ============================================================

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

# Output directory
output_dir <- "monocle2_output/fibroblast_focus"

# Load preliminary state object
adult_fibro_cds_preliminary <- readRDS(
  file.path(
    output_dir,
    "adult_fibro_cds_preliminary_states.rds"
  )
)

# Plot by Monocle state
p_state <- plot_cell_trajectory(
  adult_fibro_cds_preliminary,
  color_by = "State",
  show_branch_points = TRUE,
  show_state_number = FALSE
)

print(p_state)

ggsave(
  file.path(output_dir, "plots",
            "DDRTree_by_state.png"),
  plot = p_state,
  width = 9,
  height = 7,
  dpi = 300
)

# Plot by pseudotime for reference only
p_pseudotime <- plot_cell_trajectory(
  adult_fibro_cds_preliminary,
  color_by = "Pseudotime",
  show_branch_points = TRUE,
  show_state_number = FALSE
)

print(p_pseudotime)

ggsave(
  file.path(output_dir, "plots",
            "DDRTree_preliminary_pseudotime.png"),
  plot = p_pseudotime,
  width = 9,
  height = 7,
  dpi = 300
)

cat("\nState and preliminary pseudotime plots saved.\n")
