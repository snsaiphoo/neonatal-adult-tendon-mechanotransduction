
# ============================================================
# 12_adult_fibroblast_rooted_trajectory_figures.R
#
# Purpose:
# Generate final trajectory overview figures using the
# State 1-rooted Monocle 2 fibroblast trajectory.
#
# Dataset:
# Adult Control vs Injured (7 dpi)
#
# Root:
# State 1 - Control-enriched, resident-associated programme
#
# IMPORTANT:
# This script does NOT rebuild DDRTree.
# It loads the saved State 1-rooted trajectory.
# ============================================================


# ------------------------------------------------------------
# 1. SET UP LIBRARIES
# ------------------------------------------------------------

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


# ------------------------------------------------------------
# 2. DEFINE FILE PATHS
# ------------------------------------------------------------

output_dir <- "monocle2_output/fibroblast_focus"

figure_dir <- file.path(
  output_dir,
  "root_state1_figures"
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 3. LOAD STATE 1-ROOTED TRAJECTORY
# ------------------------------------------------------------

adult_fibro_cds <- readRDS(
  file.path(
    output_dir,
    "adult_fibro_cds_root_state1.rds"
  )
)

cat("\nLoaded State 1-rooted trajectory\n")

cat(
  "Number of cells:",
  ncol(adult_fibro_cds),
  "\n"
)

cat(
  "Number of genes:",
  nrow(adult_fibro_cds),
  "\n"
)


# ------------------------------------------------------------
# 4. CHECK REQUIRED METADATA
# ------------------------------------------------------------

required_metadata <- c(
  "final_annotations",
  "condition",
  "State",
  "Pseudotime"
)

missing_metadata <- setdiff(
  required_metadata,
  colnames(pData(adult_fibro_cds))
)

if (length(missing_metadata) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_metadata, collapse = ", ")
  )
}

cat("\nCell annotations:\n")
print(table(pData(adult_fibro_cds)$final_annotations))

cat("\nConditions:\n")
print(table(pData(adult_fibro_cds)$condition))

cat("\nStates:\n")
print(table(pData(adult_fibro_cds)$State))


# ------------------------------------------------------------
# 5. CONFIRM PSEUDOTIME ORIENTATION
# ------------------------------------------------------------

cat("\nMedian pseudotime by State:\n")

print(
  pData(adult_fibro_cds) %>%
    group_by(State) %>%
    summarise(
      median_pseudotime = median(Pseudotime, na.rm = TRUE),
      mean_pseudotime = mean(Pseudotime, na.rm = TRUE),
      n_cells = n(),
      .groups = "drop"
    )
)


# ------------------------------------------------------------
# 6. DEFINE COMMON PLOT THEME
# ------------------------------------------------------------

trajectory_theme <- theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 15,
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 10,
      hjust = 0.5
    ),
    legend.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold")
  )


# ------------------------------------------------------------
# 7. FIGURE 1: PSEUDOTIME
# ------------------------------------------------------------

pseudotime_plot <- plot_cell_trajectory(
  adult_fibro_cds,
  color_by = "Pseudotime",
  show_branch_points = TRUE,
  show_branch_labels = TRUE
) +
  ggtitle(
    "Adult Fibroblast Trajectory",
    subtitle = "Monocle 2 DDRTree | State 1-rooted pseudotime"
  ) +
  trajectory_theme

ggsave(
  file.path(figure_dir, "Figure1_Pseudotime.png"),
  pseudotime_plot,
  width = 8,
  height = 6,
  dpi = 300
)


# ------------------------------------------------------------
# 8. FIGURE 2: CELL ANNOTATIONS
# ------------------------------------------------------------

annotation_plot <- plot_cell_trajectory(
  adult_fibro_cds,
  color_by = "final_annotations",
  show_branch_points = TRUE,
  show_branch_labels = TRUE
) +
  ggtitle(
    "Fibroblast Populations Along the Trajectory"
  ) +
  trajectory_theme

ggsave(
  file.path(figure_dir, "Figure2_Cell_Annotations.png"),
  annotation_plot,
  width = 9,
  height = 6,
  dpi = 300
)


# ------------------------------------------------------------
# 9. FIGURE 3: CONTROL VS INJURED
# ------------------------------------------------------------

condition_plot <- plot_cell_trajectory(
  adult_fibro_cds,
  color_by = "condition",
  show_branch_points = TRUE,
  show_branch_labels = TRUE
) +
  ggtitle(
    "Control and Injured Cells Along the Trajectory"
  ) +
  trajectory_theme

ggsave(
  file.path(figure_dir, "Figure3_Condition.png"),
  condition_plot,
  width = 8,
  height = 6,
  dpi = 300
)


# ------------------------------------------------------------
# 10. FIGURE 4: MONOCLE STATES
# ------------------------------------------------------------

state_plot <- plot_cell_trajectory(
  adult_fibro_cds,
  color_by = "State",
  show_branch_points = TRUE,
  show_branch_labels = TRUE
) +
  ggtitle(
    "Monocle States Along the Fibroblast Trajectory"
  ) +
  trajectory_theme

ggsave(
  file.path(figure_dir, "Figure4_States.png"),
  state_plot,
  width = 8,
  height = 6,
  dpi = 300
)


# ------------------------------------------------------------
# 11. FIGURE 5: PSEUDOTIME DISTRIBUTIONS
# ------------------------------------------------------------

metadata <- pData(adult_fibro_cds) %>%
  as.data.frame() %>%
  mutate(
    condition = factor(condition),
    final_annotations = factor(final_annotations)
  )

condition_density <- ggplot(
  metadata,
  aes(
    x = Pseudotime,
    fill = condition,
    color = condition
  )
) +
  geom_density(
    alpha = 0.25,
    linewidth = 0.8
  ) +
  labs(
    title = "Pseudotime Distribution by Condition",
    x = "Pseudotime",
    y = "Density",
    fill = "Condition",
    color = "Condition"
  ) +
  trajectory_theme

ggsave(
  file.path(figure_dir, "Figure5_Condition_Pseudotime.png"),
  condition_density,
  width = 8,
  height = 5,
  dpi = 300
)


annotation_density <- ggplot(
  metadata,
  aes(
    x = Pseudotime,
    fill = final_annotations,
    color = final_annotations
  )
) +
  geom_density(
    alpha = 0.2,
    linewidth = 0.7
  ) +
  labs(
    title = "Pseudotime Distribution by Fibroblast Population",
    x = "Pseudotime",
    y = "Density",
    fill = "Cell Population",
    color = "Cell Population"
  ) +
  trajectory_theme

ggsave(
  file.path(figure_dir, "Figure6_Annotation_Pseudotime.png"),
  annotation_density,
  width = 9,
  height = 5,
  dpi = 300
)


# ------------------------------------------------------------
# 12. SAVE PLOT OBJECTS
# ------------------------------------------------------------

saveRDS(
  list(
    pseudotime = pseudotime_plot,
    annotations = annotation_plot,
    condition = condition_plot,
    states = state_plot,
    condition_density = condition_density,
    annotation_density = annotation_density
  ),
  file.path(figure_dir, "adult_fibroblast_trajectory_plots.rds")
)


# ------------------------------------------------------------
# 13. REPORT COMPLETION
# ------------------------------------------------------------

cat("\n============================================\n")
cat("TRAJECTORY FIGURES GENERATED SUCCESSFULLY\n")
cat("============================================\n")

cat("\nFigures saved to:\n")
cat(normalizePath(figure_dir), "\n")

print(list.files(figure_dir))
