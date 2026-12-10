# ============================================================
# 10_neonate_fibroblast_trajectory_figures_v2.R
#
# Neonatal fibroblast Monocle2 trajectory figures
# Root: State 3
#
# Creates 8 figures:
# 1. Pseudotime trajectory
# 2. Cell populations along trajectory
# 3. Control and Injured cells along trajectory
# 4. Monocle2 states along trajectory
# 5. Pseudotime distribution by condition
# 6. Pseudotime distribution by fibroblast population
# 7. Condition composition across Monocle2 states
# 8. Fibroblast population composition across Monocle2 states
#
# Changes in this version:
# - State-number labels are disabled on trajectory plots.
# - Figure 1 uses the adult-style dark-to-light blue pseudotime scale:
#   dark navy = early pseudotime; light blue = late pseudotime.
# - All figures are exported at 2400 x 1800 pixels (8 x 6 inches,
#   300 dpi) for consistent dimensions.
# - Outputs are written to a NEW output directory.
# - Density plots are unchanged in their statistical approach.
# - Composition plots show within-state proportions (100% stacked bars).
#
# No mechanotransduction scores, NMF modules, or SCENIC regulons
# are analyzed in this script.
# ============================================================


# ------------------------------------------------------------
# 1. Libraries and paths
# ------------------------------------------------------------

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

suppressPackageStartupMessages({
  library(monocle)
  library(Biobase)
  library(ggplot2)
  library(dplyr)
})


working_dir <- "/home/ssaiphoo/scratch/monocle_v1/neo_final/fibroblast_trajectory"

cds_file <- file.path(
  working_dir,
  "monocle2_output",
  "root_comparison",
  "root_state_3",
  "fibroblast_cds_root_state_3.rds"
)

# NEW output folder: does not overwrite the previous figure set
output_dir <- file.path(
  working_dir,
  "monocle2_output",
  "root_state_3",
  "trajectory_figures_v2_adult_matched"
)

if (!file.exists(cds_file)) {
  stop("Cannot find the CDS file: ", cds_file)
}

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("Working directory:\n", working_dir, "\n")
cat("Input CDS:\n", cds_file, "\n")
cat("New output directory:\n", output_dir, "\n\n")


# ------------------------------------------------------------
# 2. Load State 3-rooted CDS
# ------------------------------------------------------------

cat("Loading State 3-rooted fibroblast CDS...\n")

cds <- readRDS(cds_file)

cat("Loaded CDS:\n")
cat("Genes:", nrow(cds), "\n")
cat("Cells:", ncol(cds), "\n")


# ------------------------------------------------------------
# 3. Extract and validate metadata
# ------------------------------------------------------------

metadata <- as.data.frame(Biobase::pData(cds))
metadata$cell_id <- rownames(metadata)

required_columns <- c(
  "Pseudotime",
  "State",
  "condition",
  "final_annotations"
)

missing_columns <- setdiff(
  required_columns,
  colnames(metadata)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required metadata columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# Keep cells with all required plotting metadata.
metadata <- metadata %>%
  filter(
    !is.na(Pseudotime),
    !is.na(State),
    !is.na(condition),
    !is.na(final_annotations)
  )

metadata$Pseudotime <- as.numeric(metadata$Pseudotime)

metadata$State <- factor(
  as.character(metadata$State),
  levels = c("1", "2", "3", "4", "5")
)

metadata$condition <- factor(
  as.character(metadata$condition),
  levels = c("Control", "Injured")
)

metadata$final_annotations <- factor(
  as.character(metadata$final_annotations),
  levels = c(
    "ECM Fibroblast",
    "Fibroblast",
    "Fibroblast Progenitor"
  )
)

# Check for unexpected or missing factor values.
if (anyNA(metadata$State)) {
  stop("Some State values are not among states 1, 2, 3, 4, and 5.")
}

if (anyNA(metadata$condition)) {
  stop("Unexpected condition values. Expected Control and Injured.")
}

if (anyNA(metadata$final_annotations)) {
  stop(
    "Unexpected final_annotations values. Expected ECM Fibroblast, ",
    "Fibroblast, and Fibroblast Progenitor."
  )
}

cat("\nCells included in plotting metadata:", nrow(metadata), "\n")

cat("\nCondition counts:\n")
print(table(metadata$condition))

cat("\nFibroblast population counts:\n")
print(table(metadata$final_annotations))

cat("\nMonocle2 state counts:\n")
print(table(metadata$State))

if (nrow(metadata) != ncol(cds)) {
  warning(
    "Some CDS cells were excluded from plotting metadata. ",
    "Trajectory plots use the full CDS, while density and composition ",
    "plots use cells with complete metadata."
  )
}


# ------------------------------------------------------------
# 4. Colours and common theme
# ------------------------------------------------------------

population_colors <- c(
  "ECM Fibroblast" = "#7CAE00",
  "Fibroblast" = "#F8766D",
  "Fibroblast Progenitor" = "#00BFC4"
)

condition_colors <- c(
  "Control" = "#F8766D",
  "Injured" = "#00BFC4"
)

state_colors <- c(
  "1" = "#F8766D",
  "2" = "#A3A500",
  "3" = "#00BF7D",
  "4" = "#00B0F6",
  "5" = "#E76BF3"
)

# Adult-matched pseudotime direction:
# early = dark navy; late = light blue.
pseudotime_colors <- c(
  "#19344D",
  "#2D6288",
  "#438FC0",
  "#55B0EF"
)

plot_theme <- theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14,
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 10,
      hjust = 0.5
    ),
    axis.title = element_text(
      face = "bold"
    ),
    legend.title = element_text(
      face = "bold"
    )
  )


# ------------------------------------------------------------
# 5. Figure-saving helper
# ------------------------------------------------------------

# 8 x 6 inches at 300 dpi = 2400 x 1800 pixels.
FIGURE_WIDTH <- 8
FIGURE_HEIGHT <- 6
FIGURE_DPI <- 300

save_figure <- function(plot, filename) {

  png_file <- file.path(
    output_dir,
    paste0(filename, ".png")
  )

  pdf_file <- file.path(
    output_dir,
    paste0(filename, ".pdf")
  )

  ggsave(
    filename = png_file,
    plot = plot,
    width = FIGURE_WIDTH,
    height = FIGURE_HEIGHT,
    units = "in",
    dpi = FIGURE_DPI,
    bg = "white"
  )

  ggsave(
    filename = pdf_file,
    plot = plot,
    width = FIGURE_WIDTH,
    height = FIGURE_HEIGHT,
    units = "in",
    bg = "white"
  )

  cat("Saved:", basename(png_file), "\n")
  cat("Saved:", basename(pdf_file), "\n")
}


# ------------------------------------------------------------
# FIGURE 1
# Pseudotime trajectory
# ------------------------------------------------------------

cat("\nGenerating Figure 1: pseudotime trajectory...\n")

max_pseudotime <- max(
  Biobase::pData(cds)$Pseudotime,
  na.rm = TRUE
)

p1 <- plot_cell_trajectory(
  cds,
  color_by = "Pseudotime",
  show_branch_points = TRUE,
  show_state_number = FALSE
) +
  scale_color_gradientn(
    colours = pseudotime_colors,
    limits = c(0, max_pseudotime),
    breaks = c(0, 5, 10, 15, 20),
    name = "Pseudotime",
    oob = scales::squish
  ) +
  labs(
    title = "Neonatal Fibroblast Trajectory",
    subtitle = "Monocle 2 DDRTree | State 3-rooted pseudotime"
  ) +
  plot_theme

save_figure(
  p1,
  "Figure1_Neonatal_Pseudotime_Trajectory"
)


# ------------------------------------------------------------
# FIGURE 2
# Fibroblast populations along trajectory
# ------------------------------------------------------------

cat("\nGenerating Figure 2: cell populations...\n")

p2 <- plot_cell_trajectory(
  cds,
  color_by = "final_annotations",
  show_branch_points = TRUE,
  show_state_number = FALSE
) +
  scale_color_manual(
    values = population_colors,
    name = "Cell Population",
    drop = FALSE
  ) +
  labs(
    title = "Fibroblast Populations Along the Trajectory"
  ) +
  plot_theme

save_figure(
  p2,
  "Figure2_Neonatal_Cell_Populations"
)


# ------------------------------------------------------------
# FIGURE 3
# Control and Injured cells along trajectory
# ------------------------------------------------------------

cat("\nGenerating Figure 3: condition along trajectory...\n")

p3 <- plot_cell_trajectory(
  cds,
  color_by = "condition",
  show_branch_points = TRUE,
  show_state_number = FALSE
) +
  scale_color_manual(
    values = condition_colors,
    name = "Condition",
    drop = FALSE
  ) +
  labs(
    title = "Control and Injured Cells Along the Trajectory"
  ) +
  plot_theme

save_figure(
  p3,
  "Figure3_Neonatal_Condition_Distribution"
)


# ------------------------------------------------------------
# FIGURE 4
# Monocle2 states along trajectory
# ------------------------------------------------------------

cat("\nGenerating Figure 4: Monocle2 states...\n")

p4 <- plot_cell_trajectory(
  cds,
  color_by = "State",
  show_branch_points = TRUE,
  show_state_number = FALSE
) +
  scale_color_manual(
    values = state_colors,
    name = "State",
    drop = FALSE
  ) +
  labs(
    title = "Monocle States Along the Fibroblast Trajectory"
  ) +
  plot_theme

save_figure(
  p4,
  "Figure4_Neonatal_Trajectory_States"
)


# ------------------------------------------------------------
# FIGURE 5
# Pseudotime distribution by condition
# ------------------------------------------------------------

cat("\nGenerating Figure 5: pseudotime by condition...\n")

p5 <- ggplot(
  metadata,
  aes(
    x = Pseudotime,
    fill = condition,
    colour = condition
  )
) +
  geom_density(
    alpha = 0.25,
    linewidth = 1.2,
    adjust = 1
  ) +
  scale_fill_manual(
    values = condition_colors,
    name = "Condition",
    drop = FALSE
  ) +
  scale_color_manual(
    values = condition_colors,
    name = "Condition",
    drop = FALSE
  ) +
  labs(
    title = "Pseudotime Distribution by Condition",
    x = "Pseudotime",
    y = "Density"
  ) +
  plot_theme

save_figure(
  p5,
  "Figure5_Neonatal_Pseudotime_By_Condition"
)


# ------------------------------------------------------------
# FIGURE 6
# Pseudotime distribution by fibroblast population
# ------------------------------------------------------------

cat("\nGenerating Figure 6: pseudotime by population...\n")

p6 <- ggplot(
  metadata,
  aes(
    x = Pseudotime,
    fill = final_annotations,
    colour = final_annotations
  )
) +
  geom_density(
    alpha = 0.25,
    linewidth = 1.2,
    adjust = 1
  ) +
  scale_fill_manual(
    values = population_colors,
    name = "Cell Population",
    drop = FALSE
  ) +
  scale_color_manual(
    values = population_colors,
    name = "Cell Population",
    drop = FALSE
  ) +
  labs(
    title = "Pseudotime Distribution by Fibroblast Population",
    x = "Pseudotime",
    y = "Density"
  ) +
  plot_theme

save_figure(
  p6,
  "Figure6_Neonatal_Pseudotime_By_Population"
)


# ------------------------------------------------------------
# FIGURE 7
# Control and Injured composition across Monocle2 states
# ------------------------------------------------------------

cat("\nGenerating Figure 7: condition composition by state...\n")

condition_composition <- metadata %>%
  count(State, condition, name = "n") %>%
  group_by(State) %>%
  mutate(
    proportion = n / sum(n)
  ) %>%
  ungroup()

p7 <- ggplot(
  condition_composition,
  aes(
    x = State,
    y = proportion,
    fill = condition
  )
) +
  geom_col(
    position = "stack",
    colour = "white",
    linewidth = 0.25
  ) +
  scale_fill_manual(
    values = condition_colors,
    name = "Condition",
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = function(x) paste0(round(x * 100), "%"),
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = c(0, 0)
  ) +
  labs(
    title = "Control and Injured Cell Composition Across Monocle2 States",
    x = "Monocle2 State",
    y = "Proportion of Cells"
  ) +
  plot_theme +
  theme(
    legend.position = "bottom"
  )

save_figure(
  p7,
  "Figure7_Condition_Composition_By_State"
)


# ------------------------------------------------------------
# FIGURE 8
# Fibroblast population composition across Monocle2 states
# ------------------------------------------------------------

cat("\nGenerating Figure 8: population composition by state...\n")

population_composition <- metadata %>%
  count(State, final_annotations, name = "n") %>%
  group_by(State) %>%
  mutate(
    proportion = n / sum(n)
  ) %>%
  ungroup()

p8 <- ggplot(
  population_composition,
  aes(
    x = State,
    y = proportion,
    fill = final_annotations
  )
) +
  geom_col(
    position = "stack",
    colour = "white",
    linewidth = 0.25
  ) +
  scale_fill_manual(
    values = population_colors,
    name = "Fibroblast Population",
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = function(x) paste0(round(x * 100), "%"),
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = c(0, 0)
  ) +
  labs(
    title = "Fibroblast Population Composition Across Monocle2 States",
    x = "Monocle2 State",
    y = "Proportion of Cells"
  ) +
  plot_theme +
  theme(
    legend.position = "bottom"
  )

save_figure(
  p8,
  "Figure8_Fibroblast_Population_Composition_By_State"
)


# ------------------------------------------------------------
# 9. Save composition tables
# ------------------------------------------------------------

write.csv(
  condition_composition,
  file.path(
    output_dir,
    "condition_composition_by_state.csv"
  ),
  row.names = FALSE
)

write.csv(
  population_composition,
  file.path(
    output_dir,
    "population_composition_by_state.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# 10. Save plot objects
# ------------------------------------------------------------

saveRDS(
  list(
    pseudotime_trajectory = p1,
    population_trajectory = p2,
    condition_trajectory = p3,
    state_trajectory = p4,
    pseudotime_by_condition = p5,
    pseudotime_by_population = p6,
    condition_composition_by_state = p7,
    population_composition_by_state = p8
  ),
  file.path(
    output_dir,
    "neonatal_fibroblast_trajectory_plots.rds"
  )
)


# ------------------------------------------------------------
# 11. Verify PNG dimensions
# ------------------------------------------------------------

png_files <- list.files(
  output_dir,
  pattern = "\\.png$",
  full.names = TRUE
)

cat("\nPNG files generated:", length(png_files), "\n")
cat(
  "Expected dimensions: ",
  FIGURE_WIDTH * FIGURE_DPI,
  " x ",
  FIGURE_HEIGHT * FIGURE_DPI,
  " pixels\n",
  sep = ""
)

# Optional image-dimension verification if png package is installed.
if (requireNamespace("png", quietly = TRUE)) {
  for (f in png_files) {
    img_info <- png::readPNG(f, info = TRUE)
    dims <- dim(img_info)
    cat(
      basename(f), ": ",
      dims[2], " x ", dims[1], " pixels\n",
      sep = ""
    )
  }
}


# ------------------------------------------------------------
# 12. Completion summary
# ------------------------------------------------------------

cat("\n============================================\n")
cat("NEONATAL FIBROBLAST FIGURES COMPLETE\n")
cat("============================================\n")

cat("Figures generated: 8\n")
cat("Formats: PNG and PDF\n")
cat("PNG resolution: 300 dpi\n")
cat("PNG dimensions: 2400 x 1800 pixels\n")
cat("All figures: 8 x 6 inches\n")
cat("Trajectory state-number labels: disabled\n")
cat("Pseudotime scale: dark navy (early) to light blue (late)\n")

cat("\nNew output directory:\n")
cat(output_dir, "\n")

cat("\nComposition tables:\n")
cat("- condition_composition_by_state.csv\n")
cat("- population_composition_by_state.csv\n")

cat("\nDone!\n")
