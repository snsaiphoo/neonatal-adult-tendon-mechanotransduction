# ============================================================
# 13_adult_mechanotransduction_pseudotime.R
#
# Purpose:
# Map mechanotransduction UCell activity along the
# State 1-rooted adult fibroblast Monocle 2 trajectory.
#
# Dataset:
# Adult Control vs Injured (7 dpi)
#
# Root:
# State 1
#
# Outputs for each signature:
# 1. LOESS activity vs pseudotime
# 2. UCell activity mapped onto DDRTree
#
# Also generates:
# 3. Combined six-panel LOESS figure
# 4. Combined six-panel DDRTree figure
# 5. CSV summary of UCell activity
#
# IMPORTANT:
# - Does not rebuild DDRTree.
# - Does not use UCell scores to construct pseudotime.
# - Fits ONE LOESS curve across all cells.
# ============================================================


# ------------------------------------------------------------
# 1. LIBRARIES
# ------------------------------------------------------------

.libPaths(c(
  "~/R/monocle2_legacy",
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(dplyr)
library(ggplot2)
library(monocle)
library(Biobase)
library(gridExtra)


# ------------------------------------------------------------
# 2. FILE PATHS
# ------------------------------------------------------------

output_dir <- "monocle2_output/fibroblast_focus"

figure_dir <- file.path(
  output_dir,
  "mechanotransduction_pseudotime"
)

loess_dir <- file.path(
  figure_dir,
  "LOESS_pseudotime"
)

trajectory_dir <- file.path(
  figure_dir,
  "DDRTree_activity_maps"
)

dir.create(loess_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(trajectory_dir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------
# 3. LOAD STATE 1-ROOTED CDS
# ------------------------------------------------------------

cds <- readRDS(
  file.path(
    output_dir,
    "adult_fibro_cds_root_state1.rds"
  )
)

# Extract cell metadata from Monocle2 object
metadata <- pData(cds)

cat("\nMetadata extracted successfully\n")
cat("Metadata dimensions:", dim(metadata), "\n")

cat("\nLoaded State 1-rooted Monocle 2 object\n")
cat("Cells:", ncol(cds), "\n")
cat("Genes:", nrow(cds), "\n")


# ------------------------------------------------------------
# IDENTIFY ALL UCELL SIGNATURES
# ------------------------------------------------------------
signatures <- c(
  "GOBP_EXTRACELLULAR_STRUCTURE_ORGANIZATION_UCell",
  "GOBP_FIBROBLAST_ACTIVATION_UCell",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION_UCell",
  "HALLMARK_INFLAMMATORY_RESPONSE_UCell",
  "HALLMARK_TGF_BETA_SIGNALING_UCell",
  "Integrin_FAK_UCell",
  "Myofibroblast_UCell",
  "REACTOME_TGF_BETA_RECEPTOR_SIGNALING_ACTIVATES_SMADS_UCell",
  "RhoA_ROCK_UCell",
  "TGFb_Core_UCell",
  "TGFb_Inhibitory_UCell",
  "YAP_TEAD_UCell"
)
cat("\nTotal UCell signatures identified:", length(signatures), "\n")
print(signatures)

# ------------------------------------------------------------
# 5. CHECK METADATA
# ------------------------------------------------------------

metadata <- pData(cds) %>%
  as.data.frame()

required_columns <- c(
  "Pseudotime",
  "condition",
  "final_annotations",
  signatures
)

missing_columns <- setdiff(
  required_columns,
  colnames(metadata)
)

if (length(missing_columns) > 0) {

  stop(
    "\nMissing metadata columns:\n",
    paste(missing_columns, collapse = "\n"),
    "\n\nCheck whether the UCell scores have been ",
    "transferred into the Monocle CDS object."
  )
}


# ------------------------------------------------------------
# 6. PREPARE DATA
# ------------------------------------------------------------

metadata <- metadata %>%
  mutate(
    Pseudotime = as.numeric(Pseudotime),
    condition = as.character(condition)
  ) %>%
  filter(
    !is.na(Pseudotime),
    !is.na(condition)
  )

cat("\nCell counts by condition:\n")
print(table(metadata$condition))

cat("\nPseudotime range:\n")
print(range(metadata$Pseudotime))


# ------------------------------------------------------------
# 7. RESHAPE UCELL SCORES USING BASE R
# ------------------------------------------------------------

score_data <- do.call(
  rbind,
  lapply(signatures, function(sig) {

    data.frame(
      Pseudotime = metadata$Pseudotime,
      condition = metadata$condition,
      final_annotations = metadata$final_annotations,
      Signature = sig,
      UCell_Score = metadata[[sig]],
      stringsAsFactors = FALSE
    )

  })
)

score_data <- score_data[
  !is.na(score_data$UCell_Score) &
    !is.na(score_data$Pseudotime),
]

score_data$Signature <- factor(
  score_data$Signature,
  levels = signatures
)

rownames(score_data) <- NULL

cat("\nUCell score data prepared:\n")
print(dim(score_data))

cat("\nCells per signature:\n")
print(table(score_data$Signature))

# ------------------------------------------------------------
# 8. SAVE SUMMARY STATISTICS
# ------------------------------------------------------------

signature_summary <- score_data %>%
  group_by(Signature) %>%
  summarise(
    Mean_UCell = mean(UCell_Score, na.rm = TRUE),
    Median_UCell = median(UCell_Score, na.rm = TRUE),
    SD_UCell = sd(UCell_Score, na.rm = TRUE),
    Min_UCell = min(UCell_Score, na.rm = TRUE),
    Max_UCell = max(UCell_Score, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

write.csv(
  signature_summary,
  file.path(
    figure_dir,
    "mechanotransduction_UCell_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# 9. COMMON PLOT THEME
# ------------------------------------------------------------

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
# 10. FUNCTION: LOESS PSEUDOTIME PLOT
# ------------------------------------------------------------

make_loess_plot <- function(signature_name) {

  # Subset data for the selected signature
  plot_data <- score_data %>%
    filter(Signature == signature_name)

  # Calculate individual y-axis range
  y_min <- min(plot_data$UCell_Score, na.rm = TRUE)
  y_max <- max(plot_data$UCell_Score, na.rm = TRUE)

  # Add 10% padding
  y_padding <- (y_max - y_min) * 0.10

  # Handle cases where all scores are identical
  if (y_padding == 0) {
    y_padding <- 0.01
  }

  # Set lower limit to zero if scores are non-negative
  lower_limit <- max(0, y_min - y_padding)
  upper_limit <- y_max + y_padding

  # Generate LOESS plot
  p <- ggplot(
    plot_data,
    aes(
      x = Pseudotime,
      y = UCell_Score
    )
  ) +

    # One overall LOESS curve with confidence interval
    geom_smooth(
      method = "loess",
      formula = y ~ x,
      span = 0.75,
      se = TRUE,
      color = "#2166AC",
      fill = "#92C5DE",
      linewidth = 1.2
    ) +

    # Individual y-axis range for each signature
    coord_cartesian(
      ylim = c(lower_limit, upper_limit)
    ) +

    labs(
      title = signature_name,
      subtitle = "Overall UCell activity across pseudotime",
      x = "Pseudotime",
      y = "UCell Activity Score"
    ) +

    plot_theme

  return(p)
}

# ------------------------------------------------------------
# 11. FUNCTION: DDRTREE ACTIVITY MAP
# ------------------------------------------------------------

make_trajectory_plot <- function(signature_name) {

  p <- plot_cell_trajectory(
    cds,
    color_by = signature_name,
    show_branch_points = TRUE,
    show_branch_labels = TRUE
  ) +

    scale_color_gradientn(
      colours = c(
        "#F7FBFF",
        "#6BAED6",
        "#2171B5",
        "#08306B"
      ),
      name = "UCell Activity"
    ) +

    ggtitle(
      signature_name,
      subtitle = "UCell activity mapped onto the State 1-rooted DDRTree"
    ) +

    plot_theme

  return(p)
}


# ------------------------------------------------------------
# 12. GENERATE INDIVIDUAL LOESS FIGURES
# ------------------------------------------------------------

loess_plots <- list()

for (sig in signatures) {

  cat("\nGenerating LOESS plot:", sig, "\n")

  p <- make_loess_plot(sig)

  loess_plots[[sig]] <- p

  safe_name <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    sig
  )

  ggsave(
    filename = file.path(
      loess_dir,
      paste0(safe_name, "_LOESS.png")
    ),
    plot = p,
    width = 8,
    height = 5.5,
    dpi = 300
  )
}


# ------------------------------------------------------------
# 13. GENERATE INDIVIDUAL DDRTREE FIGURES
# ------------------------------------------------------------

trajectory_plots <- list()

for (sig in signatures) {

  cat("\nGenerating DDRTree activity map:", sig, "\n")

  p <- make_trajectory_plot(sig)

  trajectory_plots[[sig]] <- p

  safe_name <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    sig
  )

  ggsave(
    filename = file.path(
      trajectory_dir,
      paste0(safe_name, "_DDRTree.png")
    ),
    plot = p,
    width = 8,
    height = 6,
    dpi = 300
  )
}


# ------------------------------------------------------------
# 14. COMBINED SIX-PANEL LOESS FIGURE
# ------------------------------------------------------------

loess_grobs <- lapply(
  loess_plots,
  function(p) p + theme(legend.position = "none")
)

combined_loess <- arrangeGrob(
  grobs = loess_grobs,
  ncol = 2,
  top = "UCell Gene Signature Activity Along Adult Fibroblast Pseudotime"
)

ggsave(
  filename = file.path(
    figure_dir,
    "Combined_Mechanotransduction_LOESS.png"
  ),
  plot = combined_loess,
  width = 12,
  height = 13,
  dpi = 300
)


# ------------------------------------------------------------
# 15. COMBINED SIX-PANEL DDRTREE FIGURE
# ------------------------------------------------------------

combined_trajectory <- arrangeGrob(
  grobs = trajectory_plots,
  ncol = 2,
  top = "Mechanotransduction Activity Across the Adult Fibroblast DDRTree"
)

ggsave(
  filename = file.path(
    figure_dir,
    "Combined_Mechanotransduction_DDRTree.png"
  ),
  plot = combined_trajectory,
  width = 14,
  height = 18,
  dpi = 300
)


# ------------------------------------------------------------
# 16. SAVE PLOT OBJECTS
# ------------------------------------------------------------

saveRDS(
  loess_plots,
  file.path(
    figure_dir,
    "mechanotransduction_LOESS_plots.rds"
  )
)

saveRDS(
  trajectory_plots,
  file.path(
    figure_dir,
    "mechanotransduction_DDRTree_plots.rds"
  )
)


# ------------------------------------------------------------
# 17. COMPLETION SUMMARY
# ------------------------------------------------------------

cat("\n============================================\n")
cat("MECHANOTRANSDUCTION ANALYSIS COMPLETE\n")
cat("============================================\n")

cat("\nOutput directory:\n")
cat(normalizePath(figure_dir), "\n")

cat("\nLOESS figures:\n")
print(list.files(loess_dir))

cat("\nDDRTree activity maps:\n")
print(list.files(trajectory_dir))

cat("\nCombined figures:\n")
print(
  list.files(
    figure_dir,
    pattern = "Combined"
  )
)

cat("\nAnalysis finished successfully.\n")
