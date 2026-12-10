#!/usr/bin/env Rscript

# ============================================================
# 04_fibroblast_compare_roots.R
#
# Compare Monocle2 pseudotime trajectories using Root State 3
# and Root State 4.
#
# Input:
#   monocle2_output/fibroblast_cds_ddrtree.rds
#
# Outputs:
#   monocle2_output/root_comparison/
#
# Includes:
#   - Clean trajectory plots by cell type
#   - Clean trajectory plots by condition
#   - Clean pseudotime plots
#   - Pseudotime metadata for each root
#   - State composition summaries
#   - Root comparison summary
#
# ============================================================


# ------------------------------------------------------------
# 1. LIBRARIES AND ENVIRONMENT
# ------------------------------------------------------------

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(Biobase)
library(ggplot2)
library(dplyr)


# ------------------------------------------------------------
# 2. FILE PATHS
# ------------------------------------------------------------

input_file <- "monocle2_output/fibroblast_cds_ddrtree.rds"

output_dir <- "monocle2_output/root_comparison"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("\n============================================\n")
cat("FIBROBLAST ROOT COMPARISON\n")
cat("============================================\n")


# ------------------------------------------------------------
# 3. LOAD DDRTREE OBJECT
# ------------------------------------------------------------

cat("\nLoading fibroblast DDRTree object...\n")

fibroblast_cds <- readRDS(input_file)

cat("Cells:", ncol(fibroblast_cds), "\n")
cat("Genes:", nrow(fibroblast_cds), "\n")


# ------------------------------------------------------------
# 4. ASSIGN ORIGINAL STATES
# ------------------------------------------------------------

cat("\nAssigning original Monocle2 states...\n")

# This must be run before specifying root_state.
fibroblast_cds <- orderCells(fibroblast_cds)

original_states <- table(pData(fibroblast_cds)$State)

cat("\nOriginal state distribution:\n")
print(original_states)

write.csv(
  as.data.frame(original_states),
  file.path(output_dir, "original_state_distribution.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 5. CHECK ROOT STATES
# ------------------------------------------------------------

root_states <- c(3, 4)

available_states <- as.integer(
  names(table(pData(fibroblast_cds)$State))
)

if (!all(root_states %in% available_states)) {
  stop(
    "One or more requested root states are not present. ",
    "Available states: ",
    paste(available_states, collapse = ", ")
  )
}

cat("\nRoot states to compare:\n")
print(root_states)


# ------------------------------------------------------------
# 6. PLOT SETTINGS
# ------------------------------------------------------------

celltype_colours <- c(
  "ECM Fibroblast" = "#F8766D",
  "Fibroblast" = "#00BA38",
  "Fibroblast Progenitor" = "#619CFF"
)

condition_colours <- c(
  "Control" = "#F8766D",
  "Injured" = "#00BFC4"
)

pseudotime_colours <- c(
  "#17324D",
  "#285B7E",
  "#3D82AD",
  "#56B1F7"
)


# ------------------------------------------------------------
# 7. FUNCTION TO GENERATE CLEAN TRAJECTORY PLOTS
# ------------------------------------------------------------

make_trajectory_plot <- function(
    cds,
    colour_variable,
    plot_title,
    colour_values = NULL
) {

  p <- plot_cell_trajectory(
    cds,
    color_by = colour_variable,
    show_tree = TRUE,
    show_branch_points = TRUE,
    show_state = FALSE,
    show_cell_names = FALSE,
    cell_size = 1.3,
    cell_link_size = 0.7
  ) +
    labs(
      title = plot_title,
      x = "Component 1",
      y = "Component 2",
      colour = NULL
    ) +
    theme_classic(base_size = 16) +
    theme(
      plot.title = element_text(
        size = 19,
        face = "bold",
        hjust = 0.5
      ),
      axis.title = element_text(
        size = 17,
        face = "bold"
      ),
      axis.text = element_text(
        size = 13,
        colour = "black"
      ),
      legend.title = element_text(
        size = 14,
        face = "bold"
      ),
      legend.text = element_text(size = 12),
      legend.position = "right",
      axis.line = element_line(
        colour = "black",
        linewidth = 0.7
      ),
      axis.ticks = element_line(
        colour = "black",
        linewidth = 0.7
      ),
      plot.margin = margin(15, 15, 15, 15)
    )

  if (!is.null(colour_values)) {
    p <- p +
      scale_colour_manual(
        values = colour_values,
        drop = FALSE
      )
  }

  if (colour_variable == "Pseudotime") {
    p <- p +
      scale_colour_gradientn(
        colours = pseudotime_colours,
        name = "Pseudotime"
      )
  }

  return(p)
}


# ------------------------------------------------------------
# 8. FUNCTION TO SUMMARIZE EACH ROOT
# ------------------------------------------------------------

summarize_root <- function(cds, root_state) {

  metadata <- pData(cds)

  metadata$State <- factor(metadata$State)

  pseudotime_summary <- data.frame(
    Root_State = root_state,
    Min = min(metadata$Pseudotime, na.rm = TRUE),
    Q1 = quantile(metadata$Pseudotime, 0.25, na.rm = TRUE),
    Median = median(metadata$Pseudotime, na.rm = TRUE),
    Mean = mean(metadata$Pseudotime, na.rm = TRUE),
    Q3 = quantile(metadata$Pseudotime, 0.75, na.rm = TRUE),
    Max = max(metadata$Pseudotime, na.rm = TRUE)
  )

  state_condition <- as.data.frame(
    table(
      State = metadata$State,
      condition = metadata$condition
    )
  )

  state_celltype <- as.data.frame(
    table(
      State = metadata$State,
      final_annotations = metadata$final_annotations
    )
  )

  list(
    pseudotime_summary = pseudotime_summary,
    state_condition = state_condition,
    state_celltype = state_celltype
  )
}


# ------------------------------------------------------------
# 9. RUN EACH ROOT STATE
# ------------------------------------------------------------

root_summaries <- list()

for (root_state in root_states) {

  cat("\n\n============================================\n")
  cat("RERUNNING PSEUDOTIME: ROOT STATE", root_state, "\n")
  cat("============================================\n")

  # Re-root from the original state-assigned DDRTree object.
  cds_rooted <- orderCells(
    fibroblast_cds,
    root_state = root_state
  )

  root_dir <- file.path(
    output_dir,
    paste0("root_state_", root_state)
  )

  dir.create(
    root_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )


  # ----------------------------------------------------------
  # 9A. SAVE ROOTED CDS
  # ----------------------------------------------------------

  saveRDS(
    cds_rooted,
    file.path(
      root_dir,
      paste0("fibroblast_cds_root_state_", root_state, ".rds")
    )
  )


  # ----------------------------------------------------------
  # 9B. EXTRACT METADATA
  # ----------------------------------------------------------

  metadata <- pData(cds_rooted)

  metadata$cell_id <- rownames(metadata)

  metadata$Pseudotime <- as.numeric(metadata$Pseudotime)

  metadata$State <- as.character(metadata$State)

  write.csv(
    metadata,
    file.path(
      root_dir,
      paste0("pseudotime_metadata_root_", root_state, ".csv")
    ),
    row.names = FALSE
  )


  # ----------------------------------------------------------
  # 9C. PSEUDOTIME SUMMARY
  # ----------------------------------------------------------

  summaries <- summarize_root(
    cds_rooted,
    root_state
  )

  root_summaries[[as.character(root_state)]] <-
    summaries$pseudotime_summary

  cat("\nPseudotime summary:\n")
  print(summaries$pseudotime_summary)

  write.csv(
    summaries$pseudotime_summary,
    file.path(root_dir, "pseudotime_summary.csv"),
    row.names = FALSE
  )


  # ----------------------------------------------------------
  # 9D. STATE COMPOSITION
  # ----------------------------------------------------------

  cat("\nState by condition:\n")
  print(
    xtabs(
      ~ State + condition,
      data = metadata
    )
  )

  cat("\nState by cell type:\n")
  print(
    xtabs(
      ~ State + final_annotations,
      data = metadata
    )
  )

  write.csv(
    summaries$state_condition,
    file.path(root_dir, "state_by_condition.csv"),
    row.names = FALSE
  )

  write.csv(
    summaries$state_celltype,
    file.path(root_dir, "state_by_celltype.csv"),
    row.names = FALSE
  )


  # ----------------------------------------------------------
  # 9E. PLOT BY CELL TYPE
  # ----------------------------------------------------------

  p_celltype <- make_trajectory_plot(
    cds = cds_rooted,
    colour_variable = "final_annotations",
    plot_title = paste(
      "Fibroblast trajectory - Root State",
      root_state
    ),
    colour_values = celltype_colours
  )

  ggsave(
    filename = file.path(
      root_dir,
      paste0("trajectory_celltype_root_", root_state, ".png")
    ),
    plot = p_celltype,
    width = 11,
    height = 8,
    dpi = 300,
    bg = "white"
  )


  # ----------------------------------------------------------
  # 9F. PLOT BY CONDITION
  # ----------------------------------------------------------

  p_condition <- make_trajectory_plot(
    cds = cds_rooted,
    colour_variable = "condition",
    plot_title = paste(
      "Fibroblast trajectory by condition - Root State",
      root_state
    ),
    colour_values = condition_colours
  )

  ggsave(
    filename = file.path(
      root_dir,
      paste0("trajectory_condition_root_", root_state, ".png")
    ),
    plot = p_condition,
    width = 11,
    height = 8,
    dpi = 300,
    bg = "white"
  )


  # ----------------------------------------------------------
  # 9G. PLOT BY PSEUDOTIME
  # ----------------------------------------------------------

  p_pseudotime <- make_trajectory_plot(
    cds = cds_rooted,
    colour_variable = "Pseudotime",
    plot_title = paste(
      "Fibroblast pseudotime trajectory - Root State",
      root_state
    )
  )

  ggsave(
    filename = file.path(
      root_dir,
      paste0("trajectory_pseudotime_root_", root_state, ".png")
    ),
    plot = p_pseudotime,
    width = 11,
    height = 8,
    dpi = 300,
    bg = "white"
  )


  cat("\nSaved plots and metadata for Root State", root_state, "\n")
}


# ------------------------------------------------------------
# 10. COMPARE PSEUDOTIME SUMMARIES
# ------------------------------------------------------------

comparison_table <- bind_rows(root_summaries)

cat("\n\n============================================\n")
cat("ROOT STATE COMPARISON\n")
cat("============================================\n")

print(comparison_table)

write.csv(
  comparison_table,
  file.path(output_dir, "root_state_comparison.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 11. SAVE SESSION INFORMATION
# ------------------------------------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)


# ------------------------------------------------------------
# 12. FINISHED
# ------------------------------------------------------------

cat("\n============================================\n")
cat("ROOT COMPARISON COMPLETE!\n")
cat("============================================\n")

cat("\nOutput directory:\n")
cat(output_dir, "\n")

cat("\nGenerated plots for Root State 3 and Root State 4:\n")
cat("- Cell type\n")
cat("- Condition\n")
cat("- Pseudotime\n")

cat("\n============================================\n")
