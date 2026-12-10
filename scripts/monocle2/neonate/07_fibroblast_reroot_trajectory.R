#!/usr/bin/env Rscript

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(Biobase)
library(ggplot2)

input_file <- "monocle2_output/fibroblast_cds_ordered.rds"
output_dir <- "monocle2_output"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading fibroblast DDRTree object...\n")

cds <- readRDS(input_file)

cat("Cells:", ncol(cds), "\n")

# ------------------------------------------------------------
# Function to reroot and save trajectory
# ------------------------------------------------------------

reroot_trajectory <- function(cds, root_state, output_dir) {

  cat("\n============================================\n")
  cat("Rerooting trajectory at State", root_state, "\n")
  cat("============================================\n")

  ordered_cds <- orderCells(
    cds,
    root_state = root_state
  )

  # Save ordered CellDataSet
  saveRDS(
    ordered_cds,
    file.path(
      output_dir,
      paste0("fibroblast_cds_root_state_", root_state, ".rds")
    )
  )

  # Pseudotime plot
  p <- plot_cell_trajectory(
    ordered_cds,
    color_by = "Pseudotime",
    show_branch_points = TRUE,
    show_state_number = TRUE
  ) +
    ggtitle(
      paste("Fibroblast trajectory - Root State", root_state)
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 16
      )
    )

  ggsave(
    file.path(
      output_dir,
      paste0(
        "fibroblast_pseudotime_root_state_",
        root_state,
        ".png"
      )
    ),
    p,
    width = 10,
    height = 7,
    dpi = 300
  )

  # Export pseudotime metadata
  metadata <- pData(ordered_cds)

  pseudotime_df <- data.frame(
    Cell = rownames(metadata),
    Pseudotime = metadata$Pseudotime,
    State = metadata$State,
    condition = metadata$condition,
    final_annotations = metadata$final_annotations
  )

  write.csv(
    pseudotime_df,
    file.path(
      output_dir,
      paste0(
        "fibroblast_pseudotime_root_state_",
        root_state,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  cat("\nPseudotime summary:\n")
  print(summary(pseudotime_df$Pseudotime))

  cat("\nCondition by state:\n")
  print(table(
    pseudotime_df$condition,
    pseudotime_df$State
  ))

  cat("\nSaved trajectory for root State", root_state, "\n")

  return(ordered_cds)
}

# ------------------------------------------------------------
# Test State 3 as root
# ------------------------------------------------------------

cds_root3 <- reroot_trajectory(
  cds = cds,
  root_state = 3,
  output_dir = output_dir
)

# ------------------------------------------------------------
# Test State 4 as root
# ------------------------------------------------------------

cds_root4 <- reroot_trajectory(
  cds = cds,
  root_state = 4,
  output_dir = output_dir
)

cat("\n============================================\n")
cat("BOTH ROOT COMPARISONS COMPLETED\n")
cat("============================================\n")


