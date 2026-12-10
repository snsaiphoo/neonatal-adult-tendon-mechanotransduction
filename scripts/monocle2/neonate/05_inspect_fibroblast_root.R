
#!/usr/bin/env Rscript

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(Biobase)
library(dplyr)
library(ggplot2)

input_file <- "monocle2_output/fibroblast_cds_ordered.rds"
output_dir <- "monocle2_output"

fibroblast_cds <- readRDS(input_file)
pd <- pData(fibroblast_cds) %>% as.data.frame()

# Plot trajectory coloured by state
p_state <- plot_cell_trajectory(
  fibroblast_cds,
  color_by = "State"
)

ggsave(
  file.path(output_dir, "fibroblast_trajectory_state.png"),
  p_state,
  width = 9,
  height = 7,
  dpi = 300
)

# Summarize condition composition within each state
state_summary <- pd %>%
  group_by(State) %>%
  summarise(
    total_cells = n(),
    control_cells = sum(condition == "Control"),
    injured_cells = sum(condition == "Injured"),
    control_percent = 100 * mean(condition == "Control"),
    injured_percent = 100 * mean(condition == "Injured"),
    median_pseudotime = median(Pseudotime),
    .groups = "drop"
  )

cat("\nSTATE SUMMARY:\n")
print(state_summary)

write.csv(
  state_summary,
  file.path(output_dir, "fibroblast_state_summary.csv"),
  row.names = FALSE
)

# Cell population composition within each state
celltype_summary <- pd %>%
  count(State, final_annotations) %>%
  group_by(State) %>%
  mutate(percent_within_state = 100 * n / sum(n)) %>%
  ungroup()

cat("\nCELL TYPE COMPOSITION BY STATE:\n")
print(celltype_summary)

write.csv(
  celltype_summary,
  file.path(output_dir, "fibroblast_celltype_by_state.csv"),
  row.names = FALSE
)

cat("\nState inspection completed.\n")
