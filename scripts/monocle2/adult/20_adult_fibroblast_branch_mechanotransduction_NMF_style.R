
# ============================================================
# 22_adult_fibroblast_branch_mechanotransduction.R
#
# Adult fibroblast branch-specific mechanotransduction analysis
#
# Uses:
#   - Existing rooted Monocle2 CDS
#   - Existing graph-region assignments
#   - Existing Seurat UCell metadata
#
# Does NOT:
#   - Re-run DDRTree
#   - Change the Monocle2 root
#   - Reassign graph regions
#   - Include NMF module scores
#
# Main outputs:
#   1. Branch-region activity summaries
#   2. Cell-type-stratified activity summaries
#   3. Activity distributions across graph regions
#   4. Cell-type-stratified activity plots
#   5. Branch-specific DDRTree activity overlays
#      (one figure per signature, six panels per figure)
#
# Interpretation:
#   - Pseudotime is inferred transcriptional ordering.
#   - Graph regions are not proven biological lineages.
#   - Differences across regions may reflect cell composition.
#   - Branch point activity is descriptive only (n = 3).
#
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

suppressPackageStartupMessages({
  library(SeuratObject)
  library(monocle)
  library(igraph)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})


# ============================================================
# 2. FILE PATHS
# ============================================================

seurat_file <- "adult_trajectory_refined.rds"

cds_file <- file.path(
  "monocle2_output",
  "fibroblast_focus",
  "adult_fibro_cds_root_state1.rds"
)

branch_file <- file.path(
  "figures",
  "adult_branch_analysis",
  "adult_fibroblast_branch_assignments.csv"
)

output_dir <- file.path(
  "figures",
  "adult_branch_mechanotransduction"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 3. SELECTED UCELL SIGNATURES
# ============================================================

# Original Seurat metadata column names.
# Only these eight signatures are included.

signature_columns <- c(
  "YAP_TEAD_UCell",
  "Integrin_FAK_UCell",
  "RhoA_ROCK_UCell",
  "Myofibroblast_UCell",
  "HALLMARK_TGF_BETA_SIGNALING_UCell",
  "REACTOME_TGF_BETA_RECEPTOR_SIGNALING_ACTIVATES_SMADS_UCell",
  "TGFb_Core_UCell",
  "TGFb_Inhibitory_UCell"
)


# Short names for figures.

signature_labels <- c(
  "YAP_TEAD_UCell" = "YAP/TEAD",
  "Integrin_FAK_UCell" = "Integrin/FAK",
  "RhoA_ROCK_UCell" = "RhoA/ROCK",
  "Myofibroblast_UCell" = "Myofibroblast",
  "HALLMARK_TGF_BETA_SIGNALING_UCell" = "TGFβ Signaling",
  "REACTOME_TGF_BETA_RECEPTOR_SIGNALING_ACTIVATES_SMADS_UCell" =
    "TGFβ/SMAD",
  "TGFb_Core_UCell" = "TGFβ Core",
  "TGFb_Inhibitory_UCell" = "TGFβ Inhibitory"
)


# ============================================================
# 4. GRAPH REGION SETTINGS
# ============================================================

region_levels <- c(
  "Shared trunk",
  "Branch point",
  "Y_24_arm",
  "Y_29_arm",
  "Y_43_arm",
  "Y_107_arm"
)

region_labels <- c(
  "Shared trunk" = "Shared trunk",
  "Branch point" = "Branch point (n=3)",
  "Y_24_arm" = "Y_24 arm",
  "Y_29_arm" = "Y_29 arm",
  "Y_43_arm" = "Y_43 arm",
  "Y_107_arm" = "Y_107 arm"
)

region_colours <- c(
  "Shared trunk" = "#8DBAD8",
  "Branch point" = "#777777",
  "Y_24_arm" = "#8B6BAE",
  "Y_29_arm" = "#548B78",
  "Y_43_arm" = "#D9A441",
  "Y_107_arm" = "#D96B5F"
)

# Branch-overlay figures use the plasma gradient via
# ggplot2::scale_colour_viridis_c(option = "plasma").
# Each signature retains its own observed score range.


# ============================================================
# 5. LOAD INPUT DATA
# ============================================================

cat("\n============================================\n")
cat("LOADING INPUT DATA\n")
cat("============================================\n")

cat("\nLoading Seurat object...\n")
seurat_obj <- readRDS(seurat_file)

cat("Seurat cells:", ncol(seurat_obj), "\n")

cat("\nLoading Monocle2 CDS...\n")
cds <- readRDS(cds_file)

cat("Monocle2 cells:", ncol(cds), "\n")

cat("\nLoading existing branch assignments...\n")
branch_data <- read.csv(
  branch_file,
  stringsAsFactors = FALSE
)

cat("Branch assignment rows:", nrow(branch_data), "\n")


# ============================================================
# 6. VALIDATE INPUT DATA
# ============================================================

cat("\nValidating input data...\n")

required_branch_columns <- c(
  "cell",
  "pseudotime",
  "State",
  "final_annotations",
  "condition",
  "graph_region"
)

missing_branch_columns <- setdiff(
  required_branch_columns,
  colnames(branch_data)
)

if (length(missing_branch_columns) > 0) {
  stop(
    "Missing branch assignment columns: ",
    paste(missing_branch_columns, collapse = ", ")
  )
}

missing_signatures <- setdiff(
  signature_columns,
  colnames(seurat_obj@meta.data)
)

if (length(missing_signatures) > 0) {
  stop(
    "Missing UCell metadata columns: ",
    paste(missing_signatures, collapse = ", ")
  )
}

if (anyDuplicated(branch_data$cell)) {
  stop("Duplicate cell barcodes found in branch assignment file.")
}

if (anyDuplicated(rownames(seurat_obj@meta.data))) {
  stop("Duplicate cell barcodes found in Seurat metadata.")
}

unknown_regions <- setdiff(
  unique(branch_data$graph_region),
  region_levels
)

if (length(unknown_regions) > 0) {
  stop(
    "Unexpected graph regions: ",
    paste(unknown_regions, collapse = ", ")
  )
}

if (!all(colnames(cds) %in% branch_data$cell)) {
  warning(
    "Some Monocle2 cells are not present in the branch assignment file."
  )
}


# ============================================================
# 7. EXTRACT UCELL METADATA
# ============================================================

cat("\nExtracting selected UCell scores...\n")

seurat_metadata <- seurat_obj@meta.data

seurat_metadata$cell <- rownames(seurat_metadata)

score_metadata <- seurat_metadata %>%
  select(
    cell,
    all_of(signature_columns)
  )


# ============================================================
# 8. MATCH CELLS AND CREATE ANALYSIS DATA
# ============================================================

cat("\nMatching branch assignments with UCell scores...\n")

common_cells <- intersect(
  branch_data$cell,
  score_metadata$cell
)

cat("Cells in branch assignments:", nrow(branch_data), "\n")
cat("Cells with matching UCell metadata:", length(common_cells), "\n")

if (length(common_cells) == 0) {
  stop("No matching cells found between branch assignments and Seurat.")
}

analysis_data <- branch_data %>%
  filter(cell %in% common_cells) %>%
  inner_join(
    score_metadata,
    by = "cell"
  ) %>%
  mutate(
    graph_region = factor(
      graph_region,
      levels = region_levels
    ),
    final_annotations = factor(
      final_annotations
    ),
    condition = factor(
      condition
    )
  )

if (nrow(analysis_data) == 0) {
  stop("Analysis dataset is empty.")
}

cat("Final analysis cells:", nrow(analysis_data), "\n")


# ============================================================
# 9. CHECK CELL COMPOSITION
# ============================================================

cat("\nCell counts by graph region:\n")

print(
  table(analysis_data$graph_region)
)

cat("\nCell type by graph region:\n")

print(
  table(
    analysis_data$graph_region,
    analysis_data$final_annotations
  )
)

cat("\nCondition by graph region:\n")

print(
  table(
    analysis_data$graph_region,
    analysis_data$condition
  )
)


# Save cell-type composition.

write.csv(
  as.data.frame(
    table(
      analysis_data$graph_region,
      analysis_data$final_annotations
    )
  ),
  file.path(
    output_dir,
    "branch_region_celltype_counts.csv"
  ),
  row.names = FALSE
)


# Save condition composition.

write.csv(
  as.data.frame(
    table(
      analysis_data$graph_region,
      analysis_data$condition
    )
  ),
  file.path(
    output_dir,
    "branch_region_condition_counts.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 10. CONVERT UCELL SCORES TO LONG FORMAT
# ============================================================

cat("\nPreparing long-format UCell data...\n")

long_data <- analysis_data %>%
  select(
    cell,
    pseudotime,
    State,
    condition,
    final_annotations,
    graph_region,
    all_of(signature_columns)
  ) %>%
  pivot_longer(
    cols = all_of(signature_columns),
    names_to = "signature",
    values_to = "UCell_score"
  ) %>%
  mutate(
    signature_label = unname(
      signature_labels[signature]
    )
  ) %>%
  filter(
    !is.na(UCell_score),
    !is.na(pseudotime)
  )

long_data$signature_label <- factor(
  long_data$signature_label,
  levels = unname(signature_labels)
)


# ============================================================
# 11. SUMMARY BY GRAPH REGION
# ============================================================

cat("\nCalculating graph-region summary statistics...\n")

region_summary <- long_data %>%
  group_by(
    signature,
    signature_label,
    graph_region
  ) %>%
  summarise(
    n_cells = n(),
    mean_UCell = mean(UCell_score, na.rm = TRUE),
    median_UCell = median(UCell_score, na.rm = TRUE),
    sd_UCell = sd(UCell_score, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  region_summary,
  file.path(
    output_dir,
    "mechanotransduction_region_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 12. SUMMARY BY CELL TYPE AND GRAPH REGION
# ============================================================

cat("\nCalculating cell-type-stratified summary statistics...\n")

celltype_summary <- long_data %>%
  group_by(
    signature,
    signature_label,
    final_annotations,
    graph_region
  ) %>%
  summarise(
    n_cells = n(),
    mean_UCell = mean(UCell_score, na.rm = TRUE),
    median_UCell = median(UCell_score, na.rm = TRUE),
    sd_UCell = sd(UCell_score, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  celltype_summary,
  file.path(
    output_dir,
    "mechanotransduction_celltype_region_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 13. PLOT: UCELL ACTIVITY BY GRAPH REGION
# ============================================================

cat("\nGenerating graph-region activity plot...\n")

region_plot <- ggplot(
  long_data,
  aes(
    x = graph_region,
    y = UCell_score,
    fill = graph_region
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.65,
    alpha = 0.8
  ) +
  geom_jitter(
    width = 0.15,
    size = 0.35,
    alpha = 0.15
  ) +
  facet_wrap(
    ~ signature_label,
    scales = "free_y",
    ncol = 2
  ) +
  scale_fill_manual(
    values = region_colours,
    labels = region_labels
  ) +
  scale_x_discrete(
    labels = region_labels
  ) +
  labs(
    title = "Mechanotransduction-associated activity across trajectory regions",
    x = NULL,
    y = "UCell score",
    fill = "Graph region"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 13
    ),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      size = 8
    ),
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    legend.position = "bottom"
  )

ggsave(
  file.path(
    output_dir,
    "01_activity_by_graph_region.png"
  ),
  region_plot,
  width = 12,
  height = 13,
  dpi = 300
)

ggsave(
  file.path(
    output_dir,
    "01_activity_by_graph_region.pdf"
  ),
  region_plot,
  width = 12,
  height = 13
)


# ============================================================
# 14. PLOT: CELL-TYPE-STRATIFIED REGION ACTIVITY
# ============================================================

cat("\nGenerating cell-type-stratified activity plot...\n")

celltype_region_plot <- ggplot(
  long_data,
  aes(
    x = graph_region,
    y = UCell_score,
    fill = graph_region
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.65,
    alpha = 0.8
  ) +
  geom_jitter(
    width = 0.12,
    size = 0.25,
    alpha = 0.12
  ) +
  facet_grid(
    signature_label ~ final_annotations,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = region_colours,
    labels = region_labels
  ) +
  scale_x_discrete(
    labels = region_labels
  ) +
  labs(
    title = "Cell-type-stratified mechanotransduction activity",
    x = NULL,
    y = "UCell score"
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 13
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 6
    ),
    strip.text.x = element_text(
      face = "bold",
      size = 8
    ),
    strip.text.y = element_text(
      face = "bold",
      size = 8
    ),
    legend.position = "none"
  )

ggsave(
  file.path(
    output_dir,
    "02_celltype_stratified_region_activity.png"
  ),
  celltype_region_plot,
  width = 15,
  height = 17,
  dpi = 300
)

ggsave(
  file.path(
    output_dir,
    "02_celltype_stratified_region_activity.pdf"
  ),
  celltype_region_plot,
  width = 15,
  height = 17
)


# ============================================================
# 15. EXTRACT EXISTING DDRTREE CELL COORDINATES
# ============================================================

cat("\nExtracting existing DDRTree cell coordinates...\n")

# reducedDimS contains the existing cell coordinates.
# Monocle2 generally stores these as 2 x number-of-cells.

cell_matrix <- reducedDimS(cds)

if (nrow(cell_matrix) == 2) {

  cell_matrix <- t(cell_matrix)

} else if (ncol(cell_matrix) == 2) {

  cell_matrix <- cell_matrix

} else {

  stop(
    "Could not identify the two DDRTree dimensions in reducedDimS(cds)."
  )
}

if (is.null(rownames(cell_matrix))) {
  stop("Cell barcodes are missing from DDRTree cell coordinates.")
}

cell_coords <- as.data.frame(cell_matrix)

colnames(cell_coords) <- c(
  "DDRTree_1",
  "DDRTree_2"
)

cell_coords$cell <- rownames(cell_coords)


# ============================================================
# 16. EXTRACT PRINCIPAL GRAPH AND VERTEX COORDINATES
# ============================================================

cat("\nExtracting Monocle2 principal graph...\n")

# Reuse the existing Monocle2 minimum spanning tree.

graph <- cds@minSpanningTree

if (is.null(graph) || !igraph::is_igraph(graph)) {
  stop("The Monocle2 CDS does not contain a valid principal graph.")
}

graph_vertex_names <- igraph::V(graph)$name

if (is.null(graph_vertex_names)) {
  stop("Principal graph vertex names are missing.")
}

cat("Graph vertices:", igraph::vcount(graph), "\n")
cat("Graph edges:", igraph::ecount(graph), "\n")


# Extract DDRTree principal graph vertex coordinates.

vertex_matrix <- reducedDimK(cds)

if (is.null(vertex_matrix)) {
  stop("Could not retrieve DDRTree vertex coordinates.")
}

# Determine whether vertex names are stored in rows or columns.

if (
  !is.null(colnames(vertex_matrix)) &&
  all(graph_vertex_names %in% colnames(vertex_matrix))
) {

  vertex_matrix <- t(vertex_matrix)

} else if (
  !is.null(rownames(vertex_matrix)) &&
  all(graph_vertex_names %in% rownames(vertex_matrix))
) {

  vertex_matrix <- vertex_matrix

} else {

  stop(
    "Could not match principal graph vertex names to reducedDimK(cds). ",
    "Inspect rownames(reducedDimK(cds)) and colnames(reducedDimK(cds))."
  )
}

# Reorder coordinates to match graph vertex names.

vertex_matrix <- vertex_matrix[
  graph_vertex_names,
  ,
  drop = FALSE
]

if (ncol(vertex_matrix) != 2) {
  stop("Expected exactly two DDRTree vertex coordinate dimensions.")
}

vertex_coords <- as.data.frame(vertex_matrix)

colnames(vertex_coords) <- c(
  "DDRTree_1",
  "DDRTree_2"
)

vertex_coords$vertex <- rownames(vertex_coords)


# ============================================================
# 17. CREATE PRINCIPAL GRAPH EDGE COORDINATES
# ============================================================

cat("\nPreparing principal graph edges for plotting...\n")

edge_data <- igraph::as_data_frame(
  graph,
  what = "edges"
)

if (!all(c("from", "to") %in% colnames(edge_data))) {
  stop("Could not identify principal graph edge endpoints.")
}

edge_data$from <- as.character(edge_data$from)
edge_data$to <- as.character(edge_data$to)

edge_plot_data <- edge_data %>%
  left_join(
    vertex_coords %>%
      transmute(
        from = vertex,
        x = DDRTree_1,
        y = DDRTree_2
      ),
    by = "from"
  ) %>%
  left_join(
    vertex_coords %>%
      transmute(
        to = vertex,
        xend = DDRTree_1,
        yend = DDRTree_2
      ),
    by = "to"
  )

if (
  anyNA(edge_plot_data$x) ||
  anyNA(edge_plot_data$y) ||
  anyNA(edge_plot_data$xend) ||
  anyNA(edge_plot_data$yend)
) {
  stop("Some principal graph edges could not be matched to coordinates.")
}

cat("Principal graph edges prepared:", nrow(edge_plot_data), "\n")


# ============================================================
# 18. COMBINE DDRTREE COORDINATES WITH UCELL SCORES
# ============================================================

cat("\nCombining DDRTree coordinates with branch assignments...\n")

branch_plot_data <- cell_coords %>%
  inner_join(
    analysis_data %>%
      select(
        cell,
        graph_region,
        final_annotations,
        condition,
        all_of(signature_columns)
      ),
    by = "cell"
  ) %>%
  mutate(
    graph_region = factor(
      graph_region,
      levels = region_levels
    )
  )

cat(
  "Cells represented in DDRTree overlays:",
  nrow(branch_plot_data),
  "\n"
)

if (nrow(branch_plot_data) == 0) {
  stop("No cells matched between DDRTree coordinates and analysis data.")
}


# ============================================================
# 19. BRANCH-SPECIFIC DDRTREE ACTIVITY OVERLAYS
# ============================================================

cat("\n============================================\n")
cat("GENERATING BRANCH-SPECIFIC DDRTREE OVERLAYS\n")
cat("============================================\n")

# Each signature receives its own figure.
#
# Each figure has six panels:
#   Shared trunk
#   Branch point
#   Y_24 arm
#   Y_29 arm
#   Y_43 arm
#   Y_107 arm
#
# In every panel:
#   Grey cells = complete trajectory context
#   Dark grey lines = Monocle2 principal graph
#   Coloured cells = cells assigned to that graph region
#
# UCell scores are displayed using a continuous colour gradient.
#
# The branch point contains only three cells and should be
# interpreted descriptively.

# Use the exact branch-overlay plotting implementation from
# 22_adult_fibroblast_branch_NMF.R so the NMF and mechanotransduction
# figures share identical panel construction, graph styling, spacing,
# coordinate handling, and legend formatting.

make_branch_overlay <- function(score_col, signature_label) {

  cell_panel_data <- branch_plot_data %>%
    select(
      cell,
      DDRTree_1,
      DDRTree_2,
      graph_region,
      all_of(score_col)
    )

  names(cell_panel_data)[
    names(cell_panel_data) == score_col
  ] <- "score"

  cell_panel_data$graph_region <- factor(
    cell_panel_data$graph_region,
    levels = region_levels
  )

  # Repeat all trajectory cells in each facet as the grey background.
  panel_data <- tidyr::crossing(
    cell_panel_data,
    panel_region = factor(
      region_levels,
      levels = region_levels
    )
  )

  # Only colour cells assigned to the graph region shown in each facet.
  highlight_data <- panel_data %>%
    filter(
      as.character(graph_region) ==
        as.character(panel_region)
    )

  ggplot() +
    geom_point(
      data = panel_data,
      aes(DDRTree_1, DDRTree_2),
      colour = "grey85",
      size = 0.55,
      alpha = 0.55
    ) +
    geom_segment(
      data = edge_plot_data,
      aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend
      ),
      inherit.aes = FALSE,
      colour = "grey25",
      linewidth = 0.35
    ) +
    geom_point(
      data = vertex_coords,
      aes(DDRTree_1, DDRTree_2),
      inherit.aes = FALSE,
      shape = 21,
      size = 0.9,
      stroke = 0.2,
      fill = "white",
      colour = "grey25"
    ) +
    geom_point(
      data = highlight_data,
      aes(DDRTree_1, DDRTree_2, colour = score),
      size = 0.8,
      alpha = 0.95
    ) +
    facet_wrap(
      ~ panel_region,
      ncol = 2,
      drop = FALSE
    ) +
    ggplot2::scale_colour_viridis_c(
      option = "plasma",
      name = "UCell\nscore"
    ) +
    coord_equal() +
    labs(
      title = paste0(
        signature_label,
        " activity across adult fibroblast graph regions"
      ),
      subtitle = paste(
        "Each panel highlights cells assigned to that graph region;",
        "remaining cells are grey"
      ),
      x = "DDRTree component 1",
      y = "DDRTree component 2"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 14,
        hjust = 0
      ),
      plot.subtitle = element_text(
        size = 10,
        hjust = 0
      ),
      strip.text = element_text(
        face = "bold",
        size = 10
      ),
      strip.background = element_rect(
        fill = "grey95",
        colour = "grey35",
        linewidth = 0.35
      ),
      legend.position = "right",
      legend.title = element_text(
        face = "bold",
        size = 10
      ),
      legend.text = element_text(size = 9),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 9),
      plot.margin = margin(8, 12, 8, 8)
    )
}

cat("\nGenerating eight six-panel branch-specific DDRTree overlays...\n")

for (sig in signature_columns) {

  short_name <- unname(signature_labels[sig])
  cat("Generating overlay:", short_name, "\n")

  overlay_plot <- make_branch_overlay(
    score_col = sig,
    signature_label = short_name
  )

  safe_name <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    short_name
  )

  ggsave(
    filename = file.path(
      output_dir,
      paste0("03_Branch_overlay_", safe_name, ".png")
    ),
    plot = overlay_plot,
    width = 12,
    height = 10,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = file.path(
      output_dir,
      paste0("03_Branch_overlay_", safe_name, ".pdf")
    ),
    plot = overlay_plot,
    width = 12,
    height = 10,
    bg = "white"
  )
}

# ============================================================
# 20. SAVE COMBINED ANALYSIS DATA
# ============================================================

cat("\nSaving analysis datasets...\n")

write.csv(
  analysis_data,
  file.path(
    output_dir,
    "adult_fibroblast_branch_mechanotransduction_data.csv"
  ),
  row.names = FALSE
)

write.csv(
  long_data,
  file.path(
    output_dir,
    "adult_fibroblast_branch_mechanotransduction_long.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 21. FINAL REPORT
# ============================================================

cat("\n============================================\n")
cat("BRANCH MECHANOTRANSDUCTION ANALYSIS COMPLETE\n")
cat("============================================\n")

cat("\nCells in analysis:", nrow(analysis_data), "\n")

cat("\nSelected signatures:\n")
cat(
  paste(
    unname(signature_labels),
    collapse = ", "
  ),
  "\n"
)

cat("\nGraph region counts:\n")
print(
  table(analysis_data$graph_region)
)

cat("\nCell type counts:\n")
print(
  table(analysis_data$final_annotations)
)

cat("\nOutput directory:\n")
cat(output_dir, "\n")

cat("\nInterpretation notes:\n")
cat("- Pseudotime is inferred transcriptional ordering, not elapsed time.\n")
cat("- Graph regions are inferred trajectory regions, not proven lineages.\n")
cat("- Branch-specific overlays show spatial activity patterns.\n")
cat("- Region-level differences may reflect cell-type composition.\n")
cat("- Branch point activity is descriptive only (n = 3).\n")
cat("- Y_43 and Y_107 arms have almost no Control cells.\n")
cat("- No causal or differentiation claims should be made from these plots.\n")

cat("\n============================================\n")
cat("SCRIPT FINISHED\n")
cat("============================================\n")
