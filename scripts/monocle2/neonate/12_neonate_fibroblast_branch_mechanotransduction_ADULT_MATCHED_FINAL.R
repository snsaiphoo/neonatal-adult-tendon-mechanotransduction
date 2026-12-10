#!/usr/bin/env Rscript

# ============================================================
# 12_neonate_fibroblast_branch_mechanotransduction_ADULT_STYLE_FINAL.R
#
# Neonatal branch-specific mechanotransduction analysis.
#
# Adapted from the adult branch-specific workflow:
# 22_adult_fibroblast_branch_mechanotransduction.R
#
# Uses:
#   - Existing State 3-rooted neonatal Monocle2 CDS
#   - Existing neonatal graph-region cell assignments from Script 09B
#   - Existing neonatal Seurat UCell metadata
#
# Does NOT:
#   - Re-run DDRTree or change the root
#   - Recalculate or modify graph-region assignments
#   - Include NMF modules or SCENIC regulons
#
# Includes all 12 neonatal UCell signatures.
#
# IMPORTANT:
# Graph regions are topology-based descriptive groups, not validated
# biological lineages. The branch-point group may contain very few
# cells because cells were assigned to their nearest graph vertex.
# UCell comparisons are descriptive cell-level summaries; the dataset
# does not contain biological replicate IDs for replicate-aware tests.
# ============================================================

.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

suppressPackageStartupMessages({
  library(monocle)
  library(Biobase)
  library(SeuratObject)
  library(igraph)
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(scales)
})

# ============================================================
# 1. PATHS
# ============================================================

seurat_file <- "../neonate_trajectory_refined.rds"

cds_file <- file.path(
  "monocle2_output", "root_comparison", "root_state_3",
  "fibroblast_cds_root_state_3.rds"
)

branch_file <- file.path(
  "monocle2_output", "root_state_3",
  "branch_region_characterization_FINAL",
  "neonate_branch_region_cell_assignments_FINAL.csv"
)

output_dir <- file.path(
  "monocle2_output", "root_state_3",
  "mechanotransduction_branch_ADULT_STYLE_FINAL"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 2. ALL 12 UCELL SIGNATURES
# ============================================================

signature_columns <- c(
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

signature_labels <- c(
  "GOBP_EXTRACELLULAR_STRUCTURE_ORGANIZATION_UCell" = "ECM Organization",
  "GOBP_FIBROBLAST_ACTIVATION_UCell" = "Fibroblast Activation",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION_UCell" = "EMT",
  "HALLMARK_INFLAMMATORY_RESPONSE_UCell" = "Inflammatory Response",
  "HALLMARK_TGF_BETA_SIGNALING_UCell" = "TGFβ Signaling",
  "Integrin_FAK_UCell" = "Integrin/FAK",
  "Myofibroblast_UCell" = "Myofibroblast",
  "REACTOME_TGF_BETA_RECEPTOR_SIGNALING_ACTIVATES_SMADS_UCell" = "TGFβ/SMAD Signaling",
  "RhoA_ROCK_UCell" = "RhoA/ROCK",
  "TGFb_Core_UCell" = "TGFβ Core",
  "TGFb_Inhibitory_UCell" = "TGFβ Inhibitory",
  "YAP_TEAD_UCell" = "YAP/TEAD"
)

# Six groups derived from the neonatal graph:
# four terminal arms, the central connector, and branch-point cells.
region_levels <- c(
  "Arm_END1",
  "Arm_END2",
  "Central_connector_BP1_BP2",
  "Arm_END3",
  "Arm_END4",
  "Branch_point"
)

region_labels <- c(
  "Arm_END1" = "END1 arm",
  "Arm_END2" = "END2 arm",
  "Central_connector_BP1_BP2" = "Central connector",
  "Arm_END3" = "END3 arm",
  "Arm_END4" = "END4 arm",
  "Branch_point" = "Branch point cells"
)

# Colours follow the adult branch-analysis aesthetic, with neonatal
# region names and the same stable region-to-colour mapping throughout.
region_colours <- c(
  "Arm_END1" = "#D96B5F",
  "Arm_END2" = "#D9A441",
  "Central_connector_BP1_BP2" = "#00B98B",
  "Arm_END3" = "#18A9D6",
  "Arm_END4" = "#C96BE5",
  "Branch_point" = "#777777"
)

# ============================================================
# 3. CHECK INPUTS AND LOAD DATA
# ============================================================

cat("\n============================================\n")
cat("LOADING NEONATAL BRANCH ANALYSIS INPUTS\n")
cat("============================================\n")

required_files <- c(seurat_file, cds_file, branch_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "Missing required input file(s):\n",
    paste(missing_files, collapse = "\n"),
    "\nRun from the fibroblast_trajectory working directory and ",
    "confirm Script 09B has completed."
  )
}

seurat_obj <- readRDS(seurat_file)
cds <- readRDS(cds_file)
branch_data <- readr::read_csv(branch_file, show_col_types = FALSE)

seurat_meta <- as.data.frame(seurat_obj@meta.data)
seurat_meta$cell <- rownames(seurat_meta)
cds_meta <- as.data.frame(Biobase::pData(cds))
cds_meta$cell <- rownames(cds_meta)

cat("Seurat cells:", ncol(seurat_obj), "\n")
cat("Monocle2 cells:", ncol(cds), "\n")
cat("Branch assignment rows:", nrow(branch_data), "\n")

required_branch_columns <- c(
  "cell", "graph_region", "final_annotations", "condition_analysis"
)
missing_branch_columns <- setdiff(required_branch_columns, colnames(branch_data))
if (length(missing_branch_columns) > 0) {
  stop(
    "Branch assignment file is missing required columns: ",
    paste(missing_branch_columns, collapse = ", ")
  )
}

if (!"final_annotations" %in% colnames(seurat_meta)) {
  stop("Seurat metadata must contain final_annotations.")
}

missing_signatures <- setdiff(signature_columns, colnames(seurat_meta))
if (length(missing_signatures) > 0) {
  stop(
    "Missing UCell metadata columns:\n",
    paste(missing_signatures, collapse = "\n")
  )
}

if (anyDuplicated(branch_data$cell)) {
  stop("Duplicate cell barcodes in branch assignment file.")
}
if (anyDuplicated(seurat_meta$cell)) {
  stop("Duplicate cell barcodes in Seurat metadata.")
}

unknown_regions <- setdiff(
  unique(as.character(branch_data$graph_region)),
  region_levels
)
if (length(unknown_regions) > 0) {
  stop(
    "Unexpected graph-region labels: ",
    paste(unknown_regions, collapse = ", "),
    "\nExpected: ", paste(region_levels, collapse = ", ")
  )
}

if (!"Pseudotime" %in% colnames(cds_meta)) {
  stop("Pseudotime column is missing from pData(cds).")
}
if (!"State" %in% colnames(cds_meta)) {
  stop("State column is missing from pData(cds).")
}

# ============================================================
# 4. MATCH CELL ASSIGNMENTS, SEURAT METADATA, AND CDS METADATA
# ============================================================

cat("\nMatching graph regions, UCell scores, and Monocle2 metadata...\n")

analysis_data <- branch_data %>%
  select(cell, graph_region, condition_analysis, final_annotations) %>%
  inner_join(
    seurat_meta %>%
      select(cell, all_of(signature_columns)),
    by = "cell"
  ) %>%
  inner_join(
    cds_meta %>%
      select(cell, Pseudotime, State),
    by = "cell"
  ) %>%
  mutate(
    graph_region = factor(as.character(graph_region), levels = region_levels),
    condition_analysis = factor(
      as.character(condition_analysis),
      levels = c("Control", "Injured")
    ),
    final_annotations = factor(
      as.character(final_annotations),
      levels = c("Fibroblast", "Fibroblast Progenitor", "ECM Fibroblast")
    ),
    State = factor(State)
  )

if (nrow(analysis_data) == 0) {
  stop("No cells matched across branch assignments, Seurat metadata, and CDS.")
}
if (anyDuplicated(analysis_data$cell)) {
  stop("Cell matching generated duplicate cells; inspect input barcodes.")
}

for (sig in signature_columns) {
  analysis_data[[sig]] <- as.numeric(analysis_data[[sig]])
  if (any(!is.finite(analysis_data[[sig]]))) {
    stop("Non-finite or missing UCell scores detected in ", sig)
  }
}

cat("Final matched cells:", nrow(analysis_data), "\n")
cat("\nCells by graph region:\n")
print(table(analysis_data$graph_region, useNA = "ifany"))
cat("\nCondition by graph region:\n")
print(table(analysis_data$graph_region, analysis_data$condition_analysis))
cat("\nfinal_annotations by graph region:\n")
print(table(analysis_data$graph_region, analysis_data$final_annotations))

# Save count tables.
write_csv(
  as.data.frame(table(analysis_data$graph_region)) %>%
    rename(graph_region = Var1, n_cells = Freq),
  file.path(output_dir, "01_cell_counts_by_graph_region_FINAL.csv")
)

write_csv(
  as.data.frame(table(
    analysis_data$graph_region,
    analysis_data$condition_analysis
  )) %>%
    rename(graph_region = Var1, condition = Var2, n_cells = Freq),
  file.path(output_dir, "02_condition_counts_by_graph_region_FINAL.csv")
)

write_csv(
  as.data.frame(table(
    analysis_data$graph_region,
    analysis_data$final_annotations
  )) %>%
    rename(graph_region = Var1, final_annotations = Var2, n_cells = Freq),
  file.path(output_dir, "03_annotation_counts_by_graph_region_FINAL.csv")
)

# ============================================================
# 5. LONG-FORMAT UCell DATA AND DESCRIPTIVE SUMMARIES
# ============================================================

cat("\nPreparing long-format UCell data...\n")

long_data <- do.call(
  rbind,
  lapply(signature_columns, function(sig) {
    data.frame(
      cell = analysis_data$cell,
      graph_region = analysis_data$graph_region,
      condition_analysis = analysis_data$condition_analysis,
      final_annotations = analysis_data$final_annotations,
      Pseudotime = analysis_data$Pseudotime,
      State = analysis_data$State,
      signature = sig,
      signature_label = unname(signature_labels[sig]),
      UCell_score = analysis_data[[sig]],
      stringsAsFactors = FALSE
    )
  })
)
rownames(long_data) <- NULL
long_data$graph_region <- factor(long_data$graph_region, levels = region_levels)
long_data$signature_label <- factor(
  long_data$signature_label,
  levels = unname(signature_labels)
)

region_summary <- long_data %>%
  group_by(signature, signature_label, graph_region) %>%
  summarise(
    n_cells = n(),
    mean_UCell = mean(UCell_score, na.rm = TRUE),
    median_UCell = median(UCell_score, na.rm = TRUE),
    sd_UCell = sd(UCell_score, na.rm = TRUE),
    .groups = "drop"
  )

celltype_summary <- long_data %>%
  group_by(signature, signature_label, final_annotations, graph_region) %>%
  summarise(
    n_cells = n(),
    mean_UCell = mean(UCell_score, na.rm = TRUE),
    median_UCell = median(UCell_score, na.rm = TRUE),
    sd_UCell = sd(UCell_score, na.rm = TRUE),
    .groups = "drop"
  )

condition_summary <- long_data %>%
  group_by(signature, signature_label, condition_analysis, graph_region) %>%
  summarise(
    n_cells = n(),
    mean_UCell = mean(UCell_score, na.rm = TRUE),
    median_UCell = median(UCell_score, na.rm = TRUE),
    sd_UCell = sd(UCell_score, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(region_summary, file.path(output_dir, "04_UCell_summary_by_graph_region_FINAL.csv"))
write_csv(celltype_summary, file.path(output_dir, "05_UCell_summary_by_annotation_and_region_FINAL.csv"))
write_csv(condition_summary, file.path(output_dir, "06_UCell_summary_by_condition_and_region_FINAL.csv"))

# ============================================================
# 6. ADULT-STYLE ACTIVITY DISTRIBUTIONS BY GRAPH REGION
# ============================================================

p_region <- ggplot(
  long_data,
  aes(x = graph_region, y = UCell_score, fill = graph_region)
) +
  geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.82) +
  geom_jitter(width = 0.14, size = 0.28, alpha = 0.12) +
  facet_wrap(~ signature_label, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = region_colours, labels = region_labels, drop = FALSE) +
  scale_x_discrete(labels = region_labels, drop = FALSE) +
  labs(
    title = "Mechanotransduction-associated activity across neonatal graph regions",
    x = NULL, y = "UCell score", fill = "Graph region"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    axis.text.x = element_text(angle = 38, hjust = 1, size = 8),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "07_activity_by_graph_region_FINAL.png"),
       p_region, width = 14, height = 13, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "07_activity_by_graph_region_FINAL.pdf"),
       p_region, width = 14, height = 13, bg = "white")

# ============================================================
# 7. ADULT-STYLE CELL-TYPE-STRATIFIED REGION ACTIVITY
# ============================================================

annotation_colours <- c(
  "Fibroblast" = "#C77CFF",
  "Fibroblast Progenitor" = "#00BFC4",
  "ECM Fibroblast" = "#7CAE00"
)

p_annotation <- ggplot(
  long_data,
  aes(x = graph_region, y = UCell_score, fill = graph_region)
) +
  geom_boxplot(outlier.shape = NA, width = 0.62, alpha = 0.82) +
  facet_grid(signature_label ~ final_annotations, scales = "free_y") +
  scale_fill_manual(values = region_colours, labels = region_labels, drop = FALSE) +
  scale_x_discrete(labels = region_labels, drop = FALSE) +
  labs(
    title = "Cell-type-stratified mechanotransduction activity across neonatal graph regions",
    x = NULL, y = "UCell score"
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    axis.text.x = element_text(angle = 42, hjust = 1, size = 6),
    strip.text.x = element_text(face = "bold", size = 8),
    strip.text.y = element_text(face = "bold", size = 8),
    legend.position = "none"
  )

ggsave(file.path(output_dir, "08_annotation_stratified_region_activity_FINAL.png"),
       p_annotation, width = 16, height = 19, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "08_annotation_stratified_region_activity_FINAL.pdf"),
       p_annotation, width = 16, height = 19, bg = "white")

# ============================================================
# 8. CONDITION-STRATIFIED REGION ACTIVITY
# ============================================================

p_condition <- ggplot(
  long_data,
  aes(x = graph_region, y = UCell_score, fill = condition_analysis)
) +
  geom_boxplot(outlier.shape = NA, width = 0.65,
               position = position_dodge(width = 0.78), alpha = 0.82) +
  facet_wrap(~ signature_label, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c("Control" = "#F8766D", "Injured" = "#00BFC4"),
                    drop = FALSE) +
  scale_x_discrete(labels = region_labels, drop = FALSE) +
  labs(
    title = "Condition-stratified mechanotransduction activity across neonatal graph regions",
    x = NULL, y = "UCell score", fill = "Condition"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    axis.text.x = element_text(angle = 38, hjust = 1, size = 7),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "09_condition_stratified_region_activity_FINAL.png"),
       p_condition, width = 14, height = 13, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "09_condition_stratified_region_activity_FINAL.pdf"),
       p_condition, width = 14, height = 13, bg = "white")

# ============================================================
# 9. EXISTING DDRTREE CELL COORDINATES AND PRINCIPAL GRAPH
# ============================================================

cat("\nExtracting existing DDRTree coordinates and graph...\n")

cell_matrix <- as.matrix(monocle::reducedDimS(cds))
if (nrow(cell_matrix) == 2) {
  cell_matrix <- t(cell_matrix)
} else if (ncol(cell_matrix) != 2) {
  stop("Could not identify two dimensions in reducedDimS(cds).")
}
if (is.null(rownames(cell_matrix))) {
  stop("Cell barcodes are missing from reducedDimS(cds).")
}

cell_coords <- as.data.frame(cell_matrix)
colnames(cell_coords) <- c("DDRTree_1", "DDRTree_2")
cell_coords$cell <- rownames(cell_coords)

graph <- cds@minSpanningTree
if (is.null(graph) || !igraph::is_igraph(graph)) {
  stop("The CDS does not contain a valid principal graph.")
}
graph_vertex_names <- igraph::V(graph)$name
vertex_matrix <- as.matrix(monocle::reducedDimK(cds))

if (!is.null(colnames(vertex_matrix)) &&
    all(graph_vertex_names %in% colnames(vertex_matrix))) {
  vertex_matrix <- t(vertex_matrix)
} else if (!is.null(rownames(vertex_matrix)) &&
           all(graph_vertex_names %in% rownames(vertex_matrix))) {
  vertex_matrix <- vertex_matrix
} else {
  stop("Could not match principal graph vertices to reducedDimK(cds).")
}

vertex_matrix <- vertex_matrix[graph_vertex_names, , drop = FALSE]
if (ncol(vertex_matrix) != 2) {
  stop("Expected two principal graph coordinate dimensions.")
}

vertex_coords <- as.data.frame(vertex_matrix)
colnames(vertex_coords) <- c("DDRTree_1", "DDRTree_2")
vertex_coords$vertex <- rownames(vertex_coords)

edge_matrix <- igraph::as_edgelist(graph, names = TRUE)
edge_data <- data.frame(
  from = edge_matrix[, 1],
  to = edge_matrix[, 2],
  stringsAsFactors = FALSE
) %>%
  left_join(
    vertex_coords %>% transmute(from = vertex, x = DDRTree_1, y = DDRTree_2),
    by = "from"
  ) %>%
  left_join(
    vertex_coords %>% transmute(to = vertex, xend = DDRTree_1, yend = DDRTree_2),
    by = "to"
  )

if (anyNA(edge_data[, c("x", "y", "xend", "yend")])) {
  stop("Could not match all principal graph edges to graph coordinates.")
}

branch_plot_data <- cell_coords %>%
  inner_join(
    analysis_data %>%
      select(cell, graph_region, all_of(signature_columns)),
    by = "cell"
  )

if (nrow(branch_plot_data) != nrow(analysis_data)) {
  warning("Some analysis cells did not match DDRTree coordinates.")
}

# Save graph coordinates/edges for reproducibility.
write_csv(vertex_coords, file.path(output_dir, "10_principal_graph_vertices_FINAL.csv"))
write_csv(edge_data, file.path(output_dir, "11_principal_graph_edges_FINAL.csv"))


# ============================================================
# 10. ADULT-STYLE BRANCH-SPECIFIC DDRTREE OVERLAYS
#    3600 x 3000 pixels at 300 DPI
# ============================================================

cat("\nGenerating six-panel branch-specific DDRTree activity maps...\n")

# Shared coordinate limits across all signatures.
# These include both cells and principal graph vertices.
x_limits <- range(
  c(cell_coords$DDRTree_1, vertex_coords$DDRTree_1),
  finite = TRUE
)

y_limits <- range(
  c(cell_coords$DDRTree_2, vertex_coords$DDRTree_2),
  finite = TRUE
)

for (sig in signature_columns) {

  short_name <- unname(signature_labels[sig])
  safe_name <- gsub("[^A-Za-z0-9]+", "_", short_name)

  cat("\nGenerating overlay:", short_name, "\n")

  overlay_data <- branch_plot_data[
    is.finite(branch_plot_data[[sig]]),
    ,
    drop = FALSE
  ]

  score_limits <- range(
    overlay_data[[sig]],
    na.rm = TRUE
  )

  if (length(score_limits) != 2 ||
      any(!is.finite(score_limits))) {
    warning("Skipping signature with invalid score range: ", short_name)
    next
  }

  p <- ggplot() +

    # All neonatal fibroblast cells shown in grey
    geom_point(
      data = cell_coords,
      aes(x = DDRTree_1, y = DDRTree_2),
      inherit.aes = FALSE,
      colour = "grey82",
      size = 0.55,
      alpha = 0.65
    ) +

    # Monocle2 principal graph
    geom_segment(
      data = edge_data,
      aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend
      ),
      inherit.aes = FALSE,
      colour = "grey35",
      linewidth = 0.65
    ) +

    # Principal graph vertices
    geom_point(
      data = vertex_coords,
      aes(x = DDRTree_1, y = DDRTree_2),
      inherit.aes = FALSE,
      shape = 21,
      size = 1.15,
      stroke = 0.35,
      colour = "grey35",
      fill = "white"
    ) +

    # Highlight cells assigned to the current graph region
    geom_point(
      data = overlay_data,
      aes(
        x = DDRTree_1,
        y = DDRTree_2,
        colour = .data[[sig]]
      ),
      size = 0.85,
      alpha = 0.95
    ) +

    # Six panels: two columns by three rows
    facet_wrap(
      ~ graph_region,
      ncol = 2,
      nrow = 3,
      drop = FALSE,
      labeller = labeller(
        graph_region = region_labels
      )
    ) +

    # Adult-style plasma gradient
    scale_colour_viridis_c(
      option = "plasma",
      limits = score_limits,
      oob = scales::squish,
      name = "UCell\nscore"
    ) +

    # Slightly wider horizontal display for the neonatal DDRTree.
    # All signatures retain identical coordinate limits.
    coord_fixed(
  ratio = 0.75,
  xlim = x_limits + c(-0.5, 0.5),
  ylim = y_limits + c(-0.5, 0.5),
  expand = FALSE
) +
    labs(
      title = paste(
        short_name,
        "activity across neonatal fibroblast graph regions"
      ),
      subtitle = paste(
        "Each panel highlights cells assigned to that region;",
        "all other cells are grey"
      ),
      x = "DDRTree component 1",
      y = "DDRTree component 2"
    ) +

    theme_classic(base_size = 11) +

    theme(
      plot.title = element_text(
        face = "bold",
        size = 13,
        hjust = 0
      ),
      plot.subtitle = element_text(
        size = 9,
        hjust = 0
      ),
      strip.background = element_rect(
        fill = "grey95",
        colour = "grey55",
        linewidth = 0.45
      ),
      strip.text = element_text(
        face = "bold",
        size = 10,
        colour = "grey15"
      ),
      axis.title = element_text(size = 10),
      axis.text = element_text(
        size = 9,
        colour = "grey15"
      ),
      legend.position = "right",
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 9),

      # Tighter spacing and reduced outer whitespace
      panel.spacing = grid::unit(0.5, "lines"),
      plot.margin = margin(2, 2, 2, 2)
    )

  # Save PNG: 3600 x 3000 pixels at 300 DPI
  ggsave(
    filename = file.path(
      output_dir,
      paste0(
        "12_Branch_overlay_",
        safe_name,
        "_FINAL.png"
      )
    ),
    plot = p,
    width = 12,
    height = 10,
    units = "in",
    dpi = 300,
    bg = "white"
  )

  # Save PDF at the same physical dimensions
  ggsave(
    filename = file.path(
      output_dir,
      paste0(
        "12_Branch_overlay_",
        safe_name,
        "_FINAL.pdf"
      )
    ),
    plot = p,
    width = 12,
    height = 10,
    units = "in",
    bg = "white"
  )
}

cat("\nAll neonatal branch-overlay figures saved.\n")
cat("Figure dimensions: 3600 x 3000 pixels at 300 DPI.\n")

# ============================================================
# 11. SAVE ANALYSIS DATA AND SUMMARY
# ============================================================

write_csv(analysis_data, file.path(output_dir, "13_neonate_branch_mechanotransduction_data_FINAL.csv"))
write_csv(long_data, file.path(output_dir, "14_neonate_branch_mechanotransduction_long_FINAL.csv"))

cat("\n============================================\n")
cat("NEONATAL BRANCH MECHANOTRANSDUCTION COMPLETE\n")
cat("============================================\n")
cat("Cells analysed:", nrow(analysis_data), "\n")
cat("Signatures:", length(signature_columns), "\n")
cat("\nGraph-region counts:\n")
print(table(analysis_data$graph_region, useNA = "ifany"))
cat("\nOutput directory:\n", output_dir, "\n")
cat("\nInterpretation notes:\n")
cat("- Graph regions are topology-based groups, not validated lineages.\n")
cat("- UCell summaries are descriptive cell-level summaries.\n")
cat("- Cell composition may contribute to region-level score differences.\n")
cat("- Branch-point group may be very small; inspect its cell count before interpretation.\n")
cat("- Pseudotime is inferred transcriptional ordering, not elapsed time.\n")
cat("- No replicate-aware inferential testing is performed.\n")
