#!/usr/bin/env Rscript
# Neonatal fibroblast branch-specific score overlays.
# Uses the existing State 3-rooted Monocle2 CDS and finalized Script 09B
# cell-to-region assignments. Does not rerun DDRTree or recalculate regions.
# Graph regions are topology-based descriptive groups, not validated lineages.
# Scores are descriptive cell-level summaries; no replicate-aware inference.

.libPaths(c("~/R/monocle2_igraph", "~/R/x86_64-pc-linux-gnu-library/4.5", .libPaths()))
suppressPackageStartupMessages({
  library(monocle); library(igraph); library(dplyr)
  library(ggplot2); library(readr); library(scales)
})

# Run from: /home/ssaiphoo/scratch/monocle_v1/neo_final/fibroblast_trajectory
cds_file <- file.path("monocle2_output", "root_comparison", "root_state_3",
                      "fibroblast_cds_root_state_3.rds")
branch_file <- file.path("monocle2_output", "root_state_3",
                         "branch_region_characterization_FINAL",
                         "neonate_branch_region_cell_assignments_FINAL.csv")
output_dir <- file.path("monocle2_output","root_state_3","NMF_module_branch_overlays_FINAL")
 dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
full_output_dir <- file.path(output_dir, "FULL_TRAJECTORY_OVERLAYS")
dir.create(full_output_dir, recursive=TRUE, showWarnings=FALSE)

SCORE_COLUMNS <- c(
  'Module_Q_UCell',
  'Module_E_UCell',
  'Module_D_UCell',
  'Module_G_UCell',
  'Module_W_UCell',
  'Module_M_UCell',
  'Module_B_UCell',
  'Module_Z_UCell',
  'Module_X_UCell',
  'Module_C_UCell',
  'Module_F_UCell',
  'Module_L_UCell'
)
SCORE_LABELS <- c(
  'Module_Q_UCell' = 'NMF Module Q',
  'Module_E_UCell' = 'NMF Module E',
  'Module_D_UCell' = 'NMF Module D',
  'Module_G_UCell' = 'NMF Module G',
  'Module_W_UCell' = 'NMF Module W',
  'Module_M_UCell' = 'NMF Module M',
  'Module_B_UCell' = 'NMF Module B',
  'Module_Z_UCell' = 'NMF Module Z',
  'Module_X_UCell' = 'NMF Module X',
  'Module_C_UCell' = 'NMF Module C',
  'Module_F_UCell' = 'NMF Module F',
  'Module_L_UCell' = 'NMF Module L'
)

# Six regions: four terminal arms, central connector, and cells
# assigned to the two degree-3 branch vertices (Y_28 and Y_125).
region_levels <- c("Arm_END1", "Arm_END2", "Central_connector_BP1_BP2",
                   "Arm_END3", "Arm_END4", "Branch_point")
region_labels <- c("Arm_END1"="END1 arm", "Arm_END2"="END2 arm",
                   "Central_connector_BP1_BP2"="Central connector",
                   "Arm_END3"="END3 arm", "Arm_END4"="END4 arm",
                   "Branch_point"="Branch point")

required_files <- c(cds_file, branch_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) stop("Missing input file(s):\n", paste(missing_files, collapse="\n"),
                                "\nCheck paths and run from fibroblast_trajectory.")
cds <- readRDS(cds_file)
dat <- read_csv(branch_file, show_col_types=FALSE)
required <- c("cell", "DDRTree1", "DDRTree2", "graph_region", "vertex", SCORE_COLUMNS)
missing <- setdiff(required, names(dat))
if (length(missing)) stop("Missing CSV columns: ", paste(missing, collapse=", "))
if (anyDuplicated(dat$cell)) stop("Duplicate cell IDs in branch assignment CSV.")
# Recreate the branch-point category from the finalized nearest-vertex
# assignments. The two inspected degree-3 branch vertices are Y_28 and Y_125.
# This does not change the DDRTree, root, or nearest-vertex assignments.
if (!all(c("Y_28", "Y_125") %in% unique(as.character(dat$vertex)))) {
  warning("One or both branch vertices are absent from cell assignments; ",
          "the Branch point facet may be empty.")
}
dat <- dat %>%
  mutate(
    graph_region = if_else(vertex %in% c("Y_28", "Y_125"),
                           "Branch_point", as.character(graph_region)),
    graph_region = factor(graph_region, levels=region_levels),
    DDRTree1=as.numeric(DDRTree1), DDRTree2=as.numeric(DDRTree2)
  )
if (anyNA(dat$graph_region)) {
  stop("Some cells have graph_region values outside the six expected regions.")
}
if (any(!is.finite(dat$DDRTree1)) || any(!is.finite(dat$DDRTree2)))
  stop("Non-finite DDRTree coordinates in assignment CSV.")
for (s in SCORE_COLUMNS) {
  dat[[s]] <- as.numeric(dat[[s]])
  if (any(!is.finite(dat[[s]]))) stop("Missing/non-finite scores in ", s)
}
cat("Cells:", nrow(dat), " | unique cells:", n_distinct(dat$cell), "\n")
cat("Graph-region counts:\n"); print(dat %>% count(graph_region, .drop=FALSE))

# Extract the original Monocle2 principal graph; no trajectory is recomputed.
g <- cds@minSpanningTree
if (is.null(g) || !igraph::is_igraph(g)) stop("CDS has no valid principal graph.")
vnames <- igraph::V(g)$name
vm <- as.matrix(monocle::reducedDimK(cds))
if (!is.null(colnames(vm)) && all(vnames %in% colnames(vm))) {
  vm <- t(vm)
} else if (is.null(rownames(vm)) || !all(vnames %in% rownames(vm))) {
  stop("Cannot match principal graph vertices to reducedDimK(cds).")
}
vm <- vm[vnames,,drop=FALSE]
if (ncol(vm)!=2) stop("Expected two principal graph coordinate dimensions.")
vertices <- as.data.frame(vm); names(vertices) <- c("DDRTree1","DDRTree2")
vertices$vertex <- rownames(vertices)
em <- igraph::as_edgelist(g, names=TRUE)
edges <- data.frame(from=em[,1], to=em[,2]) %>%
  left_join(vertices %>% transmute(from=vertex, x=DDRTree1, y=DDRTree2), by="from") %>%
  left_join(vertices %>% transmute(to=vertex, xend=DDRTree1, yend=DDRTree2), by="to")
if (anyNA(edges[,c("x","y","xend","yend")])) stop("Could not map graph edges to vertex coordinates.")
write_csv(vertices, file.path(output_dir,"principal_graph_vertices.csv"))
write_csv(edges, file.path(output_dir,"principal_graph_edges.csv"))
# Complete trajectory backdrop: all 8,120 assigned cells are drawn in grey
# in every facet; only cells belonging to that facet are score-coloured.
cells <- dat %>% select(cell, DDRTree1, DDRTree2)
xlim <- range(c(cells$DDRTree1,vertices$DDRTree1), finite=TRUE)
ylim <- range(c(cells$DDRTree2,vertices$DDRTree2), finite=TRUE)

# Descriptive summaries by graph region.
long <- do.call(rbind, lapply(SCORE_COLUMNS, function(s) data.frame(
  cell=dat$cell, graph_region=dat$graph_region, score=s,
  score_label=unname(SCORE_LABELS[s]), activity_score=dat[[s]],
  stringsAsFactors=FALSE)))
rownames(long) <- NULL
summary <- long %>% group_by(score,score_label,graph_region) %>% summarise(
  n_cells=n(), mean_score=mean(activity_score), median_score=median(activity_score),
  sd_score=sd(activity_score), .groups="drop")
write_csv(summary,file.path(output_dir,"score_summary_by_graph_region.csv"))

# Generate two complementary views for every score:
# (1) full trajectory: every cell is coloured by its score;
# (2) branch overlays: six facets, with only cells assigned to each region
#     coloured and all remaining cells shown in grey.
for (s in SCORE_COLUMNS) {
  label <- unname(SCORE_LABELS[s])
  safe <- gsub("[^A-Za-z0-9]+","_",label)
  lim <- range(dat[[s]],na.rm=TRUE)

  # FULL TRAJECTORY OVERLAY: match the adult full-DDRTree plotting geometry.
  # Do not use coord_fixed() or hard-coded coordinate limits here: allowing
  # ggplot to size the panel naturally removes the unused white space.
  vertex_degree <- igraph::degree(g)
  branch_vertex_names <- names(vertex_degree[vertex_degree > 2])
  branch_points <- vertices %>%
    filter(vertex %in% branch_vertex_names) %>%
    arrange(vertex) %>%
    mutate(branch_label = as.character(row_number()))

  p_full <- ggplot() +
    geom_point(
      data=dat,
      aes(x=DDRTree1,y=DDRTree2,colour=.data[[s]]),
      size=1.2,
      alpha=0.95,
      inherit.aes=FALSE
    ) +
    geom_segment(
      data=edges,
      aes(x=x,y=y,xend=xend,yend=yend),
      colour="black",
      linewidth=0.65,
      lineend="round"
    ) +
    geom_point(
      data=branch_points,
      aes(x=DDRTree1,y=DDRTree2),
      shape=21,size=5.2,stroke=0.5,
      fill="black",colour="black"
    ) +
    geom_text(
      data=branch_points,
      aes(x=DDRTree1,y=DDRTree2,label=branch_label),
      colour="white",size=3.2,fontface="bold"
    ) +
    scale_colour_viridis_c(
      option="plasma",
      limits=lim,
      oob=scales::squish,
      name=paste(gsub("NMF ", "", label), "\nUCell score")
    ) +
    labs(
      title=paste(label,"activity across the neonatal fibroblast trajectory"),
      subtitle="State 3-rooted Monocle2 DDRTree",
      x="DDRTree component 1",
      y="DDRTree component 2"
    ) +
    theme_classic(base_size=13) +
    theme(
      plot.title=element_text(hjust=0.5,face="bold",size=15),
      plot.subtitle=element_text(hjust=0.5,size=13),
      legend.title=element_text(face="bold",size=11),
      legend.text=element_text(size=10),
      axis.title=element_text(size=12),
      axis.text=element_text(size=10),
      legend.position="right"
    )

  ggsave(
    file.path(full_output_dir,paste0("Full_trajectory_overlay_",safe,".png")),
    p_full,width=10,height=8,units="in",dpi=300,bg="white"
  )
  ggsave(
    file.path(full_output_dir,paste0("Full_trajectory_overlay_",safe,".pdf")),
    p_full,width=10,height=8,units="in",bg="white"
  )

  # BRANCH OVERLAY: one panel per graph region. The grey cell layer has no
  # facet variable and is repeated in every panel; the coloured layer contains
  # graph_region and therefore displays only that panel's assigned cells.
  p_branch <- ggplot() +
    geom_point(data=cells,aes(DDRTree1,DDRTree2),
               colour="grey82",size=.55,alpha=.65) +
    geom_segment(data=edges,aes(x=x,y=y,xend=xend,yend=yend),
                 colour="grey35",linewidth=.65) +
    geom_point(data=vertices,aes(DDRTree1,DDRTree2),shape=21,size=1.15,
               stroke=.35,colour="grey35",fill="white") +
    geom_point(data=dat,aes(x=DDRTree1,y=DDRTree2,colour=.data[[s]]),
               size=.85,alpha=.95,inherit.aes=FALSE) +
    facet_wrap(~graph_region,ncol=2,nrow=3,drop=FALSE,
               labeller=labeller(graph_region=region_labels)) +
    scale_colour_viridis_c(option="plasma",limits=lim,oob=scales::squish,
                           name="Activity\\nscore") +
    coord_fixed(ratio=.75,xlim=xlim+c(-.5,.5),ylim=ylim+c(-.5,.5),expand=FALSE) +
    labs(title=paste(label,"activity across neonatal fibroblast graph regions"),
         subtitle="Each panel highlights cells assigned to that region; all other cells are grey",
         x="DDRTree component 1",y="DDRTree component 2") +
    theme_classic(base_size=11) +
    theme(plot.title=element_text(face="bold",size=13,hjust=0),
          plot.subtitle=element_text(size=9,hjust=0),
          strip.background=element_rect(fill="grey95",colour="grey55",linewidth=.45),
          strip.text=element_text(face="bold",size=10,colour="grey15"),
          axis.title=element_text(size=10),axis.text=element_text(size=9,colour="grey15"),
          legend.position="right",legend.title=element_text(size=9),
          legend.text=element_text(size=9),panel.spacing=grid::unit(.5,"lines"),
          plot.margin=margin(2,2,2,2))

  ggsave(file.path(output_dir,paste0("Branch_overlay_",safe,".png")),p_branch,
         width=12,height=10,units="in",dpi=300,bg="white")
  ggsave(file.path(output_dir,paste0("Branch_overlay_",safe,".pdf")),p_branch,
         width=12,height=10,units="in",bg="white")
}
write_csv(dat,file.path(output_dir,"branch_overlay_input_data.csv"))
write_csv(long,file.path(output_dir,"branch_overlay_long_data.csv"))
cat("\nOverlay generation complete. Scores:",length(SCORE_COLUMNS),
    "\nOutput directory:",output_dir,"\n")
cat("Interpretation: graph regions are topological groups; score summaries are descriptive;")
cat(" cell composition may contribute to regional differences; no replicate-aware tests were run.\n")
