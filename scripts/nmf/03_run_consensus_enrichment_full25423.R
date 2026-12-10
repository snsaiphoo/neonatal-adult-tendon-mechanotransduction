#!/usr/bin/env Rscript

# ============================================================
# MSigDB enrichment for NMF consensus modules
# Dataset: all_12
# Significance filter: RAW p-value < 0.05
# ============================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
  library(pbapply)
  library(reshape2)
})

# ============================================================
# 1. Project configuration
# ============================================================

project_dir <- "/scratch/ssaiphoo/nmf_full"

consensus_dir <- file.path(
  project_dir,
  "results",
  "all_12",
  "consensus"
)

output_dir <- file.path(consensus_dir, "enrichment_full25423")

modules_file <- file.path(
  consensus_dir,
  "consensus_modules.rds"
)

# The all_12 consensus uses these 12 replicate-specific NMF gene lists.
# adult_neo_full is intentionally excluded because it is a separate analysis.
#gene_universe_files <- c(
#  file.path(project_dir, "results/adult_control/ac1/variable_genes.csv"),
#  file.path(project_dir, "results/adult_control/ac2/variable_genes.csv"),
#  file.path(project_dir, "results/adult_control/ac3/variable_genes.csv"),
#  file.path(project_dir, "results/adult_injured/ai1/variable_genes.csv"),
#  file.path(project_dir, "results/adult_injured/ai2/variable_genes.csv"),
#  file.path(project_dir, "results/adult_injured/ai3/variable_genes.csv"),
#  file.path(project_dir, "results/neonate_control/nc1/variable_genes.csv"),
#  file.path(project_dir, "results/neonate_control/nc2/variable_genes.csv"),
#  file.path(project_dir, "results/neonate_control/nc3/variable_genes.csv"),
#  file.path(project_dir, "results/neonate_injured/ni1/variable_genes.csv"),
#  file.path(project_dir, "results/neonate_injured/ni2/variable_genes.csv"),
#  file.path(project_dir, "results/neonate_injured/ni3/variable_genes.csv")
#)

raw_pvalue_cutoff <- 0.05

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("========================================\n")
cat("MSigDB Consensus Module Enrichment\n")
cat("Dataset: all_12\n")
cat("Raw p-value cutoff:", raw_pvalue_cutoff, "\n")
cat("========================================\n\n")

# ============================================================
# 2. Check input files
# ============================================================

if (!file.exists(modules_file)) {
  stop("Consensus modules file not found: ", modules_file)
}

# ============================================================
# 3. Load consensus modules
# ============================================================

modules <- readRDS(modules_file)

if (!is.list(modules) || length(modules) == 0) {
  stop("The consensus modules RDS is not a non-empty list.")
}

modules <- lapply(modules, unique)
modules <- lapply(modules, as.character)

if (is.null(names(modules)) || any(is.na(names(modules)) | names(modules) == "")) {
  names(modules) <- paste0("Module_", seq_along(modules))
}

cat("Consensus modules loaded:", length(modules), "\n")

# ============================================================
# 4. Load pooled NMF gene universe from all 12 replicates
# 4. Load full measured gene universe (25,423 genes)
# ============================================================

full_universe_file <- file.path(
  consensus_dir,
  "full_gene_universe_25423.csv"
)

if (!file.exists(full_universe_file)) {
  stop("Full gene universe file not found: ", full_universe_file)
}

gene_df <- read.csv(
  full_universe_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"gene" %in% colnames(gene_df)) {
  stop("Expected a 'gene' column in the full gene universe file.")
}

universe_genes <- trimws(as.character(gene_df$gene))

universe_genes <- sort(unique(
  universe_genes[!is.na(universe_genes) & universe_genes != ""]
))

if (length(universe_genes) != 25423) {
  stop(
    "Expected 25,423 unique background genes, found: ",
    length(universe_genes)
  )
}

cat("Full measured gene universe:", length(universe_genes), "\n")

# Validate consensus module genes against the full background
all_module_genes <- unique(unlist(modules, use.names = FALSE))

module_genes_missing_from_universe <- setdiff(
  all_module_genes,
  universe_genes
)

cat("Unique genes across consensus modules:",
    length(all_module_genes), "\n")

cat("Module genes missing from background:",
    length(module_genes_missing_from_universe), "\n")

if (length(module_genes_missing_from_universe) > 0) {
  stop(
    "Some consensus module genes are absent from the full background."
  )
}

n.genes.total <- length(universe_genes)

cat("Full gene background established.\n\n")

# ============================================================
# 5. Retrieve native mouse MSigDB gene sets
# ============================================================

cat("Retrieving mouse MSigDB gene sets...\n")

# Confirm the installed MSigDB release and use native mouse collections.
msigdb_version <- unique(msigdbr_collections(db_species = "MM")$db_version)
cat("Mouse MSigDB database version:", paste(msigdb_version, collapse = ", "), "\n")

msig_h <- msigdbr(
  db_species = "MM",
  species = "Mus musculus",
  collection = "MH"
)

msig_reactome <- msigdbr(
  db_species = "MM",
  species = "Mus musculus",
  collection = "M2",
  subcollection = "CP:REACTOME"
)

msig_go_bp <- msigdbr(
  db_species = "MM",
  species = "Mus musculus",
  collection = "M5",
  subcollection = "GO:BP"
)

msig_go_cc <- msigdbr(
  db_species = "MM",
  species = "Mus musculus",
  collection = "M5",
  subcollection = "GO:CC"
)

msig_go_mf <- msigdbr(
  db_species = "MM",
  species = "Mus musculus",
  collection = "M5",
  subcollection = "GO:MF"
)

make_geneset_list <- function(msig_data, universe) {

  required_columns <- c("gs_name", "gene_symbol")

  if (!all(required_columns %in% colnames(msig_data))) {
    stop(
      "MSigDB result is missing expected columns: ",
      paste(setdiff(required_columns, colnames(msig_data)),
            collapse = ", ")
    )
  }

  genesets <- split(
    as.character(msig_data$gene_symbol),
    as.character(msig_data$gs_name)
  )

  genesets <- lapply(
    genesets,
    function(x) unique(intersect(x, universe))
  )

  # Remove gene sets with fewer than 2 genes in the background
  genesets <- genesets[lengths(genesets) >= 2]

  return(genesets)
}

hallmark_genesets <- make_geneset_list(msig_h, universe_genes)
reactome_genesets <- make_geneset_list(msig_reactome, universe_genes)
go_bp_genesets <- make_geneset_list(msig_go_bp, universe_genes)
go_cc_genesets <- make_geneset_list(msig_go_cc, universe_genes)
go_mf_genesets <- make_geneset_list(msig_go_mf, universe_genes)

cat("Hallmark gene sets:", length(hallmark_genesets), "\n")
cat("Reactome gene sets:", length(reactome_genesets), "\n")
cat("GO Biological Process gene sets:", length(go_bp_genesets), "\n")
cat("GO Cellular Component gene sets:", length(go_cc_genesets), "\n")
cat("GO Molecular Function gene sets:", length(go_mf_genesets), "\n\n")

# ============================================================
# 6. Enrichment helper functions
# ============================================================

jaccard <- function(set1, set2) {

  overlap <- length(intersect(set1, set2))
  unionset <- length(unique(c(set1, set2)))

  if (unionset == 0) {
    return(0)
  }

  return(overlap / unionset)
}

calculate_hypergeometric <- function(module, geneset, n.genes.total) {

  overlap <- length(intersect(module, geneset))

  if (overlap == 0) {
    return(1)
  }

  phyper(
    q = overlap - 1,
    m = length(geneset),
    n = n.genes.total - length(geneset),
    k = length(module),
    lower.tail = FALSE
  )
}

get.enrichment <- function(modules, geneset, n.genes.total) {

  results <- lapply(names(modules), function(module_name) {

    module_genes <- modules[[module_name]]

    pathway_results <- lapply(names(geneset), function(pathway_name) {

      pathway_genes <- geneset[[pathway_name]]

      overlap_genes <- intersect(module_genes, pathway_genes)

      data.frame(
        PathwayTerm = pathway_name,
        Module = module_name,
        p.value = calculate_hypergeometric(
          module_genes,
          pathway_genes,
          n.genes.total
        ),
        Jaccard = jaccard(module_genes, pathway_genes),
        N.Overlap = length(overlap_genes),
        Genes = paste(overlap_genes, collapse = ", "),
        Module.Size = length(module_genes),
        stringsAsFactors = FALSE
      )
    })

    bind_rows(pathway_results)
  })

  bind_rows(results)
}

# ============================================================
# 7. Run enrichment
# ============================================================

run_and_save_enrichment <- function(modules, genesets, label, output_dir) {

  cat("----------------------------------------\n")
  cat("Running", label, "enrichment\n")
  cat("Gene sets:", length(genesets), "\n")

  enrichment_results <- get.enrichment(
    modules = modules,
    geneset = genesets,
    n.genes.total = n.genes.total
  )
  
  # Calculate BH-adjusted p-values separately for each module
  enrichment_results <- enrichment_results %>%
    group_by(Module) %>%
    mutate(p.adjust = stats::p.adjust(p.value, method = "BH")) %>%
    ungroup()
  
  # Filter using RAW p-value < 0.05
  # Retain adjusted p-values as an additional output column
  significant_results <- enrichment_results %>%
    filter(!is.na(p.value), p.value < raw_pvalue_cutoff) %>%
    arrange(Module, p.value)

  output_file <- file.path(
    output_dir,
    paste0(label, "_significant_p05.csv")
  )

  write.csv(
    significant_results,
    output_file,
    row.names = FALSE
  )

  cat("Significant pathway-module results:",
      nrow(significant_results), "\n")
  cat("Saved:", output_file, "\n\n")

  return(invisible(significant_results))
}

# ============================================================
# 8. Run all five mouse MSigDB collections
# ============================================================

hallmark_results <- run_and_save_enrichment(
  modules,
  hallmark_genesets,
  "Hallmark",
  output_dir
)

reactome_results <- run_and_save_enrichment(
  modules,
  reactome_genesets,
  "Reactome",
  output_dir
)

go_bp_results <- run_and_save_enrichment(
  modules,
  go_bp_genesets,
  "GO_BP",
  output_dir
)

go_cc_results <- run_and_save_enrichment(
  modules,
  go_cc_genesets,
  "GO_CC",
  output_dir
)

go_mf_results <- run_and_save_enrichment(
  modules,
  go_mf_genesets,
  "GO_MF",
  output_dir
)

# ============================================================
# 9. Completion summary
# ============================================================

cat("========================================\n")
cat("Enrichment analysis completed\n")
cat("Dataset: all_12\n")
cat("Consensus modules tested:", length(modules), "\n")
cat("Background genes:", n.genes.total, "\n")
cat("Raw p-value cutoff:", raw_pvalue_cutoff, "\n")
cat("Hallmark significant results:", nrow(hallmark_results), "\n")
cat("Reactome significant results:", nrow(reactome_results), "\n")
cat("GO BP significant results:", nrow(go_bp_results), "\n")
cat("GO CC significant results:", nrow(go_cc_results), "\n")
cat("GO MF significant results:", nrow(go_mf_results), "\n")
cat("Output directory:", output_dir, "\n")
cat("========================================\n")
