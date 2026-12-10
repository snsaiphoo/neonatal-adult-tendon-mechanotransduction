
# ============================================================
# 03_adult_ordering_genes.R
#
# Purpose:
# Select ordering genes for adult tendon Monocle2 trajectory
# analysis using gene expression and dispersion estimates.
#
# Input:
#   monocle2_output/adult_cds_preprocessed.rds
#   monocle2_output/adult_dispersion_table.csv
#
# Output:
#   To be added after inspecting gene selection results.
# ============================================================


# 1. Load required packages ----------------------------------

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


# 2. Define directories ---------------------------------------

output_dir <- "monocle2_output"

# 3. Load preprocessed Monocle2 object -------------------------

adult_cds <- readRDS(
  file.path(output_dir, "adult_cds_preprocessed.rds")
)

# 4. Load dispersion table ------------------------------------

disp_table <- read.csv(
  file.path(output_dir, "adult_dispersion_table.csv")
)

# 5. Inspect dispersion table ---------------------------------

cat("\nNumber of genes in dispersion table:",
    nrow(disp_table), "\n")

cat("\nDispersion table columns:\n")
print(colnames(disp_table))

cat("\nMean expression summary:\n")
print(summary(disp_table$mean_expression))

cat("\nEmpirical dispersion summary:\n")
print(summary(disp_table$dispersion_empirical))

cat("\nFitted dispersion summary:\n")
print(summary(disp_table$dispersion_fit))


# 6. Select candidate ordering genes ---------------------------

candidate_genes <- subset(
  disp_table,
  mean_expression >= 0.1 &
    dispersion_empirical >= dispersion_fit
)

cat("\nNumber of candidate ordering genes:",
    nrow(candidate_genes), "\n")

cat("\nFirst few candidate genes:\n")
print(head(candidate_genes))

# ============================================================
# STOP HERE:
# Inspect the number of candidate genes before applying
# the ordering filter.
# ============================================================

# 7. Inspect candidate ordering gene distribution -------------

cat("\nCandidate gene expression summary:\n")
print(summary(candidate_genes$mean_expression))

cat("\nCandidate gene empirical dispersion summary:\n")
print(summary(candidate_genes$dispersion_empirical))

cat("\nCandidate gene fitted dispersion summary:\n")
print(summary(candidate_genes$dispersion_fit))

# Top 20 genes by empirical dispersion
top_variable_genes <- candidate_genes[
  order(
    candidate_genes$dispersion_empirical,
    decreasing = TRUE
  ),
]

cat("\nTop 20 most variable candidate genes:\n")
print(head(top_variable_genes, 20))

# 8. Identify extreme dispersion genes ------------------------

# Inspect genes with empirical dispersion above 50
extreme_genes <- subset(
  candidate_genes,
  dispersion_empirical > 50
)

cat("\nNumber of genes with dispersion > 50:",
    nrow(extreme_genes), "\n")

cat("\nGenes with dispersion > 50:\n")

print(
  extreme_genes[
    order(
      extreme_genes$dispersion_empirical,
      decreasing = TRUE
    ),
  ]
)


# 9. Apply ordering gene filter -------------------------------

# Extract candidate gene IDs
ordering_genes <- candidate_genes$gene_id

# Apply ordering filter
adult_cds <- setOrderingFilter(
  adult_cds,
  ordering_genes
)

# Check ordering gene selection
cat("\nNumber of ordering genes selected:",
    length(ordering_genes), "\n")

cat("\nNumber of ordering genes in Monocle2:",
    sum(fData(adult_cds)$use_for_ordering), "\n")

# 10. Save ordering gene results ------------------------------

saveRDS(
  adult_cds,
  file = file.path(
    output_dir,
    "adult_cds_ordering_genes.rds"
  )
)

write.csv(
  candidate_genes,
  file = file.path(
    output_dir,
    "adult_ordering_genes.csv"
  ),
  row.names = FALSE
)

cat("\nOrdering gene selection completed successfully!\n")
