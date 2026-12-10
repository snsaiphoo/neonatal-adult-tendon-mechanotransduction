
# ============================================================
# 08_adult_fibroblast_state_markers.R
#
# Identify genes differentially expressed across Monocle2
# states in the focused adult fibroblast trajectory.
#
# Dataset:
#   Control vs Injured (7 dpi)
#
# Cell populations:
#   Resident Fibroblast
#   Activated Fibroblast
#   ECM Fibroblast
#   Fibroblast Progenitor
# ============================================================


# 1. Load packages --------------------------------------------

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


# 2. Define directories ---------------------------------------

output_dir <- "monocle2_output/fibroblast_focus"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# 3. Load preliminary trajectory -----------------------------

adult_fibro_cds <- readRDS(
  file.path(
    output_dir,
    "adult_fibro_cds_preliminary_states.rds"
  )
)


# 4. Check metadata -------------------------------------------

cat("\nNumber of cells:", ncol(adult_fibro_cds), "\n")

cat("\nCells per state:\n")
print(table(pData(adult_fibro_cds)$State))

cat("\nAnnotations per state:\n")
print(table(
  pData(adult_fibro_cds)$State,
  pData(adult_fibro_cds)$final_annotations
))

cat("\nConditions per state:\n")
print(table(
  pData(adult_fibro_cds)$State,
  pData(adult_fibro_cds)$condition
))


# 5. Ensure State is categorical ------------------------------

pData(adult_fibro_cds)$State <- factor(
  pData(adult_fibro_cds)$State
)


# 6. Differential expression across states --------------------

cat("\nRunning differentialGeneTest across states...\n")

state_markers <- differentialGeneTest(
  adult_fibro_cds,
  fullModelFormulaStr = "~State",
  cores = 4
)

state_markers <- state_markers %>%
  arrange(qval)

# Save complete results
write.csv(
  state_markers,
  file.path(output_dir, "state_differential_expression.csv"),
  row.names = TRUE
)


# 7. Extract significant genes --------------------------------

significant_state_genes <- subset(
  state_markers,
  qval < 0.05
)

cat("\nNumber of significant genes:", 
    nrow(significant_state_genes), "\n")

write.csv(
  significant_state_genes,
  file.path(output_dir, "significant_state_genes.csv"),
  row.names = TRUE
)


# 8. Display top results --------------------------------------

cat("\nTop 30 genes varying across states:\n")

print(
  head(
    significant_state_genes[
      order(significant_state_genes$qval),
    ],
    30
  )
)


cat("\nState marker analysis complete.\n")
