# ============================================================
# 02_adult_monocle2_trajectory.R
#
# Adult tendon injury Monocle2 trajectory analysis
#
# R version: 4.5.0
# Monocle version: 2.38.0
# igraph version: 1.2.11
# ============================================================


# ============================================================
# 1. Load compatible package libraries
# ============================================================

# Prioritize legacy dplyr for Monocle2 compatibility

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

cat("dplyr:", as.character(packageVersion("dplyr")), "\n")
cat("igraph:", as.character(packageVersion("igraph")), "\n")
cat("monocle:", as.character(packageVersion("monocle")), "\n")

stopifnot(packageVersion("dplyr") == "1.0.10")
stopifnot(packageVersion("igraph") == "1.2.11")

# ============================================================
# 2. Define directories
# ============================================================

output_dir <- "monocle2_output"

plot_dir <- file.path(output_dir, "plots")

if (!dir.exists(plot_dir)) {
  dir.create(plot_dir, recursive = TRUE)
}


# ============================================================
# 3. Load initial Monocle2 CellDataSet
# ============================================================

adult_cds <- readRDS(
  file.path(output_dir, "adult_cds_initial.rds")
)

adult_cds

# ============================================================
# 4. Estimate size factors
# ============================================================

adult_cds <- estimateSizeFactors(adult_cds)

summary(sizeFactors(adult_cds))


# ============================================================
# 5. Estimate dispersions
# ============================================================

adult_cds <- estimateDispersions(adult_cds)

# Inspect dispersion estimates

disp_table <- dispersionTable(adult_cds)

head(disp_table)

summary(disp_table$dispersion)

# ============================================================
# 6. Save CellDataSet after preprocessing
# ============================================================

saveRDS(
  adult_cds,
  file = file.path(
    output_dir,
    "adult_cds_preprocessed.rds"
  )
)

# Save dispersion table

write.csv(
  disp_table,
  file = file.path(
    output_dir,
    "adult_dispersion_table.csv"
  ),
  row.names = FALSE
)

cat("\nPreprocessing completed successfully!\n")
