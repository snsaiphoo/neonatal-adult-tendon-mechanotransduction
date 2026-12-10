.libPaths(c(
  "~/R/monocle2_igraph",
  "~/R/x86_64-pc-linux-gnu-library/4.5",
  .libPaths()
))

library(monocle)
library(Biobase)

cds <- readRDS(
  "monocle2_output/root_comparison/root_state_3/fibroblast_cds_root_state_3.rds"
)

meta <- pData(cds)

cat("\nMETADATA COLUMNS:\n")
print(colnames(meta))

cat("\nPOSSIBLE SAMPLE / REPLICATE COLUMNS:\n")

candidate_cols <- grep(
  "sample|orig.ident|replicate|batch|donor",
  colnames(meta),
  ignore.case = TRUE,
  value = TRUE
)

print(candidate_cols)

for (col in candidate_cols) {
  cat("\n", col, "\n")
  print(table(meta[[col]], useNA = "ifany"))
}

meta <- pData(cds)

cat("\nDATASET:\n")
print(table(meta$dataset, useNA = "ifany"))

cat("\nPLOT LABEL:\n")
print(table(meta$plot_label, useNA = "ifany"))

cat("\nORIG.IDENT BY CONDITION:\n")
print(table(meta$orig.ident, meta$condition, useNA = "ifany"))
