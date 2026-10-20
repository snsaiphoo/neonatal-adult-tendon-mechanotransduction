# 1. Calculate QC metrics and visualize

plot_qc <- function(seurat_obj) {
  
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj,pattern = "^mt-")
  print(VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),ncol = 3))
  return(seurat_obj)
  
}
 
# 2. Filter low-quality cells

filter_qc <- function(seurat_obj,
                      min_features,
                      max_features,
                      max_percent_mt) {
  
  seurat_obj <- subset(
    seurat_obj,
    subset =
      nFeature_RNA > min_features &
      nFeature_RNA < max_features &
      percent.mt < max_percent_mt
  )
  
  return(seurat_obj)
}

# 3. Plot QC relationships after filtering

plot_qc_scatter <- function(seurat_obj) {
  
  plot1 <- FeatureScatter(
    seurat_obj,
    feature1 = "nCount_RNA",
    feature2 = "percent.mt"
  )
  
  plot2 <- FeatureScatter(
    seurat_obj,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA"
  )
  
  print(plot1 + plot2)
}

# 4. Normalize, identify variable features, scale, and PCA

preprocess_pca <- function(seurat_obj,
                           nfeatures = 2000) {
  
  seurat_obj <- NormalizeData(seurat_obj)
  
  seurat_obj <- FindVariableFeatures(
    seurat_obj,
    selection.method = "vst",
    nfeatures = nfeatures
  )
  
  seurat_obj <- ScaleData(
    seurat_obj,
    features = VariableFeatures(seurat_obj)
  )
  
  seurat_obj <- RunPCA(
    seurat_obj,
    features = VariableFeatures(seurat_obj)
  )
  
  print(
    VizDimLoadings(
      seurat_obj,
      dims = 1:2,
      reduction = "pca"
    )
  )
  
  print(
    DimPlot(
      seurat_obj,
      reduction = "pca"
    ) + NoLegend()
  )
  
  return(seurat_obj)
}

# 5. Elbow plot

plot_elbow <- function(seurat_obj,
                       ndims = 50) {
  
  print(
    ElbowPlot(
      seurat_obj,
      ndims = ndims
    )
  )
}


# 6. DoubletFinder pK sweep

find_best_pk <- function(seurat_obj,
                         pcs) {
  
  sweep_res <- paramSweep(
    seurat_obj,
    PCs = pcs
  )
  
  sweep_stats <- summarizeSweep(
    sweep_res
  )
  
  bcmvn <- find.pK(
    sweep_stats
  )
  
  print(
    ggplot(
      bcmvn,
      aes(
        x = as.numeric(as.character(pK)),
        y = BCmetric
      )
    ) +
      geom_point() +
      geom_line() +
      labs(
        x = "pK",
        y = "BCmetric",
        title = "DoubletFinder pK Sweep"
      )
  )
  
  return(bcmvn)
}


# 7. Run DoubletFinder

# ============================================================
# DoubletFinder
# ============================================================

run_doubletfinder <- function(
    seurat_obj,
    pcs,
    multiplet_rate,
    pK = NULL
) {
  
  # ----------------------------------------------------------
  # 1. Identify optimal pK
  # ----------------------------------------------------------
  
  if (is.null(pK)) {
    
    sweep_res <- paramSweep(
      seurat_obj,
      PCs = pcs,
      sct = FALSE
    )
    
    sweep_stats <- summarizeSweep(
      sweep_res,
      GT = FALSE
    )
    
    bcmvn <- find.pK(sweep_stats)
    
    optimal_pK <- bcmvn$pK[
      which.max(bcmvn$BCmetric)
    ]
    
    pK <- as.numeric(as.character(optimal_pK))
    
    cat("Optimal pK:", pK, "\n")
  }
  
  
  # ----------------------------------------------------------
  # 2. Estimate homotypic doublets
  # ----------------------------------------------------------
  
  annotations <- seurat_obj$seurat_clusters
  
  homotypic_prop <- modelHomotypic(
    annotations
  )
  
  
  # ----------------------------------------------------------
  # 3. Calculate expected number of doublets
  # ----------------------------------------------------------
  
  n_cells <- ncol(seurat_obj)
  
  nExp <- round(
    multiplet_rate * n_cells
  )
  
  # Adjust for homotypic doublets
  nExp_adj <- round(
    nExp * (1 - homotypic_prop)
  )
  
  
  # ----------------------------------------------------------
  # 4. Print information
  # ----------------------------------------------------------
  
  cat("Number of cells:", n_cells, "\n")
  cat("Multiplet rate:", multiplet_rate, "\n")
  cat("Expected doublets:", nExp, "\n")
  cat("Homotypic proportion:", homotypic_prop, "\n")
  cat("Adjusted expected doublets:", nExp_adj, "\n")
  cat("pK:", pK, "\n")
  
  
  # ----------------------------------------------------------
  # 5. Run DoubletFinder
  # ----------------------------------------------------------
  
  seurat_obj <- doubletFinder(
    seu = seurat_obj,
    PCs = pcs,
    pK = pK,
    nExp = nExp_adj
  )
  
  
  # ----------------------------------------------------------
  # 6. Rename DoubletFinder classification column
  # ----------------------------------------------------------
  
  df_col <- grep(
    "^DF.classifications",
    colnames(seurat_obj@meta.data),
    value = TRUE
  )
  
  colnames(seurat_obj@meta.data)[
    colnames(seurat_obj@meta.data) == df_col
  ] <- "doublet_finder"
  
  
  return(seurat_obj)
}

run_doublet_detection <- function(seurat_obj) {
  
  sce <- as.SingleCellExperiment(seurat_obj)
  
  sce <- scDblFinder(sce)
  
  seurat_obj$doublet_finder <- sce$scDblFinder.class
  
  return(seurat_obj)
}