#!/usr/bin/env Rscript

# ============================================================
# Reusable NMF Consensus Module Analysis
#
# Datasets:
#   adult_control
#   adult_injured
#   adult_neo_full
#   neonate_control
#   neonate_injured
#
# Expected structure:
# results/<dataset>/d1/
# results/<dataset>/d2/
# results/<dataset>/d3/
#
# Each replicate contains:
#   rank_summary.csv
#   nmf_rank_<accepted_rank>.rds
#
# Consensus methodology preserved from original template.
# ============================================================


# ============================================================
# 1. Load libraries
# ============================================================

suppressPackageStartupMessages({
  library(pbapply)
  library(dplyr)
  library(reshape2)
  library(igraph)
})


# ============================================================
# 2. Read dataset argument
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop(
    "Please provide a dataset name.\n",
    "Example: Rscript run_consensus_modules.R adult_control"
  )
}

dataset <- args[1]

valid_datasets <- c(
  "adult_control",
  "adult_injured",
  "adult_neo_full",
  "neonate_control",
  "neonate_injured",
  "all_12"
)

if (!dataset %in% valid_datasets) {
  stop(
    "Invalid dataset: ", dataset, "\n",
    "Valid datasets: ",
    paste(valid_datasets, collapse = ", ")
  )
}


# ============================================================
# 3. Define project paths
# ============================================================

project_dir <- "/scratch/ssaiphoo/nmf_full"

results_dir <- file.path(
  project_dir,
  "results",
  dataset
)

output_dir <- file.path(
  results_dir,
  "consensus"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

message("\n========================================")
message("NMF Consensus Module Analysis")
message("Dataset: ", dataset)
message("========================================")


# ============================================================
# 4. Original Jaccard function
# ============================================================

jaccard <- function(set1, set2) {
  overlap <- length(intersect(set1, set2))
  unionset <- length(unique(c(set1, set2)))
  jaccard.index <- overlap / unionset
  return(jaccard.index)
}


# ============================================================
# 5. Original consensus function
# ============================================================

get.concensus.modules <- function(modules,
                                  jaccard.overlap=5,
                                  n.minimum.samples.shared=2,
                                  n.minimum.cooccurence = 2,
                                  n.minimum.connections = 3,
                                  minimum.number.genes = 5){

  # Filter modules
  modules <- pbsapply(modules,function(x)sapply(modules,function(y)jaccard(x,y)))%>%
    reshape2::melt(varnames=c("Module1","Module2"),value.name="Jaccard",as.is=T)%>%
    filter(Module1!=Module2)%>%
    filter(Jaccard>jaccard.overlap/100)%>%
    pull(Module1)%>%
    table()%>%.[.>=n.minimum.samples.shared]%>%
    names()%>%
    modules[.]

  # Get Genes Available
  genes <- unique(unlist(modules))

  # Get Gene Occurence Matrix
  gene.occur.matrix <- t(pbsapply(genes,function(x)as.numeric(sapply(modules,function(y)any(grepl(x,y))))))

  # Get Gene Adjacency Matrix
  adjacency.mat <-gene.occur.matrix%*%t(gene.occur.matrix)

  # Remove self to self connections
  i <- diag(length(genes))+1
  i[i==2]<-0
  adjacency.mat <- adjacency.mat * i

  # Remove any connections that occur less than 2 times
  adjacency.mat[adjacency.mat<=n.minimum.cooccurence]<-0

  # Remove any genes without three connections
  genes.keep <- apply(adjacency.mat,1,function(x)sum(x>0))%>%.[.>=n.minimum.connections]%>%names()

  # Subset the adjacency matrix
  adjacency.mat <- adjacency.mat[genes.keep,genes.keep]

  # Make it into a graph
  graph <- graph_from_adjacency_matrix(adjacency.mat,mode = "undirected",weighted = T)

  labels <- c(LETTERS,paste0(rep(LETTERS,each=length(LETTERS)),rep(LETTERS,times=length(LETTERS))))

  # Get modules
  set.seed(42)

  concensus.modules <- communities(cluster_infomap(graph,nb.trials = 100,modularity = T))
  concensus.modules <- concensus.modules %>%setNames(labels[seq(1,length(concensus.modules))])

  concensus.modules <- sapply(concensus.modules,length)%>%
    .[.>=minimum.number.genes]%>%
    sort(decreasing = T)%>%names()%>%concensus.modules[.]

  names(concensus.modules) <- paste0("Module_",labels[seq(1,length(concensus.modules))])
  return(concensus.modules)
}


# ============================================================
# 6. Load accepted modules from each replicate
# ============================================================

replicate_map <- list(
  adult_control = c("ac1", "ac2", "ac3"),
  adult_injured = c("ai1", "ai2", "ai3"),
  adult_neo_full = c("d1", "d2", "d3"),
  neonate_control = c("nc1", "nc2", "nc3"),
  neonate_injured = c("ni1", "ni2", "ni3")
)

# Define which replicates to process

if (dataset == "all_12") {

  groups_to_combine <- c(
    "adult_control",
    "adult_injured",
    "neonate_control",
    "neonate_injured"
  )

  input_map <- do.call(
    rbind,
    lapply(groups_to_combine, function(group) {
      data.frame(
        source_dataset = group,
        replicate = replicate_map[[group]],
        stringsAsFactors = FALSE
      )
    })
  )

} else {

  input_map <- data.frame(
    source_dataset = dataset,
    replicate = replicate_map[[dataset]],
    stringsAsFactors = FALSE
  )

}

all_modules <- list()

rank_info <- data.frame()

# Load accepted modules

for (i in seq_len(nrow(input_map))) {

  source_dataset <- input_map$source_dataset[i]
  replicate <- input_map$replicate[i]

  message("\n----------------------------------------")
  message("Processing dataset: ", source_dataset)
  message("Processing replicate: ", replicate)
  message("----------------------------------------")

  replicate_dir <- file.path(
    project_dir,
    "results",
    source_dataset,
    replicate
  )

  if (!dir.exists(replicate_dir)) {
    stop("Missing replicate directory: ", replicate_dir)
  }

  # Read rank summary

  rank_summary_file <- file.path(
    replicate_dir,
    "rank_summary.csv"
  )

  if (!file.exists(rank_summary_file)) {
    stop("Missing rank_summary.csv: ", rank_summary_file)
  }

  rank_summary <- read.csv(
    rank_summary_file,
    stringsAsFactors = FALSE
  )

  # Check required columns

  required_columns <- c("rank", "rank_accepted")

  if (!all(required_columns %in% colnames(rank_summary))) {
    stop(
      "rank_summary.csv is missing required columns: ",
      paste(
        setdiff(required_columns, colnames(rank_summary)),
        collapse = ", "
      )
    )
  }

  # Identify accepted rank

  accepted_rows <- which(
    !is.na(rank_summary$rank_accepted) &
      tolower(as.character(rank_summary$rank_accepted)) == "true"
  )

  if (length(accepted_rows) != 1) {
    stop(
      "Expected exactly one accepted rank in ",
      rank_summary_file,
      "; found ",
      length(accepted_rows)
    )
  }

  selected_rank <- rank_summary$rank[accepted_rows]

  message("Accepted rank: ", selected_rank)

  # Load corresponding checkpoint

  input_file <- file.path(
    replicate_dir,
    paste0("nmf_rank_", selected_rank, ".rds")
  )

  if (!file.exists(input_file)) {
    stop("Missing checkpoint: ", input_file)
  }

  checkpoint <- readRDS(input_file)

  # Validate checkpoint

  if (!isTRUE(checkpoint$rank_accepted)) {
    stop("Checkpoint is not marked as accepted: ", input_file)
  }

  if (checkpoint$rank != selected_rank) {
    stop("Rank mismatch in checkpoint: ", input_file)
  }

  if (is.null(checkpoint$modules)) {
    stop("No modules found in checkpoint: ", input_file)
  }

  modules <- checkpoint$modules

  # Assign unique names identifying original dataset and replicate

  module_prefix <- paste(
    source_dataset,
    replicate,
    sep = "_"
  )

  names(modules) <- paste0(
    module_prefix,
    "_Module",
    seq_along(modules)
  )

  message("Modules loaded: ", length(modules))

  all_modules[[module_prefix]] <- modules

  rank_info <- rbind(
    rank_info,
    data.frame(
      dataset = source_dataset,
      replicate = replicate,
      accepted_rank = selected_rank,
      n_modules = length(modules),
      stringsAsFactors = FALSE
    )
  )
}

# ============================================================
# 7. Combine modules
# ============================================================

modules_combined <- do.call(
  c,
  all_modules
)

message("\n========================================")
message("Input module summary")
message("========================================")

print(rank_info)

message(
  "\nTotal input modules: ",
  length(modules_combined)
)

if (length(modules_combined) == 0) {
  stop("No input modules were loaded.")
}

# Save combined input modules
saveRDS(
  modules_combined,
  file = file.path(
    output_dir,
    "all_input_modules.rds"
  )
)

# Save accepted ranks
write.csv(
  rank_info,
  file = file.path(
    output_dir,
    "input_rank_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 8. Generate consensus modules
# ============================================================

message("\n========================================")
message("Running consensus module analysis")
message("========================================")

consensus_modules <- get.concensus.modules(
  modules = modules_combined
)

message(
  "\nNumber of consensus modules: ",
  length(consensus_modules)
)


# ============================================================
# 9. Summarize consensus modules
# ============================================================

consensus_summary <- data.frame(
  module = names(consensus_modules),
  n_genes = sapply(
    consensus_modules,
    length
  ),
  stringsAsFactors = FALSE
)

consensus_summary <- consensus_summary %>%
  arrange(desc(n_genes))

print(consensus_summary)


# ============================================================
# 10. Save consensus results
# ============================================================

saveRDS(
  consensus_modules,
  file = file.path(
    output_dir,
    "consensus_modules.rds"
  )
)

write.csv(
  consensus_summary,
  file = file.path(
    output_dir,
    "consensus_module_summary.csv"
  ),
  row.names = FALSE
)

# Long-format module-to-gene table
consensus_long <- do.call(
  rbind,
  lapply(
    names(consensus_modules),
    function(module_name) {
      data.frame(
        module = module_name,
        gene = consensus_modules[[module_name]],
        stringsAsFactors = FALSE
      )
    }
  )
)

write.csv(
  consensus_long,
  file = file.path(
    output_dir,
    "consensus_module_genes.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 11. Completion summary
# ============================================================

message("\n========================================")
message("Consensus analysis completed")
message("========================================")

message("Dataset: ", dataset)

message(
  "Input modules: ",
  length(modules_combined)
)

message(
  "Consensus modules: ",
  length(consensus_modules)
)

message("Output directory: ", output_dir)

message("\nSaved files:")
message("  all_input_modules.rds")
message("  input_rank_summary.csv")
message("  consensus_modules.rds")
message("  consensus_module_summary.csv")
message("  consensus_module_genes.csv")

message("\nFinished: ", Sys.time())
