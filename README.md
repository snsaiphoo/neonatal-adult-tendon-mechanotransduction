# Neonatal and Adult Tendon Mechanotransduction Analysis

## Overview

This repository contains the computational analysis for Phase 2 of the tendon mechanotransduction project, investigating age-dependent differences in tendon healing between neonatal and adult mice. The analysis focuses on characterizing fibroblast populations and examining differences in mechanotransduction-associated gene expression, transcriptional regulatory programs, and cellular trajectories during tendon repair.

Single-cell RNA sequencing (scRNA-seq) data were analyzed using complementary computational approaches, including Seurat, non-negative matrix factorization (NMF), pySCENIC, and Monocle2. These methods were used to characterize cell populations, identify gene-expression modules, evaluate pathway activity, infer transcription factor regulons, and investigate fibroblast-associated trajectories.

## Dataset

The analysis uses publicly available scRNA-seq data from the Gene Expression Omnibus (GEO):

- **GEO accession:** [GSE286346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286346)
- **Species:** Mouse (*Mus musculus*)
- **Tissue:** Achilles tendon
- **Age groups:**
  - Neonatal (P3)
  - Adult (6–8 weeks)
- **Conditions:**
  - Control
  - Injured (7 days post-injury)

The dataset was used to investigate age-dependent differences in tendon cell populations and transcriptional programs associated with tendon healing.

## Repository Organization

The repository is organized by analysis stage, with scripts and corresponding outputs separated into their respective directories.

- **scripts/** contains the analysis scripts organized by dataset, analysis type, and workflow stage.
- **scripts/functions/** contains reusable functions, including `preprocess_functions.R`.
- **scripts/nmf/** contains scripts for individual NMF module identification, consensus module analysis, and downstream module characterization.
- **results/** contains intermediate analysis outputs and finalized figures, organized by analysis stage.
- **results/final_figures/** contains finalized figures generated for the project.

## Analysis Workflow

The analysis was organized into several stages:

1. **Cell Population Characterization and Annotation:** Neonatal and adult datasets were initially processed and annotated independently. The resulting Seurat objects were subsequently merged, followed by cell-type-specific subsetting and refined annotation using the combined dataset.
2. **NMF Module Identification:** NMF was performed separately across neonatal control, neonatal injured, adult control, and adult injured groups to identify gene-expression modules.
3. **Consensus Module Analysis:** Modules identified across the individual groups were integrated to identify consensus gene-expression modules, followed by functional enrichment analysis.
4. **Gene-Module and Mechanotransduction Scoring:** Consensus modules were scored at the single-cell level using UCell and AUCell. Mechanotransduction-associated gene signatures were scored separately using UCell.
5. **Transcription Factor Analysis:** pySCENIC was performed on the combined mesenchymal compartment to infer transcription factor regulons and evaluate regulon activity.
6. **Trajectory Analysis:** Monocle2 was used to independently investigate neonatal and adult fibroblast trajectories. NMF module scores and pySCENIC regulon activity were subsequently overlaid onto the trajectories.
7. **Figure Generation:** Final gene-signature heatmaps and other project figures were generated using the finalized annotated datasets.

## Methods and Analysis

### Cell Population Characterization

Seurat was used for single-cell data processing, clustering, dimensionality reduction, and cell-type annotation. Initial neonatal and adult annotations were performed independently before merging the datasets. The combined dataset was subsequently separated into cell-type-specific subsets for refined annotation.

The final annotated object generated through the combined analysis workflow was used as the input for downstream NMF, pySCENIC, and trajectory analyses.

### Gene-Expression Module Identification and Scoring

NMF was used to identify gene-expression modules independently across the four age and condition groups. Individual modules were subsequently integrated through consensus analysis to identify shared gene-expression patterns.

Functional enrichment analysis was performed to characterize the biological processes and pathways represented by the consensus modules, using GO Biological Process, GO Cellular Component, GO Molecular Function, Reactome, and MSigDB Hallmark gene sets. A background gene universe of 25,423 genes was used for enrichment analysis.

Consensus module activity was evaluated at the single-cell level using both UCell and AUCell. Separately, UCell was used to score curated mechanotransduction-associated gene signatures, including YAP/TEAD, Integrin/FAK, and TGF-β signalling.

### Transcription Factor Analysis

pySCENIC was used to infer transcription factor regulons and evaluate their activity within the combined mesenchymal cell population. The analysis was performed on the combined neonatal and adult dataset rather than independently for each age group.

### Trajectory Analysis

Monocle2 was used to investigate fibroblast-associated trajectories independently in neonatal and adult datasets. NMF module scores and pySCENIC regulon activity were overlaid onto the resulting DDRTree trajectories to examine their distribution across pseudotime and branch regions.

## Reproducibility

### Software and Computing Environment

Analyses were performed using a combination of local computing and the University of Guelph high-performance computing (HPC) environment.

- **HPC environment:** R 4.5.0
- **Local environment:** R 4.5.1
- **Seurat:** 5.5.1
- **Monocle2:** 2.38.0
- **pySCENIC:** 0.12.1

The majority of computational analyses, including NMF, consensus module analysis, enrichment, gene-module scoring, pySCENIC, and Monocle2, were performed on HPC.

Cell-type annotation, gene-signature heatmaps, and figure generation were performed locally.

pySCENIC was executed on HPC using an Apptainer/Singularity container (`pyscenic.sif`).

### Reproducing the Analysis

The repository is organized to follow the progression of the analysis, with scripts grouped according to dataset and analysis stage. Scripts should be executed in the appropriate workflow order, with intermediate objects generated by preceding steps used as inputs for downstream analyses.

The original dataset can be obtained from GEO using accession GSE286346. Additional computational resources may be required to reproduce the NMF and pySCENIC analyses.

The scripts in this repository were developed for the specific dataset and analytical objectives of this project. They are provided as a reference for similar analyses and may require modifications to accommodate differences in dataset structure, sample composition, and experimental design.

In particular, the NMF workflow in `scripts/nmf/` was developed using three separately generated objects for each age-condition group to approximate replicate-level inputs for module identification. Researchers applying these scripts to other datasets should adjust the object preparation and replicate structure to match their own experimental design.

Similarly, the Monocle2 trajectory scripts may require modifications to accommodate differences in cell populations, annotations, and trajectory structure.

## Computational Considerations

The analysis involved computationally intensive single-cell workflows, particularly NMF module identification, consensus module analysis, and pySCENIC regulon inference. These analyses were performed using the HPC environment to accommodate memory and processing requirements.

## Limitations

The dataset does not contain biological replicates, limiting the ability to perform replicate-level statistical comparisons. Findings from cell-level analyses should therefore be interpreted within the limitations of the available dataset.

## Code Availability

All analysis scripts and supporting code are available in the [`scripts`](/scripts) directory
