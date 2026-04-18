# utiltools

Low-level domain functions for bulk multi-omic cancer cohort analysis. This package is the foundation of the HaifengPackages system — it has no internal package dependencies and provides all the computational workhorse functions used by the `assay`, `bulkexperiment`, and `analysis` packages.

## Role in the Pipeline

```
utiltools  <-- YOU ARE HERE (no internal deps)
    └── assay
         └── bulkexperiment
              └── analysis
```

`utiltools` contains the raw computational logic: file readers, mRNA processing algorithms, clustering implementations, DGE wrappers, immune deconvolution, mutational analysis, CNV correction, fusion filtering, survival tools, and clonal evolution preparation. It does not define any S4 classes.

## What It Does

| Domain | Functions | Key capabilities |
|---|---|---|
| **File I/O** | `readRSEM`, `readSNP`, `readInDel`, `readCN`, `readPurity`, `readFusion` | Read raw output from RSEM, MuTect2, Pindel, Sequenza, and 5 fusion callers |
| **mRNA processing** | `stableCluster`, `consensus_immunedeconvolute`, `dge_limma`, `gsea`, `survivalSignatures` | 13-algorithm consensus clustering, 14-method immune deconvolution, limma DGE, fGSEA, LASSO-Cox |
| **Mutational analysis** | `filter_mutects`, `complex_oncoplot` | MuTect2 22-filter QC pipeline, ComplexHeatmap oncoplots |
| **CNV** | `isar_transform`, `gggenome` | Purity/ploidy ISAR correction, genome-wide and arm-level CN visualization |
| **Fusions** | `readFusion`, fusion filtering helpers | Multi-caller fusion reconciliation, CFF export, fusion oncoplots |
| **General utilities** | `subsetExperiment`, `survivalSignatures` | SQL-based cohort subsetting (RSQLite), survival analysis helpers |
| **Clonal evolution** | `preparecanopytree`, `prepare_snpsegments_for_pyclone_VI` | Canopy phylogenetic tree input prep, PyClone-VI TSV builder |

## Source File Organization

| File | Domain |
|---|---|
| `read_assays.R` | File readers for all raw data types |
| `mRNA.R` | mRNA processing, 13-algorithm clustering, DGE wrappers, GSEA, immune deconvolution |
| `mutations.R` | SNP/INDEL filtering, oncoplot, mutation annotation |
| `functions.R` | General utilities: survival, genomic ranges, data alignment, Foundry I/O |
| `copynumber.R` | ISAR CNV purity/ploidy correction, genome/arm visualization |
| `fusion.R` | Multi-caller fusion filtering, fusion oncoplots |
| `canopy.R` | Canopy clonal tree input preparation and plotting |
| `pyclone.R` | PyClone-VI input preparation, CCF calculation |

## Key Function Details

### `stableCluster()` — Stable Consensus Clustering

Runs consensus clustering across up to 13 algorithms (kmeans, PAM, NMF, spectral, SOM, hierarchical, DBSCAN, Gaussian mixture, etc.) with bootstrap and/or perturbation resampling. Returns cluster assignments with stability scores and auto-selects k using NbClust indices. Far more robust than single-method clustering for small-to-medium cancer cohorts.

```r
clusters <- stableCluster(
    data    = expr_matrix,    # features x samples
    k       = 2:6,            # range of cluster numbers to test
    nTimes  = 100,            # resampling iterations
    method  = "combined"      # "bootstrap", "perturbation", or "combined"
)
```

### `consensus_immunedeconvolute()` — 14-Method Immune Deconvolution

Runs and reconciles 14 immune deconvolution methods (CIBERSORT, TIMER, xCell, EPIC, ImmuCellAI, MCPcounter, DeconRNASeq, ABIS, ConsensusTME, ESTIMATE, QUANTISEQ, XCELL, TIMER2, ADAPTS). Standardizes cell-type names across methods and retains only cell types detected by at least N methods.

```r
icf_result <- consensus_immunedeconvolute(
    tpm_matrix  = tpm,         # genes x samples TPM matrix
    methods     = c("cibersort", "timer", "xcell", "epic"),
    min_methods = 3            # keep cell types detected by >= 3 methods
)
```

### `dge_limma()` — Differential Expression

Limma-trend or limma-voom DGE with support for covariates and paired/block designs.

```r
dge_result <- dge_limma(
    expr_matrix    = log2_matrix,
    group_col      = sample_info$TreatmentArm,
    covariate_col  = sample_info$Age,
    block_col      = sample_info$Patient_ID,   # for paired design
    method         = "trend"                   # or "voom"
)
```

### `filter_mutects()` — MuTect2 SNP Filtering

Applies a 22-step filter pipeline (mapping quality, log-odds tumor score, tumor VAF, coverage, germline VAF, etc.) and writes a trace file recording sample counts after each filter step.

### `prepare_snpsegments_for_pyclone_VI()` — PyClone-VI Input

Joins SNP calls with copy-number segments and purity values to build the TSV input required by PyClone-VI for CCF estimation.

## Installation

```r
# No internal package dependencies; install first in the dependency chain
devtools::install("utiltools")

# Or for interactive development:
devtools::load_all("utiltools")
```

## Key External Dependencies

Immune deconvolution: `immunedeconv`, `e1071`, `EPIC`, `ImmuCellAI`, `xCell`, `ADAPTS`, `preprocessCore`, `limSolve`, `pcaMethods`, `DeconRNASeq`

mRNA/DGE: `limma`, `edgeR`, `DESeq2`, `sva`, `umap`, `GSVA`, `fgsea`, `clusterProfiler`, `NbClust`

Clustering: `ClassDiscovery`, `mclust`, `cluster`, `dbscan`, `kernlab`, `skmeans`, `kohonen`, `NMF`

Visualization: `ComplexHeatmap`, `circlize`, `ggplot2`, `ggpubr`, `ggrepel`, `GenVisR`

Genomics: `GenomicRanges`, `IRanges`, `GenomeInfoDb`, `BSgenome.Hsapiens.UCSC.hg19`, `plyranges`, `maftools`

Survival: `survivalAnalysis`, `glmnet`, `timeROC`

Clonal: `Canopy`, `ape`, `TreeTools`

## Author

Haifeng Zhu, MD Anderson Cancer Center (`hzhu2@mdanderson.org`)
