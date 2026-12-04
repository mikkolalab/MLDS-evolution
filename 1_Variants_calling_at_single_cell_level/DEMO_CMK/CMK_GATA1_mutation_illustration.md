Integration of Mutation Information and Visualization of Mutant Cells
================

- [Overview](#overview)
- [1. Load packages](#1-load-packages)
- [2. Load input data](#2-load-input-data)
- [3. Integrate mutation information into Seurat
  metadata](#3-integrate-mutation-information-into-seurat-metadata)
- [4. Process short-read variant-support
  ratios](#4-process-short-read-variant-support-ratios)
- [5. Visualize mutation-supporting cells using
  UMAP](#5-visualize-mutation-supporting-cells-using-umap)

# Overview

This analysis integrates mutation information into the metadata of a
Seurat object and visualizes the distribution of mutation-supporting
cells across samples using UMAP.

The workflow includes:

1.  Loading mutation information and the Seurat object.
2.  Matching mutation information to individual cells using
    sample-specific cell barcodes.
3.  Adding mutation information to the Seurat metadata.
4.  Processing short-read variant-support ratios.
5.  Generating sample-split UMAP plots to visualize mutation-supporting
    cells.

# 1. Load packages

``` r
library(qs)
library(dplyr)
library(Seurat)
library(ggplot2)
library(cowplot)
library(tibble)
```

# 2. Load input data

Two input files are required:

- `variants.table.out`: mutation information containing sample IDs and
  cell barcodes.
- `MLDS.qs`: Seurat object containing single-cell RNA-seq data and cell
  metadata.

``` r
# Load mutation information
variants.table <- read.delim(
  "/Users/yue/variants.table.out",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Rename the first two columns
colnames(variants.table)[1:2] <- c("sm", "bc")

# Remove the "-1" suffix from cell barcodes if necessary
variants.table$bc <- gsub("-1$", "", variants.table$bc)

# Generate sample-specific cell identifiers
variants.table$cell_id <- paste(
  variants.table$sm,
  variants.table$bc,
  sep = "_"
)

# Load Seurat object
alldata <- qread("/Users/yue/CMK.qs")

# Extract Seurat metadata
metadata <- alldata@meta.data %>%
  rownames_to_column("cell_id")
```

# 3. Integrate mutation information into Seurat metadata

Mutation information is matched to the Seurat metadata using
sample-specific cell identifiers.

``` r
# Check for duplicated cell identifiers in the mutation table
if (anyDuplicated(variants.table$cell_id)) {
  stop("Duplicated cell identifiers were found in variants.table.out.")
}

# Merge mutation information with Seurat metadata
metadata <- metadata %>%
  left_join(
    variants.table,
    by = "cell_id"
  )

# Restore cell identifiers as row names
rownames(metadata) <- metadata$cell_id

# Remove the redundant cell_id column
metadata$cell_id <- NULL

# Add updated metadata back to the Seurat object
alldata <- AddMetaData(
  object = alldata,
  metadata = metadata
)

# Check the updated metadata
head(alldata@meta.data)
```

    ##                      orig.ident nCount_RNA nFeature_RNA percent.mt
    ## CMK_AAACCGTGTATGAGGA        CMK      29490         6711   4.862665
    ## CMK_AAACCGTGTCGCCTAT        CMK      27266         6045   9.363310
    ## CMK_AAACCGTGTCGCTCTG        CMK      42218         7487   4.467289
    ## CMK_AAACCGTGTGCTACAG        CMK      28862         6331   4.660107
    ## CMK_AAACCGTGTGTGGTGC        CMK       2411         1501   2.364164
    ## CMK_AAACGCTGTACAAGAG        CMK      31106         6465   4.108532
    ##                      seurat_clusters_0.5   sm               bc
    ## CMK_AAACCGTGTATGAGGA                   4 <NA>             <NA>
    ## CMK_AAACCGTGTCGCCTAT                  10  CMK AAACCGTGTCGCCTAT
    ## CMK_AAACCGTGTCGCTCTG                   5  CMK AAACCGTGTCGCTCTG
    ## CMK_AAACCGTGTGCTACAG                  10  CMK AAACCGTGTGCTACAG
    ## CMK_AAACCGTGTGTGGTGC                   6 <NA>             <NA>
    ## CMK_AAACGCTGTACAAGAG                   7 <NA>             <NA>
    ##                      chrX_48791112_GGA_G_CMK_GATA1_GGA.G_sr_cov
    ## CMK_AAACCGTGTATGAGGA                                         NA
    ## CMK_AAACCGTGTCGCCTAT                                          2
    ## CMK_AAACCGTGTCGCTCTG                                          1
    ## CMK_AAACCGTGTGCTACAG                                          4
    ## CMK_AAACCGTGTGTGGTGC                                         NA
    ## CMK_AAACGCTGTACAAGAG                                         NA
    ##                      chrX_48791112_GGA_G_CMK_GATA1_GGA.G_sr_ratio
    ## CMK_AAACCGTGTATGAGGA                                           NA
    ## CMK_AAACCGTGTCGCCTAT                                            1
    ## CMK_AAACCGTGTCGCTCTG                                            1
    ## CMK_AAACCGTGTGCTACAG                                            1
    ## CMK_AAACCGTGTGTGGTGC                                           NA
    ## CMK_AAACGCTGTACAAGAG                                           NA
    ##                      chrX_48791116_T_C_CMK_GATA1_T.C_sr_cov
    ## CMK_AAACCGTGTATGAGGA                                     NA
    ## CMK_AAACCGTGTCGCCTAT                                      2
    ## CMK_AAACCGTGTCGCTCTG                                      1
    ## CMK_AAACCGTGTGCTACAG                                      4
    ## CMK_AAACCGTGTGTGGTGC                                     NA
    ## CMK_AAACGCTGTACAAGAG                                     NA
    ##                      chrX_48791116_T_C_CMK_GATA1_T.C_sr_ratio
    ## CMK_AAACCGTGTATGAGGA                                       NA
    ## CMK_AAACCGTGTCGCCTAT                                        1
    ## CMK_AAACCGTGTCGCTCTG                                        1
    ## CMK_AAACCGTGTGCTACAG                                        1
    ## CMK_AAACCGTGTGTGGTGC                                       NA
    ## CMK_AAACGCTGTACAAGAG                                       NA

# 4. Process short-read variant-support ratios

Metadata columns containing `sr_ratio` are converted into three
categories:

- `>0`: Cells with at least one variant-supporting read.
- `0`: Cells without variant-supporting reads.
- `NA`: Missing variant-support information.

``` r
# Identify metadata columns containing "sr_ratio"
sr_ratio_cols <- grep(
  "sr_ratio",
  colnames(alldata@meta.data),
  value = TRUE
)

# Convert variant-support ratios into categorical variables
alldata@meta.data[sr_ratio_cols] <- lapply(
  alldata@meta.data[sr_ratio_cols],
  function(x) {
    x <- as.numeric(as.character(x))

    factor(
      ifelse(
        is.na(x),
        "NA",
        ifelse(x > 0, ">0", "0")
      ),
      levels = c(">0", "0", "NA")
    )
  }
)

# Check the processed metadata
head(alldata@meta.data[, sr_ratio_cols, drop = FALSE])
```

    ##                      chrX_48791112_GGA_G_CMK_GATA1_GGA.G_sr_ratio
    ## CMK_AAACCGTGTATGAGGA                                           NA
    ## CMK_AAACCGTGTCGCCTAT                                           >0
    ## CMK_AAACCGTGTCGCTCTG                                           >0
    ## CMK_AAACCGTGTGCTACAG                                           >0
    ## CMK_AAACCGTGTGTGGTGC                                           NA
    ## CMK_AAACGCTGTACAAGAG                                           NA
    ##                      chrX_48791116_T_C_CMK_GATA1_T.C_sr_ratio
    ## CMK_AAACCGTGTATGAGGA                                       NA
    ## CMK_AAACCGTGTCGCCTAT                                       >0
    ## CMK_AAACCGTGTCGCTCTG                                       >0
    ## CMK_AAACCGTGTGCTACAG                                       >0
    ## CMK_AAACCGTGTGTGGTGC                                       NA
    ## CMK_AAACGCTGTACAAGAG                                       NA

# 5. Visualize mutation-supporting cells using UMAP

UMAP plots are generated separately for each sample using the `umap_15`
reduction.

Cells are colored according to their short-read variant-support status:

- Variant-supporting cells (`>0`): blue (`#4DBBD5`)
- Cells without variant-supporting reads (`0`): grey (`#9a9a9a`)
- Missing information (`NA`): light grey (`#d9d9d9`)

``` r
# Define colors for mutation-support categories
colors <- c(
  ">0" = "#4DBBD5",
  "0"  = "#9a9a9a",
  "NA" = "#d9d9d9"
)

# make dimplot for the illustration
DimPlot(alldata, pt.size = 1,group.by = "chrX_48791112_GGA_G_CMK_GATA1_GGA.G_sr_ratio",
        cols = colors,
        order = c(">0", "0", "NA"),reduction = "umap_5",raster=FALSE)& 
  theme(
    axis.title = element_blank(),  
    axis.text = element_blank(),   
    axis.ticks = element_blank(),
    axis.line = element_blank() 
  )
```

![](CMK_GATA1_mutation_illustration_files/figure-gfm/umap-visualization-1.png)<!-- -->

``` r
DimPlot(alldata, pt.size = 1,group.by = "chrX_48791116_T_C_CMK_GATA1_T.C_sr_ratio",
        cols = colors,
        order = c(">0", "0", "NA"),reduction = "umap_5",raster=FALSE)& 
  theme(
    axis.title = element_blank(),  
    axis.text = element_blank(),   
    axis.ticks = element_blank(),
    axis.line = element_blank() 
  )
```

![](CMK_GATA1_mutation_illustration_files/figure-gfm/umap-visualization-2.png)<!-- -->
