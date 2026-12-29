# Getting started with decontX

## Introduction

In droplet-based single-cell assays, each droplet should capture one
cell. But not every count in a droplet comes from its cell. Two kinds of
contamination add counts that aren’t the cell’s own:

- **Ambient contamination.** The cell suspension holds free material,
  such as RNA from cells that broke open, or free antibody-derived tags
  (ADTs), and some of it is captured in every droplet. Its profile is a
  mix of all the cells in the sample, so it adds counts of genes or
  proteins that the cell doesn’t express: for example, T cell markers in
  a B cell.
- **Background contamination.** In protein (ADT) data, a low,
  non-specific level of counts for many ADTs, even in cell types that
  lack the protein. Possible sources include non-specific antibody
  binding and spongelets: droplets with no cell but a medium level of
  ADTs.

Contamination blurs the difference between cell types, and it can make a
cell look like it expresses markers of another cell type. The decontX
package estimates how much of each cell’s counts comes from
contamination and removes it, with two methods.

## Which method to use

| Data | Method | Function | Workflow vignette |
|----|----|----|----|
| Single-cell RNA-seq counts | DecontX (Yang et al. 2020) | [`decontX()`](https://campbio.github.io/decontX/dev/reference/decontX.md) | [decontX (RNA)](https://campbio.github.io/decontX/dev/articles/decontX_RNA.md) |
| CITE-seq or other ADT counts | DecontPro (Yin et al. 2024) | [`decontPro()`](https://campbio.github.io/decontX/dev/reference/decontPro.md) | [decontPro (Protein)](https://campbio.github.io/decontX/dev/articles/decontPro.md) |

- **DecontX** models each cell’s counts as a mixture of its native
  expression and ambient RNA from the other cell populations. It needs
  the counts of the called cells. Cluster labels and the empty droplets
  are optional: without labels, DecontX finds clusters itself; without
  empty droplets, it estimates the ambient profile from the cells.
- **DecontPro** splits each ADT count into native, ambient and
  background parts. It needs the counts of the called cells and a cell
  type or cluster label for each cell. The empty droplets are optional.

For CITE-seq data, run DecontX on the RNA counts and DecontPro on the
ADT counts.

![Top: in a microfluidic channel, the cell suspension, which holds free
RNA from broken cells, is split by oil into a line of droplets; droplets
with a cell and empty droplets both capture ambient RNA. Bottom: for one
B cell, a B cell marker is all native, a gene shared by all cells is
part native and part contamination, and T cell and monocyte markers are
all contamination.](decontX-model.svg)

DecontX. Free RNA in the cell suspension is captured in every droplet.
DecontX splits each cell’s counts into native counts, from its own cell
type, and contamination, from the other cell types.

![Top: in a microfluidic channel, stained cells and free antibodies are
split into droplets: droplets with a cell, empty droplets with free
antibodies only, and spongelets, with no cell but medium ADT counts.
Bottom left: one B cell's ADT counts split into native, ambient and
background parts. Bottom right: before decontamination, a T cell ADT has
a peak in the other cells as well as in T cells; after, the other cells
are near zero.](decontPro-model.svg)

DecontPro. Free antibodies (ambient) are captured in every droplet, and
background adds a low level of many ADTs to every cell. DecontPro splits
each cell’s ADT counts into native, ambient and background parts.

## Installation

The decontX package can be installed from Bioconductor:

\
`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`\
`}`\
`BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``"decontX"``)`

## A quick example

This example simulates RNA counts with a known amount of contamination,
then lets DecontX estimate it.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`decontX`](https://campbio.github.io/decontX/)`)`

\
`# Simulate counts for 300 cells, with known contamination`\
`simulated`` ``<-`` `[`simulateContamination`](https://campbio.github.io/decontX/dev/reference/simulateContamination.md)`(``)`\
\
`# Estimate and remove the contamination`\
`result`` ``<-`` `[`decontX`](https://campbio.github.io/decontX/dev/reference/decontX.md)`(``simulated``$``observedCounts``)`\
\
`# The estimated contamination of the first cells, between 0 and 1`\
[`head`](https://rdrr.io/r/utils/head.html)`(``result``$``contamination``)`\
`#> [1] 0.03494979 0.10091896 0.15540769 0.03001242 0.13705206 0.14052132`

The estimates follow the simulated contamination closely:

\
`# Compare the estimates with the simulated contamination`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(`\
`  ``simulated``$``contamination``,`\
`  ``result``$``contamination``,`\
`  xlab ``=`` ``"Simulated contamination"``,`\
`  ylab ``=`` ``"Estimated contamination"`\
`)`\
\
`# The line where the estimate equals the simulated value`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``a ``=`` ``0``, b ``=`` ``1``)`

![](decontX_files/figure-html/quick_plot-1.png)

The decontaminated counts are in `result$decontXcounts`.

## Next steps

The workflow vignettes run each method on real data, from importing the
counts to checking the results:

- [decontX
  (RNA)](https://campbio.github.io/decontX/dev/articles/decontX_RNA.md),
  [`vignette("decontX_RNA", package = "decontX")`](https://campbio.github.io/decontX/dev/articles/decontX_RNA.md):
  DecontX on 10x PBMC data, with and without empty droplets, plots of
  the results, Seurat objects, several samples, and a FAQ.
- [decontPro
  (Protein)](https://campbio.github.io/decontX/dev/articles/decontPro.md),
  [`vignette("decontPro", package = "decontX")`](https://campbio.github.io/decontX/dev/articles/decontPro.md):
  DecontPro on CITE-seq cord blood ADT data, tuning its priors, and a
  FAQ.

The package website, <https://campbio.github.io/decontX/>, has these
vignettes and the help pages of every function, and two articles on
larger, real data: [Using empty droplets as the background with
DecontX](https://campbio.github.io/decontX/dev/articles/decontX_background.html),
on single-nucleus lung data, and [Using empty droplets as the background
with
DecontPro](https://campbio.github.io/decontX/dev/articles/decontPro_pbmc10k.html).

## Citing decontX

Please cite the method you used:

- DecontX: Yang S, Corbett SE, Koga Y, Wang Z, Johnson WE, Yajima M,
  Campbell JD (2020). Decontamination of ambient RNA in single-cell
  RNA-seq with DecontX. *Genome Biology*, 21(1), 57.
  [doi:10.1186/s13059-020-1950-6](https://doi.org/10.1186/s13059-020-1950-6)
- DecontPro: Yin Y, Yajima M, Campbell JD (2024). Characterization and
  decontamination of background noise in droplet-based single-cell
  protein expression data with DecontPro. *Nucleic Acids Research*,
  52(1), e4.
  [doi:10.1093/nar/gkad1032](https://doi.org/10.1093/nar/gkad1032)

`citation("decontX")` prints both references.

## Session information

\
[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`\
`#> R Under development (unstable) (2026-12-23 r91149)`\
`#> Platform: x86_64-pc-linux-gnu`\
`#> Running under: Ubuntu 26.04.1 LTS`\
`#> `\
`#> Matrix products: default`\
`#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 `\
`#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0`\
`#> `\
`#> locale:`\
`#>  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              `\
`#>  [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    `\
`#>  [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   `\
`#>  [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 `\
`#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            `\
`#> [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       `\
`#> `\
`#> time zone: Etc/UTC`\
`#> tzcode source: system (glibc)`\
`#> `\
`#> attached base packages:`\
`#> [1] stats     graphics  grDevices utils     datasets  methods   base     `\
`#> `\
`#> other attached packages:`\
`#> [1] decontX_1.13.5   BiocStyle_2.43.3`\
`#> `\
`#> loaded via a namespace (and not attached):`\
`#>  [1] tidyselect_1.2.1            dplyr_1.2.1                `\
`#>  [3] farver_2.1.2                loo_2.10.1                 `\
`#>  [5] S7_1.0.1                    fastmap_1.2.0              `\
`#>  [7] SingleCellExperiment_1.37.1 combinat_0.0-9             `\
`#>  [9] scrapper_1.9.2              MCMCprecision_0.4.2        `\
`#> [11] digest_0.6.39               dotCall64_1.2              `\
`#> [13] lifecycle_1.0.5             StanHeaders_2.39.2         `\
`#> [15] SeuratObject_5.4.0          dbscan_1.3.2               `\
`#> [17] magrittr_2.0.5              compiler_4.7.0             `\
`#> [19] rlang_1.3.0                 sass_0.5.0                 `\
`#> [21] tools_4.7.0                 yaml_2.3.12                `\
`#> [23] knitr_1.53                  S4Arrays_1.15.6            `\
`#> [25] htmlwidgets_1.6.4           sp_2.2-4                   `\
`#> [27] pkgbuild_1.4.8              DelayedArray_0.41.0        `\
`#> [29] RColorBrewer_1.1-3          abind_1.4-8                `\
`#> [31] withr_3.0.3                 BiocGenerics_0.61.1        `\
`#> [33] desc_1.4.3                  grid_4.7.0                 `\
`#> [35] stats4_4.7.0                beachmat_2.31.2            `\
`#> [37] future_1.83.0               inline_0.3.21              `\
`#> [39] progressr_1.2.0             ggplot2_4.0.5              `\
`#> [41] globals_0.21.0              scales_1.4.0               `\
`#> [43] SummarizedExperiment_1.45.1 cli_3.6.6                  `\
`#> [45] rmarkdown_2.33              ragg_1.6.0                 `\
`#> [47] generics_0.1.4              otel_0.3.0                 `\
`#> [49] RcppParallel_6.2.2          future.apply_1.21.0        `\
`#> [51] cachem_1.1.0                rstan_2.39.1               `\
`#> [53] parallel_4.7.0              XVector_0.55.0             `\
`#> [55] BiocManager_1.30.28         matrixStats_1.6.0          `\
`#> [57] vctrs_0.7.4                 Matrix_1.7-8               `\
`#> [59] jsonlite_2.1.0              bookdown_0.48              `\
`#> [61] BiocNeighbors_2.9.1         IRanges_2.49.0             `\
`#> [63] S4Vectors_0.53.2            listenv_1.2.0              `\
`#> [65] systemfonts_1.3.6           jquerylib_0.1.4            `\
`#> [67] glue_1.8.1                  parallelly_1.50.0          `\
`#> [69] spam_2.11-4                 pkgdown_2.2.1              `\
`#> [71] codetools_0.2-20            gtable_0.3.6               `\
`#> [73] QuickJSR_1.11.0             GenomicRanges_1.67.0       `\
`#> [75] tibble_3.3.1                pillar_1.11.1              `\
`#> [77] htmltools_0.5.9             Seqinfo_1.5.0              `\
`#> [79] R6_2.6.1                    textshaping_1.1.0          `\
`#> [81] evaluate_1.0.5              lattice_0.23-1             `\
`#> [83] Biobase_2.75.1              bslib_0.12.0               `\
`#> [85] rstantools_2.7.1            Rcpp_1.1.2                 `\
`#> [87] SparseArray_1.15.0          gridExtra_2.3.1            `\
`#> [89] xfun_0.64                   fs_2.1.0                   `\
`#> [91] MatrixGenerics_1.27.0       pkgconfig_2.0.3`
