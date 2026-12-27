# Using empty droplets as the background with DecontX

*Computed with decontX 1.11.43 on 2026-12-04. The code below downloads
about 55 MB from GEO, a public database of gene expression data, and
takes a few minutes to run.*

## Why give DecontX the empty droplets?

In droplet-based single-cell data, such as data from 10x Genomics, each
cell is captured in a tiny droplet, and every droplet has its own
barcode. Sequencing counts how many RNA molecules of each gene are in
each droplet. Most droplets hold no cell. These *empty droplets* still
hold some RNA, because the liquid the cells float in contains free RNA,
called *ambient RNA*. Ambient RNA also gets into the droplets that hold
a cell, and adds counts of genes that the cell doesn’t make. That is the
*contamination* that DecontX estimates and removes.

DecontX can work without the empty droplets. It first groups similar
cells into *clusters*, which roughly match cell types. Then, in each
cell, it treats counts of genes that belong to the other clusters as
contamination. This works well when most cells are fairly clean, so that
the genes typical of each cell type (its *markers*) stand out. It works
less well when:

- every cluster is heavily contaminated, so the other clusters don’t
  show clearly what the contamination looks like, or
- much of the ambient RNA comes from material that isn’t in any cluster,
  such as cells that broke apart while the tissue was processed.

The empty droplets hold the ambient RNA itself. When you give them to
DecontX with the `background` argument, it learns what the contamination
looks like from them, instead of from the other clusters.

Single-nucleus RNA-seq sequences the nuclei of cells instead of whole
cells. It is often heavily contaminated, because getting the nuclei out
of the tissue breaks the cells open and releases their RNA. This article
runs DecontX with and without the empty droplets on one lung sample from
a study of COVID-19, and compares the results. The [DecontX
vignette](https://campbio.github.io/decontX/dev/articles/decontX_RNA.md)
covers the basics, the plotting functions, and answers to common
questions (FAQ).

Besides decontX, the code uses these R packages:

- DropletUtils, to read the data and to find the droplets that hold a
  nucleus;
- BiocFileCache, to download the data and keep a copy, so that it is
  downloaded only once;
- SingleCellExperiment, which stores single-cell data;
- R.utils, to unzip the files, and ggplot2, to make plots.

The first three come from Bioconductor and the last two from CRAN.
[`BiocManager::install()`](https://bioconductor.github.io/BiocManager/reference/install.html)
installs both kinds.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`decontX`](https://campbio.github.io/decontX/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(``DropletUtils``)`\
[`library`](https://rdrr.io/r/base/library.html)`(``BiocFileCache``)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`SingleCellExperiment`](https://github.com/drisso/SingleCellExperiment)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`

## The data

The data come from Delorey et al. (2021), who studied tissue from people
who died of COVID-19. Among other data, they sequenced nuclei from lung
tissue with 10x Genomics. For each sample, the GEO series
[GSE171668](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171668)
has the *raw matrix*, with the counts of every gene in every droplet,
including the empty droplets. (The more common *filtered* matrix holds
only the droplets with a cell or nucleus, so it has no empty droplets.)

We use one lung sample, 02-P005175-S053-R01. The file is compressed. The
code downloads it once, keeps it in a cache folder, and unzips a copy
into a temporary folder:

\
`# BiocFileCache keeps downloaded files, so later runs reuse them`\
`bfc`` ``<-`` `[`BiocFileCache`](https://rdrr.io/pkg/BiocFileCache/man/BiocFileCache-class.html)`(``ask ``=`` ``FALSE``)`\
`geo`` ``<-`` ``"https://ftp.ncbi.nlm.nih.gov/geo/samples/"`\
`rawUrl`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(`\
`  ``geo``, ``"GSM5229nnn/GSM5229973/suppl/"``,`\
`  ``"GSM5229973_02-P005175-S053-R01_raw_feature_bc_matrix.h5.gz"`\
`)`\
`# Download the file, or find it in the cache, and unzip a copy`\
`rawH5`` ``<-`` ``R.utils``::``gunzip``(`\
`  `[`bfcrpath`](https://rdrr.io/pkg/BiocFileCache/man/BiocFileCache-class.html)`(``bfc``, ``rawUrl``)``,`\
`  destname ``=`` `[`tempfile`](https://rdrr.io/r/base/tempfile.html)`(``fileext ``=`` ``".h5"``)``,`\
`  remove ``=`` ``FALSE`\
`)`\
\
`# Read the counts: one row per gene, one column per droplet`\
`raw`` ``<-`` ``read10xCounts``(``rawH5``, col.names ``=`` ``TRUE``, type ``=`` ``"HDF5"``)`\
`# Store the counts as a sparse matrix, which saves memory because most`\
`# counts are 0`\
[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``raw``)`` ``<-`` ``as``(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``raw``)``, ``"dgCMatrix"``)`\
`# Drop the droplets with no counts at all`\
`raw`` ``<-`` ``raw``[``, `[`colSums`](https://rdrr.io/r/base/colSums.html)`(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``raw``)``)`` ``>`` ``0``]`\
`# The number of genes and of droplets`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``raw``)`\
`#> [1]  33567 873511`

Each gene name starts with the name of the reference genome that the
reads were matched to (`GRCh38premrna_`), so we remove it. A few gene
names appear twice;
[`make.unique()`](https://rdrr.io/r/base/make.unique.html) adds a number
to the repeats, so every name is different:

\
[`rownames`](https://rdrr.io/r/base/colnames.html)`(``raw``)`` ``<-`` `[`make.unique`](https://rdrr.io/r/base/make.unique.html)`(`[`sub`](https://rdrr.io/r/base/grep.html)`(``"^GRCh38premrna_"``, ``""``, `[`rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``raw``)``$``Symbol``)``)`

## Finding the droplets with a nucleus

Next, we decide which droplets hold a nucleus. `emptyDropsCellRanger()`
does this the same way as CellRanger, the software from 10x Genomics. It
compares each droplet with the empty droplets and gives it a *false
discovery rate* (FDR). A low FDR means the droplet is very unlikely to
be empty, so we take the droplets with an FDR of 0.01 or less as nuclei.
The method uses random numbers, so we first set a *seed*, which makes it
give the same result every time:

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``2021``)`\
`calls`` ``<-`` ``emptyDropsCellRanger``(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``raw``)``)`\
`# TRUE for the droplets that hold a nucleus`\
`isNucleus`` ``<-`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``calls``$``FDR``)`` ``&`` ``calls``$``FDR`` ``<=`` ``0.01`\
`# The number of nuclei`\
[`sum`](https://rdrr.io/r/base/sum.html)`(``isNucleus``)`\
`#> [1] 9258`

All the other droplets are empty droplets. We give them to DecontX as
the background. [`summary()`](https://rdrr.io/r/base/summary.html) shows
how many counts they hold:

\
`empty`` ``<-`` ``raw``[``, ``!``isNucleus``]`\
[`summary`](https://rdrr.io/r/base/summary.html)`(`[`colSums`](https://rdrr.io/r/base/colSums.html)`(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``empty``)``)``)`\
`#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. `\
`#>    1.00    1.00    1.00   15.38    2.00 1623.00`

Most hold only a few counts, but there are hundreds of thousands of
them, so together they show the ambient RNA well.

Some of the nuclei are damaged, and quality control (QC) removes them.
Mitochondria are outside the nucleus, so a nucleus should hold few
mitochondrial RNAs (from the genes whose names start with `MT-`). A
nucleus with many of them probably still has part of the rest of the
cell attached, or is mostly ambient RNA. We keep the nuclei in which
less than 5% of the counts are mitochondrial:

\
`nuclei`` ``<-`` ``raw``[``, ``isNucleus``]`\
`# TRUE for the mitochondrial genes`\
`isMito`` ``<-`` `[`grepl`](https://rdrr.io/r/base/grep.html)`(``"^MT-"``, `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``nuclei``)``)`\
`# The total count of each nucleus, and its percentage of mitochondrial`\
`# counts`\
`total`` ``<-`` `[`colSums`](https://rdrr.io/r/base/colSums.html)`(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``nuclei``)``)`\
`mitoPercent`` ``<-`` `[`colSums`](https://rdrr.io/r/base/colSums.html)`(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``nuclei``)``[``isMito``, ``]``)`` ``/`` ``total`` ``*`` ``100`\
[`quantile`](https://rdrr.io/r/stats/quantile.html)`(``mitoPercent``, `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``0.75``, ``0.9``)``)`\
`#>       50%       75%       90% `\
`#>  3.222344  7.279177 13.993977`\
`nuclei`` ``<-`` ``nuclei``[``, ``mitoPercent`` ``<`` ``5``]`\
`# The number of nuclei kept, and their median total count`\
[`ncol`](https://rdrr.io/r/base/nrow.html)`(``nuclei``)`\
`#> [1] 5931`\
[`median`](https://rdrr.io/r/stats/median.html)`(`[`colSums`](https://rdrr.io/r/base/colSums.html)`(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``nuclei``)``)``)`\
`#> [1] 1216`

The nuclei that fail QC are now in neither `nuclei` nor `empty`: they
aren’t nuclei we want to clean, and they aren’t empty droplets either.

## DecontX with and without the empty droplets

First, we run DecontX without the empty droplets. It groups the nuclei
into clusters, then estimates how much of each nucleus’s counts is
contamination. [`table()`](https://rdrr.io/r/base/table.html) shows how
many nuclei are in each cluster:

\
`noBackground`` ``<-`` `[`decontX`](https://campbio.github.io/decontX/dev/reference/decontX.md)`(``nuclei``)`\
[`table`](https://rdrr.io/r/base/table.html)`(``noBackground``$``decontX_clusters``)`\
`#> `\
`#>    1    2    3    4    5    6    7 `\
`#> 1590 1164 1721  266 1010   28  152`

Then we run it again with the empty droplets, given as `background`. We
also give it the clusters from the first run, with `z`, so that both
runs use the same clusters and the empty droplets are the only
difference:

\
`withBackground`` ``<-`` `[`decontX`](https://campbio.github.io/decontX/dev/reference/decontX.md)`(`\
`  ``nuclei``,`\
`  z ``=`` ``noBackground``$``decontX_clusters``,`\
`  background ``=`` ``empty`\
`)`

### Naming the clusters

DecontX numbers the clusters. To compare the two runs by cell type, we
give the clusters names. Each cell type in the lung has marker genes,
which it makes and the other cell types don’t. For each cluster, we
measure how much it expresses each cell type’s markers, and name it
after the cell type whose markers score highest.

First, we *normalize* the counts with `normalizeRnaCounts.se()` from the
scrapper package, which decontX also uses. It scales each nucleus’s
counts by its total, so that a nucleus doesn’t score higher just because
it has more counts, and takes the log. The result is stored in `nuclei`
as a new assay, `logcounts`. Then, for each cluster, we average the
markers of each cell type. Last,
[`scale()`](https://rdrr.io/r/base/scale.html) puts the scores of the
different cell types on the same scale:

\
`# Marker genes of the main cell types in the lung`\
`cellTypeMarkers`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`  Epithelial ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"SFTPC"``, ``"SFTPB"``, ``"NAPSA"``, ``"LAMP3"``, ``"AGER"``)``,`\
`  Ciliated ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"FOXJ1"``, ``"CAPS"``, ``"TPPP3"``)``,`\
`  Myeloid ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"MARCO"``, ``"CD163"``, ``"C1QA"``, ``"MRC1"``)``,`\
`  Lymphoid ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"CD3E"``, ``"CD2"``, ``"NKG7"``, ``"MS4A1"``)``,`\
`  Fibroblast ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"COL1A2"``, ``"DCN"``, ``"LUM"``)``,`\
`  Endothelial ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"PECAM1"``, ``"VWF"``, ``"CLDN5"``)``,`\
`  SmoothMuscle ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"ACTA2"``, ``"MYH11"``, ``"TAGLN"``)`\
`)`\
`# The cluster of each nucleus, from the first run`\
`z`` ``<-`` ``noBackground``$``decontX_clusters`\
`# Normalize the counts, adding the logcounts assay`\
`nuclei`` ``<-`` ``scrapper``::`[`normalizeRnaCounts.se`](https://rdrr.io/pkg/scrapper/man/normalizeRnaCounts.se.html)`(``nuclei``)`\
`# For each cell type, the mean of its markers, averaged over the nuclei`\
`# of each cluster`\
`score`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``cellTypeMarkers``, ``function``(``genes``)`` ``{`\
`  ``markerMeans`` ``<-`` `[`colMeans`](https://rdrr.io/r/base/colSums.html)`(`[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(`[`logcounts`](https://rdrr.io/pkg/SingleCellExperiment/man/assays.html)`(``nuclei``)``[``genes``, ``]``)``)`\
`  `[`tapply`](https://rdrr.io/r/base/tapply.html)`(``markerMeans``, ``z``, ``mean``)`\
`}``)`\
`# Put each cell type's scores on the same scale`\
`score`` ``<-`` `[`scale`](https://rdrr.io/r/base/scale.html)`(``score``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(``score``, ``1``)`\
`#>   Epithelial Ciliated Myeloid Lymphoid Fibroblast Endothelial SmoothMuscle`\
`#> 1       -0.4     -0.4    -0.4     -0.4        2.2        -0.4         -0.2`\
`#> 2       -0.3     -0.4    -0.3     -0.3       -0.4         2.3         -0.4`\
`#> 3       -0.4     -0.4     2.3     -0.4       -0.5        -0.3         -0.4`\
`#> 4        0.0     -0.3    -0.4      2.3       -0.4        -0.4         -0.4`\
`#> 5        2.2     -0.4    -0.4     -0.4       -0.5        -0.5         -0.5`\
`#> 6       -0.7      2.3    -0.3     -0.5       -0.6        -0.4         -0.4`\
`#> 7       -0.4     -0.4    -0.4     -0.4        0.2        -0.4          2.3`\
`#> attr(,"scaled:center")`\
`#>   Epithelial     Ciliated      Myeloid     Lymphoid   Fibroblast  Endothelial `\
`#>   0.55833578   0.09075791   0.26640625   0.02583742   0.51829497   0.31331862 `\
`#> SmoothMuscle `\
`#>   0.20906439 `\
`#> attr(,"scaled:scale")`\
`#>   Epithelial     Ciliated      Myeloid     Lymphoid   Fibroblast  Endothelial `\
`#>   0.39179953   0.19114811   0.41394707   0.05668636   0.58237322   0.43783648 `\
`#> SmoothMuscle `\
`#>   0.35666977`\
`# Name each cluster after the cell type with the highest score`\
`clusterType`` ``<-`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(`[`colnames`](https://rdrr.io/r/base/colnames.html)`(``score``)``[`[`apply`](https://rdrr.io/r/base/apply.html)`(``score``, ``1``, ``which.max``)``]``,`\
`                        `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``score``)``)`\
`clusterType`\
`#>              1              2              3              4              5 `\
`#>   "Fibroblast"  "Endothelial"      "Myeloid"     "Lymphoid"   "Epithelial" `\
`#>              6              7 `\
`#>     "Ciliated" "SmoothMuscle"`\
`# The cell type of each nucleus`\
`nuclei``$``cellType`` ``<-`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``clusterType``[`[`as.character`](https://rdrr.io/r/base/character.html)`(``z``)``]``)`

In the table of scores, each row is a cluster and each column a cell
type. Each cluster has one score clearly higher than the others, so the
names are clear. With other data, check this table: if two cell types
score about the same for a cluster, look at more markers before you name
it.

## What changes with the empty droplets

### The amount of contamination

DecontX estimates the contamination of each nucleus as a number between
0 (none of its counts) and 1 (all of them). We put both runs’ estimates
in one table and summarize them:

\
`estimates`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  cellType ``=`` ``nuclei``$``cellType``,`\
`  noBackground ``=`` ``noBackground``$``decontX_contamination``,`\
`  withBackground ``=`` ``withBackground``$``decontX_contamination`\
`)`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``estimates``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"noBackground"``, ``"withBackground"``)``]``)`\
`#>   noBackground       withBackground    `\
`#>  Min.   :0.0004234   Min.   :0.000616  `\
`#>  1st Qu.:0.0441446   1st Qu.:0.099124  `\
`#>  Median :0.0958913   Median :0.169006  `\
`#>  Mean   :0.1446768   Mean   :0.213485  `\
`#>  3rd Qu.:0.1936822   3rd Qu.:0.269513  `\
`#>  Max.   :0.8904357   Max.   :0.998077`

The box plots show the estimates in each cell type. Each box spans the
middle half of the nuclei, and the line inside it is the median:

\
`# Stack the two runs into one table, with a column that says which run`\
`long`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  cellType ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``estimates``$``cellType``, ``2``)``,`\
`  run ``=`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`\
`    `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"Without empty droplets"``, ``"With empty droplets"``)``,`\
`        each ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``estimates``)``)``,`\
`    levels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Without empty droplets"``, ``"With empty droplets"``)`\
`  ``)``,`\
`  contamination ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``estimates``$``noBackground``, ``estimates``$``withBackground``)`\
`)`\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``long``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``cellType``, ``contamination``, fill ``=`` ``run``)``)`` ``+`\
`  `[`geom_boxplot`](https://ggplot2.tidyverse.org/reference/geom_boxplot.html)`(``outlier.size ``=`` ``0.3``)`` ``+`\
`  `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``NULL``, y ``=`` ``"Estimated contamination"``, fill ``=`` ``NULL``)`` ``+`\
`  `[`theme_bw`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`` ``+`\
`  `[`theme`](https://ggplot2.tidyverse.org/reference/theme.html)`(``axis.text.x ``=`` `[`element_text`](https://ggplot2.tidyverse.org/reference/element.html)`(``angle ``=`` ``30``, hjust ``=`` ``1``)``)`

![Box plots of each nucleus's estimated contamination by cell type, for
the runs without and with the empty droplets. With the empty droplets,
the median estimate is higher in most cell types, and many epithelial
nuclei are estimated at close to
1.](decontX_background-figures/contamination_by_type-1.png)

In the next plot, each point is a nucleus. Points above the dashed line
got a higher estimate with the empty droplets than without them.
[`cor()`](https://rdrr.io/r/stats/cor.html) gives the correlation of the
two runs’ estimates: 1 would mean that they rise and fall together
perfectly, and 0 that they are unrelated.

\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``estimates``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``noBackground``, ``withBackground``, color ``=`` ``cellType``)``)`` ``+`\
`  `[`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html)`(``size ``=`` ``0.4``, alpha ``=`` ``0.5``)`` ``+`\
`  `[`geom_abline`](https://ggplot2.tidyverse.org/reference/geom_abline.html)`(``linetype ``=`` ``"dashed"``)`` ``+`\
`  `[`guides`](https://ggplot2.tidyverse.org/reference/guides.html)`(``color ``=`` `[`guide_legend`](https://ggplot2.tidyverse.org/reference/guide_legend.html)`(``override.aes ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``size ``=`` ``3``, alpha ``=`` ``1``)``)``)`` ``+`\
`  `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(`\
`    x ``=`` ``"Contamination without empty droplets"``,`\
`    y ``=`` ``"Contamination with empty droplets"``,`\
`    color ``=`` ``NULL`\
`  ``)`` ``+`\
`  `[`theme_bw`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`

![Scatter plot of each nucleus's contamination estimate without the
empty droplets against its estimate with them, colored by cell type,
with a dashed line where the two are equal. Most points lie a little
above the line at low values, the points spread widely around it, and a
group of epithelial nuclei sits near 1 with the empty
droplets.](decontX_background-figures/contamination_scatter-1.png)

\
[`cor`](https://rdrr.io/r/stats/cor.html)`(``estimates``$``noBackground``, ``estimates``$``withBackground``)`\
`#> [1] 0.48257`

With the empty droplets, DecontX finds more contamination in most cell
types, and the two runs agree only loosely on which nuclei are the most
contaminated. One group of nuclei, mostly epithelial, comes out as
almost all contamination with the empty droplets: their counts look like
the empty droplets’. They may be damaged nuclei, or droplets that hold
mostly debris. Look at nuclei like these closely before you analyze them
further.

### What each run removes

The two runs also remove different genes. For each run, we add up how
much it removed of each gene, over all nuclei, and turn the totals into
shares that sum to 1. We do the same for the counts in the empty
droplets. The first table compares these three sets of shares with
correlations (taken on their square roots, so that a few very common
genes don’t decide the result). The second table lists the ten genes
with the largest share in each:

\
`# Each gene's share of all the counts that a run removed`\
`removedShare`` ``<-`` ``function``(``decontaminated``)`` ``{`\
`  ``removed`` ``<-`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``nuclei``)``)`` ``-`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``decontaminated``)`\
`  ``removed``[``removed`` ``<`` ``0``]`` ``<-`` ``0`\
`  ``removed`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``removed``)`\
`}`\
`profiles`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  emptyDroplets ``=`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``empty``)``)`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``empty``)``)``,`\
`  noBackground ``=`` ``removedShare``(`[`decontXcounts`](https://campbio.github.io/decontX/dev/reference/decontXcounts.md)`(``noBackground``)``)``,`\
`  withBackground ``=`` ``removedShare``(`[`decontXcounts`](https://campbio.github.io/decontX/dev/reference/decontXcounts.md)`(``withBackground``)``)`\
`)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`cor`](https://rdrr.io/r/stats/cor.html)`(`[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(``profiles``)``)``, ``2``)`\
`#>                emptyDroplets noBackground withBackground`\
`#> emptyDroplets           1.00         0.88           1.00`\
`#> noBackground            0.88         1.00           0.88`\
`#> withBackground          1.00         0.88           1.00`\
\
`# The ten genes with the largest shares, with their shares in percent`\
`topGenes`` ``<-`` ``function``(``share``)`` ``{`\
`  ``top`` ``<-`` `[`head`](https://rdrr.io/r/utils/head.html)`(`[`sort`](https://rdrr.io/r/base/sort.html)`(``share``, decreasing ``=`` ``TRUE``)``, ``10``)`\
`  `[`paste0`](https://rdrr.io/r/base/paste.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``top``)``, ``" ("``, `[`round`](https://rdrr.io/r/base/Round.html)`(``top`` ``*`` ``100``, ``1``)``, ``"%)"``)`\
`}`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`[`lapply`](https://rdrr.io/r/base/lapply.html)`(``profiles``, ``function``(``p``)`` ``topGenes``(`[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``p``, `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``nuclei``)``)``)``)``)`\
`#>      emptyDroplets    noBackground  withBackground`\
`#> 1    MT-ND3 (2.8%)   MALAT1 (4.8%) RASGEF1B (2.5%)`\
`#> 2  RASGEF1B (2.7%) RASGEF1B (0.7%)   MT-ND3 (2.1%)`\
`#> 3      MT-CO2 (2%)    NEAT1 (0.6%)   MT-CO2 (1.6%)`\
`#> 4    MT-ND2 (1.9%)   MT-ND3 (0.4%)   INO80D (1.4%)`\
`#> 5   MT-ATP6 (1.5%)   INO80D (0.4%)   MT-ND2 (1.4%)`\
`#> 6    INO80D (1.5%)   MT-CO2 (0.3%)   MALAT1 (1.2%)`\
`#> 7    MALAT1 (1.4%)   MT-ND2 (0.3%)  MT-ATP6 (1.1%)`\
`#> 8    MT-CO1 (1.2%)    SFTPB (0.3%)     MT-CO1 (1%)`\
`#> 9      MT-CO3 (1%)      FTL (0.3%)      FTL (0.9%)`\
`#> 10  SLC26A3 (0.9%)   MT-CO1 (0.2%)  SLC26A3 (0.8%)`

With the empty droplets, what DecontX removes closely matches the empty
droplets. Their RNA is led by mitochondrial genes, which likely come
from the rest of the cell, stripped away when the nuclei were isolated.
Without the empty droplets, DecontX removes MALAT1 most, and few
mitochondrial RNAs: these are in every cluster, so comparing clusters
can’t show that they are contamination.

### Markers in the wrong cell types

A good check is to look for marker genes in the cell types that
shouldn’t have them, since any counts there are contamination. We add
both runs’ decontaminated counts to the `nuclei` object, as extra
*assays* (tables of counts).
[`plotDecontXMarkerPercentage()`](https://campbio.github.io/decontX/dev/reference/plotDecontXMarkerPercentage.md)
then shows, for each cell type, the percentage of nuclei in which each
set of markers is found, in the original counts and after each run:

\
[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``nuclei``, ``"noBackground"``)`` ``<-`` `[`decontXcounts`](https://campbio.github.io/decontX/dev/reference/decontXcounts.md)`(``noBackground``)`\
[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``nuclei``, ``"withBackground"``)`` ``<-`` `[`decontXcounts`](https://campbio.github.io/decontX/dev/reference/decontXcounts.md)`(``withBackground``)`\
\
`# Sets of markers to look for`\
`markers`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`  Surfactant ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"SFTPC"``, ``"SFTPB"``)``,`\
`  Macrophage ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"MARCO"``, ``"CD163"``)``,`\
`  Fibroblast ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"COL1A2"``, ``"DCN"``)``,`\
`  Endothelial ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"PECAM1"``, ``"VWF"``)``,`\
`  Mitochondrial ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"MT-CO1"``, ``"MT-ND3"``)`\
`)`\
`# The clusters of each cell type`\
`groupClusters`` ``<-`` `[`split`](https://rdrr.io/r/base/split.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``clusterType``)``, ``clusterType``)`\
[`plotDecontXMarkerPercentage`](https://campbio.github.io/decontX/dev/reference/plotDecontXMarkerPercentage.md)`(`\
`  ``nuclei``,`\
`  markers ``=`` ``markers``,`\
`  groupClusters ``=`` ``groupClusters``,`\
`  assayName ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"counts"``, ``"noBackground"``, ``"withBackground"``)``,`\
`  z ``=`` ``z`\
`)`

![Bar charts of the percentage of nuclei in which each set of markers is
found (surfactant, macrophage, fibroblast, endothelial and mitochondrial
genes), in each cell type, for the original counts and the two runs'
decontaminated counts. Both runs lower the percentages in the cell types
that shouldn't have the markers, and the run with the empty droplets
lowers the surfactant markers more. With the empty droplets, the
mitochondrial markers fall to zero or far lower in several cell types;
without them, they barely
change.](decontX_background-figures/marker_percentage-1.png)

Before decontamination, the surfactant genes, which only one kind of
lung cell makes (the alveolar epithelial cells), are found in three
quarters or more of the nuclei of every cell type. Both runs remove most
of them from the other cell types, but the run with the empty droplets
removes more. It also removes the mitochondrial RNAs from most nuclei,
while the run without them leaves them in nearly all nuclei. In both
runs, the markers of fibroblasts, endothelial cells and macrophages drop
to a few percent outside their own cell types.

## Summary

- Give DecontX the empty droplets when you have them and the
  contamination is high. This is common in single-nucleus data, and in
  tissue that is hard to break up into single cells. Here the empty
  droplets changed which nuclei DecontX found contaminated, and which
  genes it removed.
- Leave out of the background every droplet you called as a cell or
  nucleus, including the ones that failed QC.
- With several samples, give each sample its own empty droplets, with
  the `bgBatch` argument; see the [DecontX
  vignette](https://campbio.github.io/decontX/dev/articles/decontX_RNA.md).

## Reference

Delorey TM, Ziegler CGK, Heimberg G, et al. COVID-19 tissue atlases
reveal SARS-CoV-2 pathology and cellular targets. *Nature* 595, 107–113
(2021). <https://doi.org/10.1038/s41586-021-03570-8>

## Session information

\
[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`\
`#> R version 4.6.1 (2026-06-24)`\
`#> Platform: aarch64-apple-darwin23`\
`#> Running under: macOS Sequoia 15.6`\
`#> `\
`#> Matrix products: default`\
`#> BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib `\
`#> LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1`\
`#> `\
`#> locale:`\
`#> [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8`\
`#> `\
`#> time zone: America/New_York`\
`#> tzcode source: internal`\
`#> `\
`#> attached base packages:`\
`#> [1] stats4    stats     graphics  grDevices utils     datasets  methods  `\
`#> [8] base     `\
`#> `\
`#> other attached packages:`\
`#>  [1] ggplot2_4.0.3               BiocFileCache_3.3.0        `\
`#>  [3] dbplyr_2.6.0                DropletUtils_1.32.0        `\
`#>  [5] SingleCellExperiment_1.35.2 SummarizedExperiment_1.43.0`\
`#>  [7] Biobase_2.73.2              GenomicRanges_1.65.4       `\
`#>  [9] Seqinfo_1.3.2               IRanges_2.47.5             `\
`#> [11] S4Vectors_0.51.10           BiocGenerics_0.59.12       `\
`#> [13] generics_0.1.4              MatrixGenerics_1.25.0      `\
`#> [15] matrixStats_1.5.0           decontX_1.11.43            `\
`#> `\
`#> loaded via a namespace (and not attached):`\
`#>  [1] DBI_1.3.0                 httr2_1.3.0              `\
`#>  [3] gridExtra_2.3.1           inline_0.3.21            `\
`#>  [5] rlang_1.3.0               magrittr_2.0.5           `\
`#>  [7] otel_0.2.0                compiler_4.6.1           `\
`#>  [9] RSQLite_3.53.3            DelayedMatrixStats_1.34.0`\
`#> [11] loo_2.10.1                vctrs_0.7.3              `\
`#> [13] combinat_0.0-9            fastmap_1.2.0            `\
`#> [15] pkgconfig_2.0.3           XVector_0.53.0           `\
`#> [17] labeling_0.4.3            scuttle_1.23.2           `\
`#> [19] purrr_1.2.2               bit_4.6.0                `\
`#> [21] xfun_0.62                 cachem_1.1.0             `\
`#> [23] beachmat_2.29.3           jsonlite_2.0.0           `\
`#> [25] blob_1.3.0                rhdf5filters_1.25.5      `\
`#> [27] DelayedArray_0.39.8       Rhdf5lib_2.1.0           `\
`#> [29] BiocParallel_1.47.0       parallel_4.6.1           `\
`#> [31] R6_2.6.1                  RColorBrewer_1.1-3       `\
`#> [33] StanHeaders_2.39.1        MCMCprecision_0.4.2      `\
`#> [35] limma_3.99.3              parallelly_1.50.0        `\
`#> [37] Rcpp_1.1.2                rstan_2.32.7             `\
`#> [39] knitr_1.52                future.apply_1.21.0      `\
`#> [41] R.utils_2.13.0            Matrix_1.7-6             `\
`#> [43] tidyselect_1.2.1          abind_1.4-8              `\
`#> [45] yaml_2.3.12               codetools_0.2-20         `\
`#> [47] curl_8.1.0                listenv_1.1.0            `\
`#> [49] pkgbuild_1.4.8            lattice_0.23-1           `\
`#> [51] tibble_3.3.1              withr_3.0.3              `\
`#> [53] S7_0.2.2                  evaluate_1.0.5           `\
`#> [55] future_1.80.0             RcppParallel_6.2.1       `\
`#> [57] filelock_1.0.3            pillar_1.11.1            `\
`#> [59] dbscan_1.2.7              sp_2.2-4                 `\
`#> [61] scrapper_1.7.9            rstantools_2.7.1         `\
`#> [63] sparseMatrixStats_1.24.0  scales_1.4.0             `\
`#> [65] globals_0.20.0            glue_1.8.1               `\
`#> [67] tools_4.6.1               BiocNeighbors_2.7.3      `\
`#> [69] locfit_1.5-9.12           dotCall64_1.2            `\
`#> [71] rhdf5_2.57.20             grid_4.6.1               `\
`#> [73] QuickJSR_1.11.0           edgeR_4.99.10            `\
`#> [75] HDF5Array_1.41.3          cli_3.6.6                `\
`#> [77] spam_2.11-4               S4Arrays_1.13.2          `\
`#> [79] dplyr_1.2.1               V8_8.2.0                 `\
`#> [81] gtable_0.3.6              R.methodsS3_1.8.2        `\
`#> [83] digest_0.6.39             progressr_1.1.0          `\
`#> [85] SparseArray_1.13.4        dqrng_0.4.1              `\
`#> [87] SeuratObject_5.4.0        farver_2.1.2             `\
`#> [89] memoise_2.0.1             R.oo_1.27.1              `\
`#> [91] lifecycle_1.0.5           h5mread_1.5.3            `\
`#> [93] statmod_1.5.2             bit64_4.8.6`
