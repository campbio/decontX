# Using empty droplets as the background with DecontPro

*Computed with decontX 1.11.43 on 2026-12-04. The code below downloads
about 200 MB and takes about ten minutes to run.*

## Introduction

CITE-seq measures RNA and proteins on the surface of the same cells. The
proteins are measured with antibodies that carry a short DNA tag, called
*antibody-derived tags* (ADTs). Each antibody binds one protein, so
counting its tags shows how much of that protein a cell has. Like RNA,
ADT counts are contaminated. Free antibodies in the liquid end up in
every droplet (*ambient* contamination), and some antibodies stick to
cells that don’t have their protein (*background* contamination).
DecontPro estimates both kinds and removes them.

The [DecontPro
vignette](https://campbio.github.io/decontX/dev/articles/decontPro.md)
runs DecontPro on 500 cord blood cells whose cell types are already
known. This article runs it on all the cells of a dataset from 10x
Genomics, about 8,000, and covers two steps the vignette doesn’t:

- **Finding the cell types.** DecontPro needs the cell type, or cluster,
  of each cell. Here we find them by grouping cells with similar ADT
  counts (*clustering*).
- **Using the empty droplets.** Most droplets hold no cell. 10x Genomics
  shares the *raw matrix*, which holds every droplet, including these
  empty droplets, so we can give them to DecontPro with the `background`
  argument.

The data also include *isotype controls*: antibodies that bind no
protein on these cells. All of their counts are contamination, so they
show how well DecontPro removes it.

Besides decontX, the code uses two R packages: DropletTestFiles, which
downloads the data, and DropletUtils, which reads it.
[`BiocManager::install()`](https://bioconductor.github.io/BiocManager/reference/install.html)
installs both. It also uses scrapper, which is installed with decontX,
to normalize and cluster the cells.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`decontX`](https://campbio.github.io/decontX/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(``DropletTestFiles``)`\
[`library`](https://rdrr.io/r/base/library.html)`(``DropletUtils``)`

## The data

The 10x Genomics dataset is “10k PBMCs from a Healthy Donor - Gene
Expression and Cell Surface Protein”. PBMCs (peripheral blood
mononuclear cells) are white blood cells taken from blood: T cells, B
cells, natural killer (NK) cells and monocytes. Along with the RNA, the
data measure 17 ADTs. DropletTestFiles has two versions of the counts:
the *filtered* matrix, with only the droplets that the 10x software
(CellRanger) took to be cells, and the *raw* matrix, with every droplet.
[`table()`](https://rdrr.io/r/base/table.html) shows the two kinds of
rows: genes (“Gene Expression”) and ADTs (“Antibody Capture”):

\
`# Find a file of this dataset, downloading it the first time`\
`getFile`` ``<-`` ``function``(``file``)`` ``{`\
`  ``getTestFile``(`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"DropletTestFiles/tenx-3.0.0-pbmc_10k_protein_v3/1.0.0/"``, ``file``)``,`\
`    prefix ``=`` ``FALSE`\
`  ``)`\
`}`\
`filtered`` ``<-`` ``read10xCounts``(``getFile``(``"filtered.h5"``)``, col.names ``=`` ``TRUE``,`\
`                          type ``=`` ``"HDF5"``)`\
`raw`` ``<-`` ``read10xCounts``(``getFile``(``"raw.h5"``)``, col.names ``=`` ``TRUE``, type ``=`` ``"HDF5"``)`\
[`table`](https://rdrr.io/r/base/table.html)`(`[`rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``filtered``)``$``Type``)`\
`#> `\
`#> Antibody Capture  Gene Expression `\
`#>               17            33538`

DecontPro uses only the ADT counts.
[`splitAltExps()`](https://rdrr.io/pkg/SingleCellExperiment/man/splitAltExps.html),
from the SingleCellExperiment package, moves the ADT rows into an object
of their own, an *alternative experiment*, and
[`altExp()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html)
takes it out. The function below does that, stores the counts as a
sparse matrix, which saves memory because most counts are 0, and
shortens the ADT names by removing `_TotalSeqB`, the name of the
antibody kit:

\
`adtOnly`` ``<-`` ``function``(``sce``)`` ``{`\
`  ``sce`` ``<-`` `[`splitAltExps`](https://rdrr.io/pkg/SingleCellExperiment/man/splitAltExps.html)`(``sce``, `[`rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``sce``)``$``Type``, ref ``=`` ``"Gene Expression"``)`\
`  ``adt`` ``<-`` `[`altExp`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html)`(``sce``, ``"Antibody Capture"``)`\
`  `[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``adt``)`` ``<-`` ``as``(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``adt``)``, ``"dgCMatrix"``)`\
`  `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``adt``)`` ``<-`` `[`sub`](https://rdrr.io/r/base/grep.html)`(``"_TotalSeqB$"``, ``""``, `[`rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``adt``)``$``Symbol``)`\
`  ``adt`\
`}`\
`filtered`` ``<-`` ``adtOnly``(``filtered``)`\
`raw`` ``<-`` ``adtOnly``(``raw``)`\
[`rownames`](https://rdrr.io/r/base/colnames.html)`(``filtered``)`\
`#>  [1] "CD3"           "CD4"           "CD8a"          "CD14"         `\
`#>  [5] "CD15"          "CD16"          "CD56"          "CD19"         `\
`#>  [9] "CD25"          "CD45RA"        "CD45RO"        "PD-1"         `\
`#> [13] "TIGIT"         "CD127"         "IgG2a_control" "IgG1_control" `\
`#> [17] "IgG2b_control"`

The ADTs whose names end in `_control` are the isotype controls. A few
cells have no ADT counts at all. Their counts can’t be compared with
other cells’ (that needs a total above 0), so we drop them:

\
`# The number of cells with no ADT counts`\
[`sum`](https://rdrr.io/r/base/sum.html)`(`[`colSums`](https://rdrr.io/r/base/colSums.html)`(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``filtered``)``)`` ``==`` ``0``)`\
`#> [1] 1`\
`cellsSce`` ``<-`` ``filtered``[``, `[`colSums`](https://rdrr.io/r/base/colSums.html)`(`[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``filtered``)``)`` ``>`` ``0``]`\
`# The ADT counts of the cells, the matrix DecontPro uses`\
`cells`` ``<-`` `[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``cellsSce``)`\
`# The number of cells left`\
[`ncol`](https://rdrr.io/r/base/nrow.html)`(``cells``)`\
`#> [1] 7864`

The empty droplets are the droplets of the raw matrix that weren’t
called as cells. We drop the ones with no ADT counts, which add nothing.
[`quantile()`](https://rdrr.io/r/stats/quantile.html) shows how many ADT
counts the empty droplets hold: half of them hold no more than the first
number, 90% no more than the second, and so on:

\
`empty`` ``<-`` `[`counts`](https://rdrr.io/pkg/BiocGenerics/man/dge.html)`(``raw``)``[``, ``!`[`colnames`](https://rdrr.io/r/base/colnames.html)`(``raw``)`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``filtered``)``]`\
`empty`` ``<-`` ``empty``[``, `[`colSums`](https://rdrr.io/r/base/colSums.html)`(``empty``)`` ``>`` ``0``]`\
`# The number of empty droplets`\
[`ncol`](https://rdrr.io/r/base/nrow.html)`(``empty``)`\
`#> [1] 664075`\
[`quantile`](https://rdrr.io/r/stats/quantile.html)`(`[`colSums`](https://rdrr.io/r/base/colSums.html)`(``empty``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``0.9``, ``0.99``, ``0.999``)``)`\
`#>      50%      90%      99%    99.9% `\
`#>    1.000  193.000  346.000 5248.852`

Most empty droplets hold only a few ADT counts, but some hold hundreds.
These are probably *spongelets*: droplets with no cell, but with a bit
of cell membrane or other debris that soaks up antibodies. Because of
them, the mix of ADTs in the empty droplets differs from the mix in the
cells. The table shows each ADT’s share of all ADT counts, in percent,
in the cells and in the empty droplets:

\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(`\
`  cells ``=`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``cells``)`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``cells``)``,`\
`  emptyDroplets ``=`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``empty``)`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``empty``)`\
`)`` ``*`` ``100``, ``1``)`\
`#>               cells emptyDroplets`\
`#> CD3            18.4           5.2`\
`#> CD4            17.2           4.5`\
`#> CD8a           13.8           3.5`\
`#> CD14            5.5           4.9`\
`#> CD15            2.6          27.8`\
`#> CD16            6.5          22.2`\
`#> CD56            1.4           2.7`\
`#> CD19            1.0           0.8`\
`#> CD25            0.5           1.7`\
`#> CD45RA         24.7          12.3`\
`#> CD45RO          5.6           4.5`\
`#> PD-1            0.6           3.1`\
`#> TIGIT           0.4           1.3`\
`#> CD127           1.3           2.1`\
`#> IgG2a_control   0.1           1.2`\
`#> IgG1_control    0.2           1.6`\
`#> IgG2b_control   0.1           0.7`

## Finding the cell types from the ADTs

The ADTs here mark the main types of blood cells, so grouping the cells
by their ADT counts finds the cell types, without the RNA. There are
three steps:

1.  **Normalize.** Cells differ in their total counts for technical
    reasons. `normalizeAdtCounts.se()` divides each cell’s counts by a
    *size factor* made for ADT data and takes the log (base 2), so that
    cells can be compared. It stores the result as a new assay,
    `logcounts`. We leave out the isotype controls, which say nothing
    about the cell type.
2.  **Cluster.** `buildSnnGraph()` links each cell to the 20 cells with
    the most similar ADT levels. `clusterGraph()` then splits this
    network into groups of cells that are closely linked, with the
    multilevel (Louvain) method. `multilevel.resolution` sets how many
    groups it finds. The method uses random numbers, so we give it a
    *seed*, which makes it find the same groups every time.
3.  **Name the clusters** from their markers, in the next section.

\
`# TRUE for the isotype controls`\
`isIsotype`` ``<-`` `[`grepl`](https://rdrr.io/r/base/grep.html)`(``"_control$"``, `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``cellsSce``)``)`\
`# Normalize the other ADTs, adding the logcounts assay`\
`markerSce`` ``<-`` ``scrapper``::`[`normalizeAdtCounts.se`](https://rdrr.io/pkg/scrapper/man/normalizeAdtCounts.se.html)`(``cellsSce``[``!``isIsotype``, ``]``)`\
`normalized`` ``<-`` `[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(`[`logcounts`](https://rdrr.io/pkg/SingleCellExperiment/man/assays.html)`(``markerSce``)``)`\
\
`# Link each cell to its 20 most similar cells, then find the groups`\
`graph`` ``<-`` ``scrapper``::`[`buildSnnGraph`](https://rdrr.io/pkg/scrapper/man/buildSnnGraph.html)`(``normalized``, num.neighbors ``=`` ``20``)`\
`clusters`` ``<-`` ``scrapper``::`[`clusterGraph`](https://rdrr.io/pkg/scrapper/man/clusterGraph.html)`(`\
`  ``graph``,`\
`  method ``=`` ``"multilevel"``,`\
`  multilevel.resolution ``=`` ``0.5``,`\
`  seed ``=`` ``100`\
`)``$``membership`\
`# The number of cells in each cluster`\
[`table`](https://rdrr.io/r/base/table.html)`(``clusters``)`\
`#> clusters`\
`#>    1    2    3    4    5    6    7    8 `\
`#> 1792  946 1049 1433  600  918  701  425`

### Naming the clusters

To name the clusters, we take the mean normalized level of each ADT in
each cluster. In the table, each row is a cluster and each column an
ADT. On this log scale, an ADT is at about 5 or lower in cells that
don’t have its protein (its contamination), and above 9 in cells that
do:

\
`clusterMeans`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`split`](https://rdrr.io/r/base/split.html)`(`[`seq_along`](https://rdrr.io/r/base/seq.html)`(``clusters``)``, ``clusters``)``, ``function``(``i``)`` ``{`\
`  `[`rowMeans`](https://rdrr.io/r/base/colSums.html)`(``normalized``[``, ``i``, drop ``=`` ``FALSE``]``)`\
`}``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``clusterMeans``)``, ``1``)`\
`#>    CD3  CD4 CD8a CD14 CD15 CD16 CD56 CD19 CD25 CD45RA CD45RO PD-1 TIGIT CD127`\
`#> 1  5.6  9.1  5.2 10.8  7.6  6.4  5.3  2.8  4.9    8.1    8.7  5.0   3.5   4.1`\
`#> 2  5.0  4.7  5.1  5.1  7.3 10.5  9.1  3.0  4.2   12.6    5.2  5.0   6.0   4.5`\
`#> 3 11.6 11.5  5.0  5.5  6.9  5.4  4.3  2.6  3.8   11.0    5.0  4.6   3.2   7.0`\
`#> 4 10.8 11.4  5.1  5.3  6.6  5.1  3.9  2.2  5.3    6.4    9.3  5.5   3.9   6.6`\
`#> 5  5.3  5.2  4.8  5.4  7.6  5.9  5.3 10.1  5.5   12.6    5.4  5.4   4.1   4.7`\
`#> 6 10.8  4.7 10.8  4.8  6.9  5.3  5.1  2.5  3.9    7.9    8.5  5.3   4.4   6.5`\
`#> 7  7.4  8.3  5.7  6.6  7.5  8.8  5.4  3.3  4.3    9.5    7.3  4.7   3.9   4.9`\
`#> 8 10.6  4.9 12.4  4.8  6.9  5.2  4.6  2.6  3.9   11.4    4.9  4.9   3.6   6.9`

Known *markers*, proteins typical of one cell type, tell the clusters
apart:

- B cells have CD19.
- Classical monocytes have CD14.
- NK cells have CD16 and CD56, but not CD3.
- T cells have CD3, and either CD4 or CD8a. Among them, CD45RA marks
  naive T cells, which haven’t yet responded to an infection, and CD45RO
  marks memory T cells, which have.

The function below writes these rules down, taking a level above 9 as
high (above 8 for CD56, whose signal is weaker) and below 7 as low, and
applies them to each cluster. It names the clusters by their markers, so
the names stay right even if the clusters come out in a different order:

\
`# Name one cluster from its mean ADT levels, m`\
`labelCluster`` ``<-`` ``function``(``m``)`` ``{`\
`  ``if`` ``(``m``[``"CD19"``]`` ``>`` ``9``)`` `[`return`](https://rdrr.io/r/base/function.html)`(``"B"``)`\
`  ``if`` ``(``m``[``"CD14"``]`` ``>`` ``9``)`` `[`return`](https://rdrr.io/r/base/function.html)`(``"CD14 monocyte"``)`\
`  ``if`` ``(``m``[``"CD3"``]`` ``<`` ``7`` ``&&`` ``m``[``"CD16"``]`` ``>`` ``9`` ``&&`` ``m``[``"CD56"``]`` ``>`` ``8``)`` `[`return`](https://rdrr.io/r/base/function.html)`(``"NK"``)`\
`  ``stage`` ``<-`` ``if`` ``(``m``[``"CD45RA"``]`` ``>`` ``m``[``"CD45RO"``]``)`` ``"naive"`` ``else`` ``"memory"`\
`  ``if`` ``(``m``[``"CD3"``]`` ``>`` ``9`` ``&&`` ``m``[``"CD4"``]`` ``>`` ``9``)`` `[`return`](https://rdrr.io/r/base/function.html)`(`[`paste`](https://rdrr.io/r/base/paste.html)`(``"CD4 T"``, ``stage``)``)`\
`  ``if`` ``(``m``[``"CD3"``]`` ``>`` ``9`` ``&&`` ``m``[``"CD8a"``]`` ``>`` ``9``)`` `[`return`](https://rdrr.io/r/base/function.html)`(`[`paste`](https://rdrr.io/r/base/paste.html)`(``"CD8 T"``, ``stage``)``)`\
`  ``"mixed"`\
`}`\
`# Name each cluster`\
`clusterLabels`` ``<-`` `[`apply`](https://rdrr.io/r/base/apply.html)`(``clusterMeans``, ``2``, ``labelCluster``)`\
`clusterLabels`\
`#>               1               2               3               4               5 `\
`#> "CD14 monocyte"            "NK"   "CD4 T naive"  "CD4 T memory"             "B" `\
`#>               6               7               8 `\
`#>  "CD8 T memory"         "mixed"   "CD8 T naive"`\
`# The cell type of each cell`\
`cellType`` ``<-`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``clusterLabels``[`[`as.character`](https://rdrr.io/r/base/character.html)`(``clusters``)``]``)`\
[`table`](https://rdrr.io/r/base/table.html)`(``cellType``)`\
`#> cellType`\
`#>             B CD14 monocyte  CD4 T memory   CD4 T naive  CD8 T memory `\
`#>           600          1792          1433          1049           918 `\
`#>   CD8 T naive         mixed            NK `\
`#>           425           701           946`

One cluster fits none of the rules. It has CD16, with some CD3 and CD4,
so it probably holds CD16 monocytes and *doublets* (droplets with two
cells). We keep it as its own group, `mixed`, rather than force it into
a cell type.

## DecontPro without and with the empty droplets

First, we run DecontPro with its default settings, which estimate the
ambient contamination from the cells:

\
`default`` ``<-`` `[`decontPro`](https://campbio.github.io/decontX/dev/reference/decontPro.md)`(``cells``, ``cellType``, verbose ``=`` ``FALSE``)`

Then with the empty droplets, given as `background`, which DecontPro
uses to estimate the ambient contamination instead:

\
`withEmpty`` ``<-`` `[`decontPro`](https://campbio.github.io/decontX/dev/reference/decontPro.md)`(``cells``, ``cellType``, background ``=`` ``empty``, verbose ``=`` ``FALSE``)`

Each run takes a few minutes. The table below shows, for each run, the
share of all ADT counts that it calls ambient contamination, the share
it calls background contamination, and the total it removes:

\
`share`` ``<-`` ``function``(``fit``)`` ``{`\
`  `[`round`](https://rdrr.io/r/base/Round.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ambient ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``fit``$``ambient_counts``)``,`\
`    background ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``fit``$``background_counts``)``,`\
`    removed ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``cells``)`` ``-`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``fit``$``decontaminated_counts``)`\
`  ``)`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``cells``)``, ``3``)`\
`}`\
[`rbind`](https://rdrr.io/r/base/cbind.html)`(``default ``=`` ``share``(``default``)``, withEmpty ``=`` ``share``(``withEmpty``)``)`\
`#>           ambient background removed`\
`#> default     0.190      0.071   0.260`\
`#> withEmpty   0.138      0.093   0.232`

DecontPro also returns these shares for each droplet
(`droplet_fractions`) and for each ADT over all droplets
(`adt_fractions`). The share of each ADT’s counts that a run removes is
all but its native share:

\
`# The share of each ADT's counts that a run removed: all but the native`\
`# share in adt_fractions`\
`removedDefault`` ``<-`` ``1`` ``-`` ``default``$``adt_fractions``[``, ``"native"``]`\
`removedWithEmpty`` ``<-`` ``1`` ``-`` ``withEmpty``$``adt_fractions``[``, ``"native"``]`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``default ``=`` ``removedDefault``, withEmpty ``=`` ``removedWithEmpty``)``, ``2``)`\
`#>               default withEmpty`\
`#> CD3              0.20      0.07`\
`#> CD4              0.20      0.05`\
`#> CD8a             0.19      0.18`\
`#> CD14             0.23      0.23`\
`#> CD15             0.35      0.95`\
`#> CD16             0.21      0.72`\
`#> CD56             0.47      0.50`\
`#> CD19             0.28      0.29`\
`#> CD25             0.80      0.90`\
`#> CD45RA           0.32      0.19`\
`#> CD45RO           0.27      0.29`\
`#> PD-1             0.81      0.95`\
`#> TIGIT            0.87      0.89`\
`#> CD127            0.65      0.77`\
`#> IgG2a_control    0.91      1.00`\
`#> IgG1_control     0.88      0.99`\
`#> IgG2b_control    0.97      1.00`

Both runs remove nearly all the counts of the isotype controls, as they
should. The runs differ most for CD15 and CD16. These make up a larger
share of the empty droplets than of the cells, so DecontPro removes more
of them when it learns the ambient contamination from the empty
droplets.

### The plots

[`plotDensity()`](https://campbio.github.io/decontX/dev/reference/plotDensity.md)
shows how the counts of each ADT are spread across the cells, before and
after decontamination. Contamination adds counts to cells that don’t
have the protein, so after decontamination those cells should be near
zero. First the run with the default settings, then the run with the
empty droplets:

\
`features`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"CD3"``, ``"CD4"``, ``"CD8a"``, ``"CD14"``, ``"CD16"``, ``"CD19"``, ``"CD15"``,`\
`              ``"IgG1_control"``)`\
[`plotDensity`](https://campbio.github.io/decontX/dev/reference/plotDensity.md)`(``cells``, ``default``$``decontaminated_counts``, ``features``)`

![Density plots of eight ADTs before and after decontamination with the
default settings: CD3, CD4, CD8a, CD14, CD16, CD19, CD15 and the IgG1
isotype control. For the markers, the low peak of the cells without the
protein moves to or near zero and the high peak stays. CD15 moves only a
little lower, and the IgG1 control mostly moves toward
zero.](decontPro_pbmc10k-figures/density_default-1.png)

\
[`plotDensity`](https://campbio.github.io/decontX/dev/reference/plotDensity.md)`(``cells``, ``withEmpty``$``decontaminated_counts``, ``features``)`

![The same eight density plots for the run with the empty droplets. The
low peaks of the markers again move to zero and the high peaks stay.
CD15 now moves far below its original peak, and the IgG1 control moves
almost entirely to
zero.](decontPro_pbmc10k-figures/density_background-1.png)

[`plotBoxByCluster()`](https://campbio.github.io/decontX/dev/reference/plotBoxByCluster.md)
shows the levels of each ADT in each cell type, before and after
decontamination:

\
[`plotBoxByCluster`](https://campbio.github.io/decontX/dev/reference/plotBoxByCluster.md)`(`\
`  ``cells``, ``withEmpty``$``decontaminated_counts``, ``cellType``,`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``"CD3"``, ``"CD4"``, ``"CD8a"``, ``"CD14"``, ``"CD16"``, ``"CD19"``)`\
`)`

![Box plots of CD3, CD4, CD8a, CD14, CD16 and CD19 counts in each cell
type, before and after decontamination with the empty droplets. Each
marker keeps its counts in the cell types that have it, such as CD3 in
the T cells, CD14 in the CD14 monocytes and CD19 in the B cells, and
falls to near zero in the others. In the mixed group, CD16 falls to near
zero, while the NK cells keep
theirs.](decontPro_pbmc10k-figures/box_by_type-1.png)

Most cell types keep their markers. The exception is CD16 in the `mixed`
group, which keeps much less of its CD16 than the NK cells do. The group
mixes cells with CD16 and cells without it, so DecontPro can’t treat it
as one kind of cell. The next section shows this problem more clearly.

## When one label covers two cell types

DecontPro assumes that the cells with the same label are alike. If an
ADT is high in some cells of a label and low in others, DecontPro takes
the high counts as contamination. So the labels must keep apart the cell
types whose markers differ. To show what happens otherwise, we run
DecontPro again with one label for all T cells, which puts the CD4 and
CD8 T cells together:

\
`# Replace the four T-cell labels with one, "T"`\
`coarseType`` ``<-`` `[`sub`](https://rdrr.io/r/base/grep.html)`(``"^CD[48] T.*"``, ``"T"``, ``cellType``)`\
[`table`](https://rdrr.io/r/base/table.html)`(``coarseType``)`\
`#> coarseType`\
`#>             B CD14 monocyte         mixed            NK             T `\
`#>           600          1792           701           946          3825`\
`coarse`` ``<-`` `[`decontPro`](https://campbio.github.io/decontX/dev/reference/decontPro.md)`(``cells``, ``coarseType``, verbose ``=`` ``FALSE``)`\
`removedCoarse`` ``<-`` ``1`` ``-`` ``coarse``$``adt_fractions``[``, ``"native"``]`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(`\
`  fineLabels ``=`` ``removedDefault``, coarseLabels ``=`` ``removedCoarse`\
`)``[`[`c`](https://rdrr.io/r/base/c.html)`(``"CD3"``, ``"CD4"``, ``"CD8a"``, ``"CD45RA"``, ``"CD45RO"``)``, ``]``, ``2``)`\
`#>        fineLabels coarseLabels`\
`#> CD3          0.20         0.39`\
`#> CD4          0.20         0.28`\
`#> CD8a         0.19         1.00`\
`#> CD45RA       0.32         0.47`\
`#> CD45RO       0.27         0.83`

\
[`plotDensity`](https://campbio.github.io/decontX/dev/reference/plotDensity.md)`(``cells``, ``coarse``$``decontaminated_counts``,`\
`            `[`c`](https://rdrr.io/r/base/c.html)`(``"CD3"``, ``"CD4"``, ``"CD8a"``, ``"CD45RA"``)``)`

![Density plots of CD3, CD4, CD8a and CD45RA after decontamination with
one label for all T cells. The high CD8a peak disappears, the other
markers keep their high peaks, and the high CD45RA peak of the naive T
cells shrinks.](decontPro_pbmc10k-figures/density_coarse-1.png)

With one T-cell label, DecontPro removes most of the CD8a counts, the
marker of one kind of T cell, and the naive T cells’ CD45RA peak
shrinks. Within the T cells, it treats real differences between cells as
contamination. If the decontaminated counts lose a peak that the markers
say is real, check whether your labels keep the cells that have the
protein apart from the cells that don’t.

## Summary

- Clustering the ADTs gives good labels when the antibodies mark the
  main cell types, as here. Name the clusters from their markers, and
  keep apart cell types whose markers differ, such as CD4 and CD8 T
  cells.
- The empty droplets show DecontPro the ambient contamination directly.
  In 10x data they can include spongelets, so their mix of ADTs can
  differ from the cells’.
- Isotype controls, if your data have them, show whether the
  contamination is removed: nearly all of their counts should go.
- The [DecontPro
  vignette](https://campbio.github.io/decontX/dev/articles/decontPro.md)
  covers the settings of the model (its priors) and answers common
  questions (FAQ).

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
`#>  [1] DropletUtils_1.32.0         SingleCellExperiment_1.35.2`\
`#>  [3] SummarizedExperiment_1.43.0 Biobase_2.73.2             `\
`#>  [5] GenomicRanges_1.65.4        Seqinfo_1.3.2              `\
`#>  [7] IRanges_2.47.5              S4Vectors_0.51.10          `\
`#>  [9] BiocGenerics_0.59.12        generics_0.1.4             `\
`#> [11] MatrixGenerics_1.25.0       matrixStats_1.5.0          `\
`#> [13] DropletTestFiles_1.22.0     decontX_1.11.43            `\
`#> `\
`#> loaded via a namespace (and not attached):`\
`#>   [1] DBI_1.3.0                 gridExtra_2.3.1          `\
`#>   [3] httr2_1.3.0               inline_0.3.21            `\
`#>   [5] rlang_1.3.0               magrittr_2.0.5           `\
`#>   [7] otel_0.2.0                compiler_4.6.1           `\
`#>   [9] RSQLite_3.53.3            DelayedMatrixStats_1.34.0`\
`#>  [11] loo_2.10.1                png_0.1-9                `\
`#>  [13] vctrs_0.7.3               combinat_0.0-9           `\
`#>  [15] pkgconfig_2.0.3           crayon_1.5.3             `\
`#>  [17] fastmap_1.2.0             dbplyr_2.6.0             `\
`#>  [19] XVector_0.53.0            labeling_0.4.3           `\
`#>  [21] scuttle_1.23.2            purrr_1.2.2              `\
`#>  [23] bit_4.6.0                 xfun_0.62                `\
`#>  [25] beachmat_2.29.3           cachem_1.1.0             `\
`#>  [27] jsonlite_2.0.0            blob_1.3.0               `\
`#>  [29] rhdf5filters_1.25.5       DelayedArray_0.39.8      `\
`#>  [31] Rhdf5lib_2.1.0            BiocParallel_1.47.0      `\
`#>  [33] parallel_4.6.1            R6_2.6.1                 `\
`#>  [35] RColorBrewer_1.1-3        StanHeaders_2.39.1       `\
`#>  [37] MCMCprecision_0.4.2       limma_3.99.3             `\
`#>  [39] parallelly_1.50.0         Rcpp_1.1.2               `\
`#>  [41] rstan_2.32.7              knitr_1.52               `\
`#>  [43] future.apply_1.21.0       R.utils_2.13.0           `\
`#>  [45] BiocBaseUtils_1.15.1      Matrix_1.7-6             `\
`#>  [47] tidyselect_1.2.1          abind_1.4-8              `\
`#>  [49] yaml_2.3.12               codetools_0.2-20         `\
`#>  [51] curl_8.1.0                listenv_1.1.0            `\
`#>  [53] pkgbuild_1.4.8            lattice_0.23-1           `\
`#>  [55] tibble_3.3.1              withr_3.0.3              `\
`#>  [57] KEGGREST_1.53.6           S7_0.2.2                 `\
`#>  [59] evaluate_1.0.5            future_1.80.0            `\
`#>  [61] RcppParallel_6.2.1        BiocFileCache_3.3.0      `\
`#>  [63] ExperimentHub_3.3.2       Biostrings_2.81.9        `\
`#>  [65] pillar_1.11.1             BiocManager_1.30.27      `\
`#>  [67] filelock_1.0.3            sp_2.2-4                 `\
`#>  [69] BiocVersion_3.24.0        ggplot2_4.0.3            `\
`#>  [71] scrapper_1.7.9            rstantools_2.7.1         `\
`#>  [73] sparseMatrixStats_1.24.0  scales_1.4.0             `\
`#>  [75] globals_0.20.0            glue_1.8.1               `\
`#>  [77] tools_4.6.1               AnnotationHub_4.3.3      `\
`#>  [79] BiocNeighbors_2.7.3       locfit_1.5-9.12          `\
`#>  [81] dotCall64_1.2             rhdf5_2.57.20            `\
`#>  [83] grid_4.6.1                QuickJSR_1.11.0          `\
`#>  [85] edgeR_4.99.10             AnnotationDbi_1.75.2     `\
`#>  [87] patchwork_1.3.2           HDF5Array_1.41.3         `\
`#>  [89] cli_3.6.6                 rappdirs_0.3.4           `\
`#>  [91] spam_2.11-4               S4Arrays_1.13.2          `\
`#>  [93] dplyr_1.2.1               V8_8.2.0                 `\
`#>  [95] gtable_0.3.6              R.methodsS3_1.8.2        `\
`#>  [97] digest_0.6.39             progressr_1.1.0          `\
`#>  [99] dqrng_0.4.1               SparseArray_1.13.4       `\
`#> [101] SeuratObject_5.4.0        farver_2.1.2             `\
`#> [103] R.oo_1.27.1               memoise_2.0.1            `\
`#> [105] lifecycle_1.0.5           h5mread_1.5.3            `\
`#> [107] httr_1.4.9                statmod_1.5.2            `\
`#> [109] bit64_4.8.6`
