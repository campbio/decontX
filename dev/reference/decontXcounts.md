# Get or set decontaminated counts matrix

Gets or sets the decontaminated counts matrix from a a
[SingleCellExperiment](https://rdrr.io/pkg/SingleCellExperiment/man/SingleCellExperiment.html)
object.

## Usage

``` r
decontXcounts(object, ...)

decontXcounts(object, ...) <- value

# S4 method for class 'SingleCellExperiment'
decontXcounts(object, ...)

# S4 method for class 'SingleCellExperiment'
decontXcounts(object, ...) <- value
```

## Arguments

- object:

  A
  [SingleCellExperiment](https://rdrr.io/pkg/SingleCellExperiment/man/SingleCellExperiment.html)
  object.

- ...:

  For the generic, further arguments to pass to each method.

- value:

  A matrix to save as an assay called `decontXcounts`

## Value

If getting, the assay from `object` with the name `decontXcounts` will
be returned. If setting, a
[SingleCellExperiment](https://rdrr.io/pkg/SingleCellExperiment/man/SingleCellExperiment.html)
object will be returned with `decontXcounts` listed in the `assay` slot.

## See also

[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
and `assay<-`

## Examples

``` r
# Simulate contaminated counts and store them in a SingleCellExperiment
library(SingleCellExperiment)
sim <- simulateContamination(seed = 12345)
sce <- SingleCellExperiment(list(counts = sim$observedCounts))

# Run decontX with the known cell populations, skipping the UMAP
sce <- decontX(sce, z = sim$z, embedding = FALSE)
#> --------------------------------------------------
#> Starting DecontX
#> --------------------------------------------------
#> Tue Dec 29 15:37:49 2026 .. Analyzing all cells
#> Tue Dec 29 15:37:49 2026 .... Converting to sparse matrix
#> Tue Dec 29 15:37:49 2026 .... Estimating contamination
#> Tue Dec 29 15:37:49 2026 ...... Completed iteration: 9 | converge: 0.0008735
#> Tue Dec 29 15:37:49 2026 .. Calculating final decontaminated matrix
#> --------------------------------------------------
#> Completed DecontX. Total time: 0.005639553 secs
#> --------------------------------------------------

# Get the decontaminated counts
decontaminated <- decontXcounts(sce)
decontaminated[1:5, 1:5]
#> 5 x 5 sparse Matrix of class "dgCMatrix"
#>        Cell_1 Cell_2    Cell_3 Cell_4     Cell_5
#> Gene_1      .      . 0.3825744      .  0.9953912
#> Gene_2      .      . 0.1274520      . 23.9939309
#> Gene_3      .      . .              .  .        
#> Gene_4      .      . .              .  .        
#> Gene_5      .      . 0.7149549      .  .        

# Replace them, here with the counts rounded to whole numbers
decontXcounts(sce) <- round(decontaminated)
```
