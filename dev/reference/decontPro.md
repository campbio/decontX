# Decontaminate using decontPro

Decontaminate using decontPro

## Usage

``` r
decontPro(filtered_counts, cellType, ...)

# S4 method for class 'SingleCellExperiment'
decontPro(
  filtered_counts,
  cellType,
  deltaSd = 2e-05,
  backgroundSd = 2e-06,
  background = NULL,
  ...,
  iter = 50000,
  seed = 12345,
  verbose = TRUE
)

# S4 method for class 'Seurat'
decontPro(
  filtered_counts,
  cellType,
  deltaSd = 2e-05,
  backgroundSd = 2e-06,
  background = NULL,
  ...,
  iter = 50000,
  seed = 12345,
  verbose = TRUE
)

# S4 method for class 'ANY'
decontPro(
  filtered_counts,
  cellType,
  deltaSd = 2e-05,
  backgroundSd = 2e-06,
  background = NULL,
  ...,
  iter = 50000,
  seed = 12345,
  verbose = TRUE
)
```

## Arguments

- filtered_counts:

  Count matrix NxM (feature x droplet) with only filtered droplets after
  cell calling, with at least 2 ADTs and 2 droplets. The counts must be
  non-negative whole numbers with no NA. If this is a
  SingleCellExperiment or a Seurat object, expect `counts` in the assay
  slot. Split `counts` layers of a Seurat v5 assay are joined first, so
  the droplets follow `Cells()`.

- cellType:

  Vector of length M giving the cell type of each droplet, with no NA.
  Any labels can be used, such as integers, character strings or a
  factor. The rows of `r_est` in the returned parameters follow the
  sorted labels, or a factor's levels with unused levels dropped. Alias:
  `cell_type`.

- ...:

  Only the aliases `cell_type`, `delta_sd`, `background_sd` and
  `ambient_counts`, which can be used in place of `cellType`, `deltaSd`,
  `backgroundSd` and `background`. Giving both names of an argument, or
  any other argument, stops with an error.

- deltaSd:

  Standard deviation of the half-normal prior on how much the ambient
  contamination levels vary around each droplet's mean level. Smaller
  values keep the levels of a droplet closer together. Default 2e-5.
  Alias: `delta_sd`.

- backgroundSd:

  Standard deviation of the half-normal prior on how much the levels of
  the model's background component vary around each ADT's mean level.
  This background is part of the model, not the `background` counts.
  Default 2e-6. Alias: `background_sd`.

- background:

  Count matrix (feature x droplet) of empty droplets, used to estimate
  the ambient ADT profile; without it, the profile comes from
  `filtered_counts`. Only each ADT's total across these droplets (the
  row sums) is used, pooled into one ambient profile, so the droplets
  must be empty. Droplets whose barcodes (column names) are also in
  `filtered_counts` are removed, so the raw matrix with every barcode
  can be given. When either has no column names, nothing is removed,
  with a warning. A warning is also given when no barcode matches but
  `background` has at least a tenth as many droplets as there are cells
  with at least the median cell's total count, as a raw matrix does when
  the two name the same barcodes differently. Barcodes are matched
  across all droplets, so with several samples they must be unique
  across samples, for example with a sample prefix in both. Similar to
  `filtered_counts`, if it is a wrapper object, expect `counts` in the
  assay slot. When both have row names, its rows are matched to the ADTs
  of `filtered_counts` by name: ADTs that aren't in `filtered_counts`
  are dropped, and every ADT of `filtered_counts` must be present.
  Otherwise the rows are matched by position. The ADTs used must have no
  NA or negative counts, and some counts in total. Default NULL. Alias:
  `ambient_counts`.

- iter:

  Maximum number of iterations of Stan's variational inference. The fit
  usually stops earlier, when it converges; each iteration takes longer
  on larger data. Default 50000.

- seed:

  Seed for Stan's random number generator, a whole number from 0 to
  `.Machine$integer.max`. Default 12345. When the labels don't fit the
  data well, for example one label for two cell types whose markers
  differ, the result can depend on the seed, so a fit with a second seed
  is a way to check it.

- verbose:

  Whether to print messages and Stan's progress. With `FALSE`, Stan's
  output is shown only if the fit fails. Default TRUE.

## Value

A list. Each count of `filtered_counts` is split into three parts, which
add up to it:

- decontaminated_counts:

  The native part: the counts from the cell's own proteins. An ADT x
  droplet matrix with the row and column names of `filtered_counts`.

- ambient_counts:

  The ambient part, a matrix like `decontaminated_counts`.

- background_counts:

  The part from the model's background component, a matrix like
  `decontaminated_counts`.

- droplet_fractions:

  The share of each droplet's total count in each part: a droplet x 3
  matrix with the columns `native`, `ambient` and `background`, rows
  named by the column names of `filtered_counts`, if it has them. Each
  row adds up to 1. The `ambient` column is the counterpart of decontX's
  contamination.

- adt_fractions:

  The same shares for each ADT, over all droplets: an ADT x 3 matrix
  with the same columns, rows named by the row names of
  `filtered_counts`, if it has them. An ADT with no counts in any
  droplet gets NaN.

- parameters:

  A list of the model's estimates: `delta_sd` and `background_sd`, the
  values of `deltaSd` and `backgroundSd` used; `r_est`, the native ADT
  profile of each cell type (cell type x ADT, rows named by the
  `cellType` labels, each row summing to 1); `p_est`, the ambient ADT
  profile (one value per ADT, summing to 1, named by the row names of
  the matrix it comes from, if any); `delta_est`, the weight of the
  ambient profile in the non-background part of each ADT in each
  droplet, the native profile getting the rest (ADT x droplet);
  `delta_mean_est`, its mean level in each droplet; `background_est`,
  the background as a proportion of the droplet's total count (ADT x
  droplet); and `background_mean_est`, its mean level for each ADT. The
  ADTs and droplets of these estimates are named by the row and column
  names of `filtered_counts`, if it has them.

## Details

decontPro warns when it removes more than half of all the counts as
ambient or background. This can be right for very contaminated data, but
it can also mean that the fit failed, that `cellType` doesn't fit the
data, or that `deltaSd` or `backgroundSd` is too large. Check such a
result with
[`plotDensity`](https://campbio.github.io/decontX/dev/reference/plotDensity.md)
before using it.

## Examples

``` r
# Simulated counts of 10 ADTs (rows) in 8 droplets (columns)
set.seed(1)
counts <- matrix(rpois(80, lambda = 20), nrow = 10)

# Name the droplets by their barcodes
colnames(counts) <- paste0("cell", 1:8)

# The cell type of each droplet
cellTypes <- c("A", "A", "A", "A", "B", "B", "B", "B")

# Simulated counts of the same 10 ADTs in 8 empty droplets (optional)
emptyDroplets <- matrix(rpois(80, lambda = 2), nrow = 10)
colnames(emptyDroplets) <- paste0("empty", 1:8)

# Decontaminate the counts
out <- decontPro(counts, cellTypes, background = emptyDroplets)
#> Chain 1: ------------------------------------------------------------
#> Chain 1: EXPERIMENTAL ALGORITHM:
#> Chain 1:   This procedure has not been thoroughly tested and may be unstable
#> Chain 1:   or buggy. The interface is subject to change.
#> Chain 1: ------------------------------------------------------------
#> Chain 1: 
#> Chain 1: 
#> Chain 1: 
#> Chain 1: Gradient evaluation took 8.9e-05 seconds
#> Chain 1: 1000 transitions using 10 leapfrog steps per transition would take 0.89 seconds.
#> Chain 1: Adjust your expectations accordingly!
#> Chain 1: 
#> Chain 1: 
#> Chain 1: Begin eta adaptation.
#> Chain 1: Iteration:   1 / 250 [  0%]  (Adaptation)
#> Chain 1: Iteration:  50 / 250 [ 20%]  (Adaptation)
#> Chain 1: Iteration: 100 / 250 [ 40%]  (Adaptation)
#> Chain 1: Iteration: 150 / 250 [ 60%]  (Adaptation)
#> Chain 1: Iteration: 200 / 250 [ 80%]  (Adaptation)
#> Chain 1: Success! Found best value [eta = 1] earlier than expected.
#> Chain 1: 
#> Chain 1: Begin stochastic gradient ascent.
#> Chain 1:   iter             ELBO   delta_ELBO_mean   delta_ELBO_med   notes 
#> Chain 1:    100   -117795412.476             1.000            1.000
#> Chain 1:    200     -1487520.770            39.595           78.189
#> Chain 1:    300       -21918.092            48.685           66.867
#> Chain 1:    400        -2395.135            38.552           66.867
#> Chain 1:    500        -1714.510            30.921            8.151
#> Chain 1:    600        -1060.456            25.870            8.151
#> Chain 1:    700        -1179.089            22.189            1.000
#> Chain 1:    800        -1076.658            19.427            1.000
#> Chain 1:    900        -1128.825            17.274            0.617
#> Chain 1:   1000        -1084.935            15.550            0.617
#> Chain 1:   1100         -981.059            14.146            0.397   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1200         -901.983            12.975            0.397   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1300         -889.548            11.978            0.106   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1400         -898.016            11.123            0.106   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1500        -1102.952            10.394            0.106   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1600         -805.335             9.767            0.186   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1700         -835.056             9.195            0.106   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1800         -744.945             8.691            0.121   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1900         -791.632             8.236            0.106   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2000         -799.995             7.825            0.106   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2100         -770.155             7.454            0.101   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2200         -737.997             7.117            0.101   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2300         -769.052             6.810            0.095   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2400         -726.114             6.528            0.095   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2500         -760.720             6.269            0.088   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2600         -705.677             6.031            0.088   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2700         -684.894             5.809            0.078   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2800         -679.286             5.602            0.078   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2900         -691.009             5.409            0.059   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3000         -677.734             5.229            0.059   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3100         -688.998             5.061            0.059   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3200         -715.927             4.904            0.059   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3300         -682.393             4.757            0.049   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3400         -649.834             4.619            0.050   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3500         -702.833             4.489            0.050   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3600         -636.318             4.367            0.059   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3700         -643.008             4.249            0.050   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3800         -656.538             4.138            0.050   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3900         -629.129             4.033            0.049   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4000         -641.104             3.933            0.049   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4100         -688.073             3.838            0.049   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4200         -667.783             3.748            0.049   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4300         -666.412             3.661            0.046   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4400         -642.987             3.578            0.046   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4500         -649.627             3.499            0.045   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4600         -655.947             3.423            0.045   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4700         -638.676             3.351            0.044   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4800         -638.569             3.281            0.044   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4900         -645.194             3.214            0.044   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   5000         -648.146             3.150            0.044   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   5100         -641.522             3.130            0.040   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   5200         -602.624             1.568            0.040   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   5300         -636.066             0.232            0.040
#> Chain 1:   5400         -615.937             0.069            0.040
#> Chain 1:   5500         -609.000             0.061            0.039
#> Chain 1:   5600         -619.448             0.050            0.038
#> Chain 1:   5700         -623.147             0.048            0.036
#> Chain 1:   5800         -623.114             0.046            0.036
#> Chain 1:   5900         -601.449             0.046            0.036
#> Chain 1:   6000         -608.710             0.045            0.033
#> Chain 1:   6100         -596.959             0.043            0.030
#> Chain 1:   6200         -606.271             0.042            0.030
#> Chain 1:   6300         -616.603             0.042            0.030
#> Chain 1:   6400         -592.105             0.042            0.030
#> Chain 1:   6500         -610.347             0.039            0.030
#> Chain 1:   6600         -588.227             0.033            0.030
#> Chain 1:   6700         -611.330             0.033            0.030
#> Chain 1:   6800         -593.615             0.031            0.030
#> Chain 1:   6900         -612.905             0.030            0.030
#> Chain 1:   7000         -587.202             0.031            0.030
#> Chain 1:   7100         -590.134             0.030            0.030
#> Chain 1:   7200         -592.982             0.030            0.030
#> Chain 1:   7300         -591.308             0.029            0.027
#> Chain 1:   7400         -576.470             0.028            0.026
#> Chain 1:   7500         -602.775             0.028            0.026
#> Chain 1:   7600         -575.782             0.028            0.026
#> Chain 1:   7700         -592.104             0.027            0.026
#> Chain 1:   7800         -591.169             0.027            0.026
#> Chain 1:   7900         -598.174             0.027            0.026
#> Chain 1:   8000         -602.178             0.027            0.026
#> Chain 1:   8100         -589.395             0.027            0.026
#> Chain 1:   8200         -596.625             0.027            0.022
#> Chain 1:   8300         -596.032             0.026            0.021
#> Chain 1:   8400         -577.736             0.025            0.021
#> Chain 1:   8500         -596.167             0.024            0.021
#> Chain 1:   8600         -602.950             0.022            0.020
#> Chain 1:   8700         -580.774             0.023            0.021
#> Chain 1:   8800         -572.718             0.023            0.020
#> Chain 1:   8900         -579.873             0.022            0.019
#> Chain 1:   9000         -575.885             0.022            0.017
#> Chain 1:   9100         -572.998             0.021            0.017
#> Chain 1:   9200         -572.762             0.020            0.015
#> Chain 1:   9300         -586.397             0.021            0.017
#> Chain 1:   9400         -586.792             0.020            0.015
#> Chain 1:   9500         -574.072             0.020            0.017
#> Chain 1:   9600         -578.610             0.020            0.017
#> Chain 1:   9700         -591.737             0.020            0.017
#> Chain 1:   9800         -574.000             0.021            0.017
#> Chain 1:   9900         -577.641             0.021            0.017
#> Chain 1:   10000         -573.105             0.021            0.017
#> Chain 1:   10100         -578.867             0.021            0.017
#> Chain 1:   10200         -582.416             0.019            0.017
#> Chain 1:   10300         -578.648             0.018            0.015
#> Chain 1:   10400         -581.351             0.018            0.014
#> Chain 1:   10500         -566.721             0.018            0.015
#> Chain 1:   10600         -589.934             0.019            0.015
#> Chain 1:   10700         -577.632             0.019            0.017
#> Chain 1:   10800         -584.645             0.019            0.017
#> Chain 1:   10900         -577.800             0.019            0.015
#> Chain 1:   11000         -576.159             0.019            0.015
#> Chain 1:   11100         -563.109             0.019            0.015
#> Chain 1:   11200         -591.401             0.019            0.017
#> Chain 1:   11300         -564.260             0.020            0.021
#> Chain 1:   11400         -566.126             0.019            0.014
#> Chain 1:   11500         -567.653             0.019            0.012
#> Chain 1:   11600         -566.508             0.018            0.012
#> Chain 1:   11700         -565.857             0.017            0.012
#> Chain 1:   11800         -589.573             0.017            0.012
#> Chain 1:   11900         -564.717             0.018            0.012
#> Chain 1:   12000         -573.050             0.017            0.012
#> Chain 1:   12100         -569.225             0.017            0.012
#> Chain 1:   12200         -575.597             0.017            0.012
#> Chain 1:   12300         -570.094             0.017            0.012
#> Chain 1:   12400         -563.382             0.017            0.012
#> Chain 1:   12500         -556.785             0.016            0.012
#> Chain 1:   12600         -559.482             0.016            0.012
#> Chain 1:   12700         -571.860             0.015            0.012
#> Chain 1:   12800         -574.733             0.016            0.012
#> Chain 1:   12900         -563.779             0.016            0.012
#> Chain 1:   13000         -564.067             0.016            0.012
#> Chain 1:   13100         -559.818             0.015            0.012
#> Chain 1:   13200         -579.335             0.016            0.012
#> Chain 1:   13300         -572.996             0.016            0.012
#> Chain 1:   13400         -562.121             0.016            0.012
#> Chain 1:   13500         -567.372             0.015            0.011
#> Chain 1:   13600         -556.569             0.015            0.012
#> Chain 1:   13700         -556.720             0.015            0.011
#> Chain 1:   13800         -572.089             0.015            0.011
#> Chain 1:   13900         -562.701             0.015            0.011
#> Chain 1:   14000         -560.863             0.015            0.011
#> Chain 1:   14100         -556.370             0.015            0.011
#> Chain 1:   14200         -573.760             0.016            0.012
#> Chain 1:   14300         -566.895             0.015            0.012
#> Chain 1:   14400         -557.705             0.016            0.012
#> Chain 1:   14500         -561.352             0.015            0.012
#> Chain 1:   14600         -562.686             0.015            0.012
#> Chain 1:   14700         -558.625             0.015            0.011
#> Chain 1:   14800         -549.378             0.015            0.011
#> Chain 1:   14900         -554.104             0.015            0.011
#> Chain 1:   15000         -555.307             0.015            0.011
#> Chain 1:   15100         -552.531             0.014            0.011
#> Chain 1:   15200         -562.791             0.015            0.012
#> Chain 1:   15300         -554.378             0.015            0.012
#> Chain 1:   15400         -558.318             0.015            0.012
#> Chain 1:   15500         -549.930             0.015            0.012
#> Chain 1:   15600         -556.204             0.014            0.012
#> Chain 1:   15700         -560.128             0.014            0.011
#> Chain 1:   15800         -549.447             0.014            0.011
#> Chain 1:   15900         -552.695             0.014            0.011
#> Chain 1:   16000         -552.207             0.014            0.011
#> Chain 1:   16100         -554.458             0.013            0.011
#> Chain 1:   16200         -552.656             0.013            0.010   MEDIAN ELBO CONVERGED
#> Chain 1: 
#> Chain 1: Drawing a sample of size 2 from the approximate posterior... 
#> Chain 1: COMPLETED.

# The decontaminated counts
decontaminatedCounts <- out$decontaminated_counts

# The share of each droplet's counts that is native, ambient or
# background
out$droplet_fractions
#>          native     ambient  background
#> cell1 0.9861251 0.003686299 0.010188618
#> cell2 0.9870434 0.002696687 0.010259931
#> cell3 0.9847961 0.004925861 0.010278042
#> cell4 0.9876123 0.002299773 0.010087956
#> cell5 0.9842363 0.005687445 0.010076268
#> cell6 0.9863615 0.003756861 0.009881591
#> cell7 0.9835067 0.005954201 0.010539059
#> cell8 0.9836522 0.005979436 0.010368334
```
