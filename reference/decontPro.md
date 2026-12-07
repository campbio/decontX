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
  must be empty: remove the called cells of `filtered_counts` first.
  Similar to `filtered_counts`, if it is a wrapper object, expect
  `counts` in the assay slot. When both have row names, its rows are
  matched to the ADTs of `filtered_counts` by name: ADTs that aren't in
  `filtered_counts` are dropped, and every ADT of `filtered_counts` must
  be present. Otherwise the rows are matched by position. The ADTs used
  must have no NA or negative counts. Default NULL. Alias:
  `ambient_counts`.

- iter:

  Maximum number of iterations of Stan's variational inference. The fit
  usually stops earlier, when it converges; each iteration takes longer
  on larger data. Default 50000.

- seed:

  Seed for Stan's random number generator, a whole number from 0 to
  `.Machine$integer.max`. Default 12345.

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
  droplet); and `background_mean_est`, its mean level for each ADT.
  Except for `p_est` and the rows of `r_est`, these have no names: their
  ADTs and droplets follow the rows and columns of `filtered_counts`.

## Examples

``` r
# Simulated counts of 10 ADTs (rows) in 8 droplets (columns)
set.seed(1)
counts <- matrix(rpois(80, lambda = 20), nrow = 10)

# The cell type of each droplet
cellTypes <- c("A", "A", "A", "A", "B", "B", "B", "B")

# Simulated counts of the same 10 ADTs in 8 empty droplets (optional)
emptyDroplets <- matrix(rpois(80, lambda = 2), nrow = 10)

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
#> Chain 1: Gradient evaluation took 8.5e-05 seconds
#> Chain 1: 1000 transitions using 10 leapfrog steps per transition would take 0.85 seconds.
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
#> Chain 1:    100  -4992173890.507             1.000            1.000
#> Chain 1:    200    -63748881.695            39.155           77.310
#> Chain 1:    300      -902090.574            49.326           69.668
#> Chain 1:    400       -13418.140            53.552           69.668
#> Chain 1:    500        -1998.429            43.984           66.229
#> Chain 1:    600        -1415.213            36.722           66.229
#> Chain 1:    700        -1327.334            31.486            5.714
#> Chain 1:    800        -1581.940            27.570            5.714
#> Chain 1:    900        -1277.135            24.533            1.000
#> Chain 1:   1000        -1282.188            22.080            1.000
#> Chain 1:   1100        -1165.542            20.082            0.412   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1200        -1118.515            18.412            0.412   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1300        -1130.277            16.997            0.239   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1400        -1216.189            15.788            0.239   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1500         -867.731            14.762            0.239   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1600         -973.618            13.846            0.239   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1700         -874.971            13.038            0.161   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1800         -970.457            12.319            0.161   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   1900         -833.749            11.680            0.161   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2000         -931.920            11.101            0.161   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2100         -952.201            10.573            0.113   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2200         -832.968            10.099            0.143   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2300         -726.622             9.666            0.143   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2400         -907.117             9.272            0.146   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2500         -747.513             8.910            0.146   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2600         -794.525             8.569            0.146   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2700         -789.763             8.252            0.143   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2800         -728.210             7.960            0.143   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   2900         -756.100             7.687            0.113   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3000         -788.570             7.432            0.113   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3100         -843.845             7.195            0.109   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3200         -758.441             6.973            0.113   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3300         -784.667             6.763            0.109   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3400         -783.355             6.564            0.109   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3500         -682.883             6.381            0.109   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3600         -720.869             6.205            0.109   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3700         -717.817             6.037            0.105   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3800         -763.784             5.880            0.105   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   3900         -716.964             5.731            0.100   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4000         -678.567             5.589            0.100   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4100         -690.876             5.453            0.098   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4200         -711.852             5.324            0.098   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4300         -685.663             5.201            0.085   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4400         -696.185             5.083            0.085   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4500         -648.485             4.972            0.074   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4600         -685.806             4.865            0.074   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4700         -665.249             4.762            0.071   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4800         -730.713             4.665            0.074   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   4900         -675.867             4.571            0.074   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   5000         -710.912             4.481            0.074   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   5100         -663.903             4.462            0.071   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   5200         -693.602             2.917            0.071   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   5300         -694.977             1.524            0.066   MAY BE DIVERGING... INSPECT ELBO
#> Chain 1:   5400         -707.750             0.199            0.066
#> Chain 1:   5500         -671.896             0.086            0.065
#> Chain 1:   5600         -644.908             0.079            0.060
#> Chain 1:   5700         -621.662             0.078            0.059
#> Chain 1:   5800         -698.826             0.077            0.059
#> Chain 1:   5900         -675.530             0.073            0.057
#> Chain 1:   6000         -639.026             0.074            0.057
#> Chain 1:   6100         -655.763             0.073            0.057
#> Chain 1:   6200         -640.906             0.072            0.057
#> Chain 1:   6300         -683.443             0.073            0.057
#> Chain 1:   6400         -667.452             0.072            0.057
#> Chain 1:   6500         -638.005             0.065            0.054
#> Chain 1:   6600         -659.619             0.064            0.053
#> Chain 1:   6700         -646.157             0.062            0.053
#> Chain 1:   6800         -617.024             0.061            0.049
#> Chain 1:   6900         -645.909             0.059            0.047
#> Chain 1:   7000         -620.882             0.057            0.046
#> Chain 1:   7100         -621.766             0.057            0.046
#> Chain 1:   7200         -614.785             0.054            0.045
#> Chain 1:   7300         -619.187             0.051            0.043
#> Chain 1:   7400         -642.445             0.048            0.042
#> Chain 1:   7500         -611.795             0.045            0.042
#> Chain 1:   7600         -602.499             0.044            0.041
#> Chain 1:   7700         -646.777             0.045            0.042
#> Chain 1:   7800         -617.656             0.045            0.042
#> Chain 1:   7900         -611.546             0.044            0.042
#> Chain 1:   8000         -607.014             0.043            0.042
#> Chain 1:   8100         -627.047             0.043            0.040
#> Chain 1:   8200         -621.925             0.041            0.038
#> Chain 1:   8300         -611.397             0.040            0.038
#> Chain 1:   8400         -605.398             0.040            0.038
#> Chain 1:   8500         -609.048             0.038            0.037
#> Chain 1:   8600         -660.411             0.038            0.037
#> Chain 1:   8700         -611.174             0.040            0.038
#> Chain 1:   8800         -601.110             0.039            0.037
#> Chain 1:   8900         -615.633             0.038            0.036
#> Chain 1:   9000         -602.695             0.037            0.034
#> Chain 1:   9100         -595.688             0.037            0.034
#> Chain 1:   9200         -606.963             0.037            0.034
#> Chain 1:   9300         -608.649             0.036            0.033
#> Chain 1:   9400         -584.090             0.037            0.034
#> Chain 1:   9500         -587.580             0.035            0.033
#> Chain 1:   9600         -604.815             0.035            0.032
#> Chain 1:   9700         -606.051             0.034            0.032
#> Chain 1:   9800         -580.280             0.033            0.032
#> Chain 1:   9900         -609.933             0.033            0.032
#> Chain 1:   10000         -574.708             0.033            0.032
#> Chain 1:   10100         -612.886             0.033            0.032
#> Chain 1:   10200         -601.076             0.032            0.028
#> Chain 1:   10300         -585.056             0.033            0.028
#> Chain 1:   10400         -598.036             0.033            0.028
#> Chain 1:   10500         -591.582             0.032            0.027
#> Chain 1:   10600         -602.012             0.032            0.026
#> Chain 1:   10700         -568.291             0.032            0.026
#> Chain 1:   10800         -618.910             0.031            0.026
#> Chain 1:   10900         -599.558             0.031            0.026
#> Chain 1:   11000         -596.702             0.030            0.024
#> Chain 1:   11100         -616.340             0.030            0.024
#> Chain 1:   11200         -586.589             0.031            0.027
#> Chain 1:   11300         -569.926             0.030            0.027
#> Chain 1:   11400         -588.275             0.031            0.028
#> Chain 1:   11500         -567.308             0.030            0.028
#> Chain 1:   11600         -604.481             0.031            0.028
#> Chain 1:   11700         -576.144             0.031            0.029
#> Chain 1:   11800         -607.316             0.032            0.029
#> Chain 1:   11900         -570.662             0.032            0.029
#> Chain 1:   12000         -607.165             0.032            0.029
#> Chain 1:   12100         -593.812             0.033            0.029
#> Chain 1:   12200         -574.805             0.033            0.031
#> Chain 1:   12300         -599.714             0.034            0.032
#> Chain 1:   12400         -589.775             0.034            0.031
#> Chain 1:   12500         -572.366             0.033            0.030
#> Chain 1:   12600         -599.965             0.034            0.031
#> Chain 1:   12700         -605.100             0.033            0.030
#> Chain 1:   12800         -580.534             0.032            0.030
#> Chain 1:   12900         -580.050             0.032            0.030
#> Chain 1:   13000         -568.222             0.033            0.030
#> Chain 1:   13100         -567.731             0.032            0.029
#> Chain 1:   13200         -580.829             0.032            0.029
#> Chain 1:   13300         -572.846             0.032            0.029
#> Chain 1:   13400         -566.516             0.032            0.029
#> Chain 1:   13500         -582.821             0.033            0.029
#> Chain 1:   13600         -580.453             0.031            0.028
#> Chain 1:   13700         -574.408             0.030            0.028
#> Chain 1:   13800         -613.537             0.031            0.028
#> Chain 1:   13900         -597.135             0.031            0.028
#> Chain 1:   14000         -596.493             0.030            0.028
#> Chain 1:   14100         -577.582             0.031            0.029
#> Chain 1:   14200         -605.795             0.031            0.030
#> Chain 1:   14300         -574.905             0.032            0.031
#> Chain 1:   14400         -577.407             0.032            0.030
#> Chain 1:   14500         -577.346             0.031            0.030
#> Chain 1:   14600         -580.607             0.031            0.030
#> Chain 1:   14700         -563.126             0.032            0.031
#> Chain 1:   14800         -580.355             0.031            0.030
#> Chain 1:   14900         -570.212             0.031            0.030
#> Chain 1:   15000         -578.147             0.030            0.029
#> Chain 1:   15100         -567.803             0.029            0.028
#> Chain 1:   15200         -565.134             0.029            0.028
#> Chain 1:   15300         -571.193             0.028            0.028
#> Chain 1:   15400         -575.298             0.028            0.028
#> Chain 1:   15500         -559.636             0.028            0.028
#> Chain 1:   15600         -571.234             0.028            0.028
#> Chain 1:   15700         -565.884             0.027            0.028
#> Chain 1:   15800         -604.963             0.027            0.028
#> Chain 1:   15900         -560.078             0.028            0.028
#> Chain 1:   16000         -574.599             0.028            0.028
#> Chain 1:   16100         -558.866             0.028            0.028
#> Chain 1:   16200         -581.398             0.028            0.028
#> Chain 1:   16300         -577.925             0.028            0.027
#> Chain 1:   16400         -572.082             0.027            0.025
#> Chain 1:   16500         -571.326             0.026            0.023
#> Chain 1:   16600         -569.615             0.025            0.022
#> Chain 1:   16700         -576.890             0.025            0.021
#> Chain 1:   16800         -608.335             0.025            0.021
#> Chain 1:   16900         -565.210             0.025            0.021
#> Chain 1:   17000         -582.281             0.024            0.021
#> Chain 1:   17100         -582.196             0.024            0.020
#> Chain 1:   17200         -569.969             0.023            0.020
#> Chain 1:   17300         -563.881             0.023            0.018
#> Chain 1:   17400         -557.082             0.023            0.018
#> Chain 1:   17500         -570.977             0.023            0.018
#> Chain 1:   17600         -556.628             0.022            0.018
#> Chain 1:   17700         -581.910             0.023            0.020
#> Chain 1:   17800         -558.909             0.023            0.020
#> Chain 1:   17900         -561.731             0.023            0.020
#> Chain 1:   18000         -570.135             0.023            0.018
#> Chain 1:   18100         -556.930             0.023            0.020
#> Chain 1:   18200         -554.095             0.023            0.018
#> Chain 1:   18300         -555.645             0.023            0.018
#> Chain 1:   18400         -559.147             0.023            0.018
#> Chain 1:   18500         -592.595             0.023            0.018
#> Chain 1:   18600         -556.286             0.024            0.020
#> Chain 1:   18700         -570.540             0.025            0.021
#> Chain 1:   18800         -566.827             0.024            0.020
#> Chain 1:   18900         -577.542             0.023            0.019
#> Chain 1:   19000         -560.627             0.024            0.020
#> Chain 1:   19100         -562.159             0.023            0.019
#> Chain 1:   19200         -563.506             0.023            0.018
#> Chain 1:   19300         -568.663             0.022            0.018
#> Chain 1:   19400         -573.736             0.022            0.018
#> Chain 1:   19500         -552.137             0.022            0.018
#> Chain 1:   19600         -573.093             0.023            0.019
#> Chain 1:   19700         -558.312             0.023            0.019
#> Chain 1:   19800         -549.462             0.023            0.018
#> Chain 1:   19900         -554.519             0.023            0.018
#> Chain 1:   20000         -559.981             0.022            0.018
#> Chain 1:   20100         -558.710             0.022            0.016
#> Chain 1:   20200         -562.167             0.022            0.016
#> Chain 1:   20300         -558.831             0.022            0.016
#> Chain 1:   20400         -580.947             0.023            0.019
#> Chain 1:   20500         -552.477             0.023            0.019
#> Chain 1:   20600         -549.753             0.023            0.016
#> Chain 1:   20700         -552.957             0.023            0.016
#> Chain 1:   20800         -572.016             0.022            0.016
#> Chain 1:   20900         -564.505             0.021            0.015
#> Chain 1:   21000         -564.551             0.020            0.013
#> Chain 1:   21100         -560.230             0.020            0.013
#> Chain 1:   21200         -559.668             0.019            0.012
#> Chain 1:   21300         -561.837             0.019            0.012
#> Chain 1:   21400         -559.487             0.019            0.012
#> Chain 1:   21500         -552.051             0.019            0.013
#> Chain 1:   21600         -553.300             0.019            0.013
#> Chain 1:   21700         -561.423             0.019            0.013
#> Chain 1:   21800         -562.023             0.018            0.012
#> Chain 1:   21900         -568.917             0.017            0.012
#> Chain 1:   22000         -554.651             0.017            0.012
#> Chain 1:   22100         -555.958             0.017            0.012
#> Chain 1:   22200         -570.393             0.017            0.012
#> Chain 1:   22300         -551.467             0.018            0.012
#> Chain 1:   22400         -566.548             0.018            0.013
#> Chain 1:   22500         -555.535             0.018            0.013
#> Chain 1:   22600         -546.980             0.018            0.013
#> Chain 1:   22700         -554.123             0.017            0.013
#> Chain 1:   22800         -552.569             0.016            0.012
#> Chain 1:   22900         -547.613             0.016            0.012
#> Chain 1:   23000         -561.717             0.016            0.012
#> Chain 1:   23100         -551.215             0.016            0.012
#> Chain 1:   23200         -542.643             0.017            0.013
#> Chain 1:   23300         -561.283             0.017            0.013
#> Chain 1:   23400         -554.812             0.017            0.013
#> Chain 1:   23500         -544.744             0.017            0.013
#> Chain 1:   23600         -562.458             0.016            0.013
#> Chain 1:   23700         -551.419             0.016            0.013
#> Chain 1:   23800         -552.309             0.016            0.013
#> Chain 1:   23900         -554.144             0.015            0.013
#> Chain 1:   24000         -549.746             0.015            0.012
#> Chain 1:   24100         -554.403             0.015            0.012
#> Chain 1:   24200         -552.392             0.015            0.012
#> Chain 1:   24300         -542.734             0.015            0.013
#> Chain 1:   24400         -546.362             0.015            0.013
#> Chain 1:   24500         -556.506             0.015            0.013
#> Chain 1:   24600         -558.926             0.014            0.012
#> Chain 1:   24700         -555.719             0.014            0.012
#> Chain 1:   24800         -552.391             0.013            0.010   MEDIAN ELBO CONVERGED
#> Chain 1: 
#> Chain 1: Drawing a sample of size 2 from the approximate posterior... 
#> Chain 1: COMPLETED.

# The decontaminated counts
decontaminatedCounts <- out$decontaminated_counts
```
