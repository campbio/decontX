# Checks that decontPro's fit on a large ADT panel is sane (ADR-0011).
#
# Stan 2.37 changed its built-in simplex transform, which moved decontPro's
# variational fit on large panels from about 15% of the counts removed to
# about 96% (#153). The model now writes its own transform, but a future
# Stan could change another one. Run this script before each Bioconductor
# release and after any change to the Stan toolchain (rstan, StanHeaders)
# or to inst/stan/shrinkage.stan. One fit takes 2 to 3 minutes.
#
# Usage, from the repository root:
#   Rscript dev/check-decontpro-fit.R             # the installed decontX
#   Rscript dev/check-decontpro-fit.R <library>   # decontX from <library>
#
# The data are simulated here, with a fixed seed: 184 ADTs, 9 cell types,
# 800 cells of about 1000 counts, and 50,000 empty droplets, like the
# panel in #153. 18% of the counts are contamination. The script stops
# with an error when the share removed leaves 10% to 25%.
#
# Results when ADR-0011 was written (macOS arm64, R 4.6.1, rstan 2.32.7):
#   decontX 1.10.0 (Stan 2.32)                     15.2%  ELBO -312,120
#   decontX 1.12.0 (Stan 2.39, ILR simplex)        95.7%  ELBO -1,858,785
#   1.11.42 with the stick-breaking model          14.9%  ELBO -312,180

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) > 0) args[[1]] else NULL
suppressPackageStartupMessages(library(decontX, lib.loc = lib))

# The simulation. Keep the order of the random draws: the numbers above
# depend on it.
set.seed(2026)
N <- 184
K <- 9
M <- 800
# Native profiles: a lognormal baseline with 12 markers per cell type
r <- matrix(rlnorm(K * N, 0, 1), K, N)
for (k in seq_len(K)) {
  markers <- sample(N, 12)
  r[k, markers] <- r[k, markers] * runif(12, 30, 150)
}
r <- r / rowSums(r)
cellType <- sample(seq_len(K), M, replace = TRUE,
  prob = c(0.25, 0.2, 0.15, 0.1, 0.1, 0.08, 0.06, 0.04, 0.02)
)
# The ambient profile: the cells' mean profile with some noise
p <- colMeans(r[cellType, ]) * rlnorm(N, 0, 0.3)
p <- p / sum(p)
total <- round(rlnorm(M, log(1000), 0.5))
delta <- pmin(rbeta(M, 3, 17), 0.9) # about 15% ambient
bg <- 0.03 # 3% background, spread evenly over the ADTs
nativeRate <- t(r[cellType, ]) * rep((1 - delta) * (1 - bg), each = N)
ambientRate <- p %o% (delta * (1 - bg))
native <- matrix(rpois(N * M, nativeRate * rep(total, each = N)), N)
ambient <- matrix(rpois(N * M, ambientRate * rep(total, each = N)), N)
background <- matrix(rpois(N * M, bg * rep(total, each = N) / N), N)
counts <- native + ambient + background
dimnames(counts) <- list(paste0("ADT", seq_len(N)), paste0("cell", seq_len(M)))
# decontPro uses only the empty droplets' total for each ADT
emptyTotal <- rpois(50000, 8) + 1
empty <- Matrix::Matrix(
  stats::rmultinom(1, sum(emptyTotal), p)[, 1] %o%
    (emptyTotal / sum(emptyTotal)),
  sparse = TRUE
)
empty <- round(empty)
dimnames(empty) <- list(rownames(counts), paste0("empty", seq_len(50000)))

# The fit, with decontPro's defaults. Stan's output is kept to read the
# final ELBO from, and printed in full if the fit fails.
message("Fitting decontPro; this takes 2 to 3 minutes.")
start <- Sys.time()
stanOutput <- utils::capture.output(
  fit <- tryCatch(
    decontPro(counts, cellType, ambient_counts = empty),
    error = function(e) e
  )
)
if (inherits(fit, "error")) {
  writeLines(stanOutput)
  stop(fit)
}
seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
elbo <- grep("CONVERGED", stanOutput, value = TRUE)
elbo <- if (length(elbo) > 0) {
  trimws(utils::tail(elbo, 1))
} else {
  "none; Stan stopped without converging"
}

share <- function(x) 100 * sum(x) / sum(counts)
removed <- 100 - share(fit$decontaminated_counts)
cat(sprintf(
  paste0(
    "decontX %s, rstan %s, StanHeaders %s\n",
    "removed %.1f%% (ambient %.1f%%, background %.1f%%; true %.1f%%) ",
    "in %.0f s\nlast ELBO line: %s\n"
  ),
  utils::packageVersion("decontX", lib.loc = lib),
  utils::packageVersion("rstan"), utils::packageVersion("StanHeaders"),
  removed, share(fit$ambient_counts), share(fit$background_counts),
  share(ambient + background), seconds, elbo
))
if (removed < 10 || removed > 25) {
  stop(
    "decontPro removed ", round(removed, 1), "% of the counts, outside ",
    "10% to 25%. See ADR-0011 before releasing."
  )
}
