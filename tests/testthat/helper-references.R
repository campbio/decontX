# Reference paths pinned by test-references.R. fixtures/make-refs.R stores
# their output in fixtures/decontx-refs.rds, with a second copy of the few
# paths that differ on R 4.7 in fixtures/decontx-refs-r4.7.rds (see
# loadRefs()), and dev/compare-commits.R runs them on two installed commits.
# Each path takes the shared data from refData() and returns only the parts
# of the result that are pinned.

# The references were made with R 4.6's RNG settings. R 4.7 fixed a bug in
# rbinom(), so simulateContamination() can draw different counts there for the
# same seed (Bioc 3.25). RNGversion("4.6.0") brings back the old rbinom()
# ("Buggy BTPE"), with a warning that is expected here. withr's
# local_rng_version() would do the same, but withr 3.0.3 doesn't restore
# rbinom()'s kind, so it would carry over into later tests; this restores
# every kind and the seed. The seed is restored last, because setting a
# kind re-initializes the generator
localRefRng <- function(.local_envir = parent.frame()) {
  withr::local_preserve_seed(.local_envir = .local_envir)
  old <- RNGkind()
  withr::defer(restoreRngKind(old), envir = .local_envir)
  suppressWarnings(RNGversion("4.6.0"))
  invisible(old)
}

# The stored references. R 4.7 also changed rmultinom() (PR#18693), which
# RNGversion() doesn't undo, so the default simulation splits each cell's
# contamination counts differently across genes there (Bioc 3.25). The paths
# in r47RefPaths therefore have a second reference, made on R 4.7 with the
# same RNG settings, in the "r47" file; every other path has one reference
# for all R versions. If another path starts to differ on R 4.7, add it to
# r47RefPaths and rerun make-refs.R on R 4.7
refFiles <- c(main = "decontx-refs.rds", r47 = "decontx-refs-r4.7.rds")
r47RefPaths <- "simulateDefault"

# The references for an R version: the main file, with the r47RefPaths
# entries taken from the r47 file on R 4.7 and later
loadRefs <- function(rVersion = getRversion(), dir = test_path("fixtures")) {
  refs <- readRDS(file.path(dir, refFiles[["main"]]))
  if (numeric_version(rVersion) >= "4.7.0") {
    refs[r47RefPaths] <- readRDS(file.path(dir, refFiles[["r47"]]))[
      r47RefPaths
    ]
  }
  refs
}

# Sets the kinds that RNGkind() returned, by name: three before R 4.7, four
# from R 4.7 (binom.kind). Restoring a "Buggy" kind warns, which is expected
restoreRngKind <- function(kinds) {
  args <- as.list(kinds)
  names(args) <- c("kind", "normal.kind", "sample.kind", "binom.kind")[
    seq_along(args)
  ]
  suppressWarnings(do.call(RNGkind, args))
  invisible(NULL)
}

# Simulated counts, the contamination counts of a second simulation used as
# the background, and the batch labels shared by every path. Like empty
# droplets, the background holds only ambient counts, far fewer than a cell
# (#134). Smaller simulated totals (NRange) gave different counts on Linux
# x86_64 and macOS arm64, so the default totals are kept
refData <- function() {
  sim <- simulateContamination(C = 100, G = 60, K = 3, seed = 1)
  bgSim <- simulateContamination(C = 40, G = 60, K = 3, seed = 2)
  bg <- bgSim$observedCounts - bgSim$nativeCounts
  rownames(bg) <- rownames(sim$observedCounts)
  colnames(bg) <- paste0("bg_", seq_len(ncol(bg)))
  list(
    sim = sim,
    bg = bg,
    batch = rep(c("A", "B"), each = 50),
    bgBatch = rep(c("A", "B"), each = 20)
  )
}

# The 10 x 8 decontPro fixture, with an ambient matrix for the same ADTs.
# The ambient droplets have fewer counts than the cells, like empty
# droplets (#134)
refProData <- function() {
  withr::with_seed(42, {
    counts <- matrix(sample(1:10, 80, replace = TRUE), nrow = 10, ncol = 8,
      dimnames = list(paste0("g", seq_len(10)), paste0("c", seq_len(8)))
    )
    ambient <- matrix(sample(1:3, 50, replace = TRUE), nrow = 10, ncol = 5,
      dimnames = list(paste0("g", seq_len(10)), paste0("e", seq_len(5)))
    )
  })
  list(counts = counts, ambient = ambient, k = c(1, 1, 2, 2, 3, 3, 4, 4))
}

# The UMAP is left out: with z supplied it doesn't feed the EM, and it
# depends on the platform
refKeep <- function(res) {
  estimates <- lapply(res$estimates, function(e) {
    e[c("theta", "phi", "eta", "delta", "logLikelihood", "iteration")]
  })
  list(
    contamination = res$contamination,
    z = res$z,
    decontXcounts = res$decontXcounts,
    estimates = estimates
  )
}

refRun <- function(d, ...) {
  res <- decontX(d$sim$observedCounts, z = d$sim$z, verbose = FALSE, ...)
  refKeep(res)
}

refPaths <- list(
  single = function(d) refRun(d),
  batched = function(d) refRun(d, batch = d$batch),
  background = function(d) refRun(d, background = d$bg),
  bgBatched = function(d) {
    refRun(d, batch = d$batch, background = d$bg, bgBatch = d$bgBatch)
  },
  fixedDelta = function(d) refRun(d, estimateDelta = FALSE),
  simulateDefault = function(d) simulateContamination(),
  simulateSeed1 = function(d) d$sim,
  markerPercent = function(d) {
    p <- plotDecontXMarkerPercentage(d$sim$observedCounts,
      markers = d$sim$markers, z = d$sim$z
    )
    p$data
  }
)
