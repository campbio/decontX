# Compares today's results with the stored references for this R version,
# fixtures/decontx-refs.rds or fixtures/decontx-refs-r4.7.rds (see
# helper-references.R). The tolerance allows for libm differences between
# platforms; integer parts match exactly.
test_that("the stored references cover every reference path", {
  for (file in c("decontx-refs.rds", "decontx-refs-r4.7.rds")) {
    refs <- readRDS(test_path("fixtures", file))
    expect_setequal(names(refs), names(refPaths))
  }
})

test_that("each R version reads its own references", {
  expect_identical(refFile("4.6.1"), "decontx-refs.rds")
  expect_identical(refFile("4.6.99"), "decontx-refs.rds")
  expect_identical(refFile("4.7.0"), "decontx-refs-r4.7.rds")
  expect_identical(refFile("4.8.0"), "decontx-refs-r4.7.rds")
  expect_identical(refFile(), refFile(getRversion()))
})

test_that("references run with R 4.6 RNG settings, restored afterwards", {
  # Seed first, so that it is restored after the kinds
  withr::local_preserve_seed()
  old <- RNGkind()
  withr::defer(restoreRngKind(old))
  RNGkind("L'Ecuyer-CMRG")
  if (getRversion() >= "4.7.0") {
    do.call(RNGkind, list(binom.kind = "BTPE"))
  }
  set.seed(1)
  before <- RNGkind()
  seedBefore <- .Random.seed

  inRef <- function() {
    localRefRng()
    RNGkind()
  }
  inside <- inRef()
  expect_identical(inside[1:3], c("Mersenne-Twister", "Inversion", "Rejection"))
  if (getRversion() >= "4.7.0") {
    expect_identical(inside[[4]], "Buggy BTPE")
  }
  expect_identical(RNGkind(), before)
  expect_identical(.Random.seed, seedBefore)
})

for (path in names(refPaths)) {
  test_that(paste("results match the stored reference:", path), {
    localRefRng()
    refs <- readRDS(test_path("fixtures", refFile()))
    ref <- refs[[path]]
    res <- refPaths[[path]](refData())
    expect_equal(res, ref, tolerance = 1e-10)

    # Integer parts (cluster labels, iteration counts, simulated counts)
    # must match exactly, type included
    if (is.list(ref) && !is.data.frame(ref)) {
      isInteger <- vapply(ref, is.integer, logical(1))
      expect_identical(res[isInteger], ref[isInteger])
    }
    if (!is.null(ref$estimates)) {
      expect_identical(
        lapply(res$estimates, `[[`, "iteration"),
        lapply(ref$estimates, `[[`, "iteration")
      )
    }
  })
}
