# Regenerates the reference outputs that test-references.R compares
# against (see loadRefs() in helper-references.R). Run from the package
# root:
#   Rscript tests/testthat/fixtures/make-refs.R
# On R 4.6 and earlier it rewrites decontx-refs.rds, with every path. On R
# 4.7 and later it rewrites decontx-refs-r4.7.rds, with only the paths in
# r47RefPaths, and reports any other path that no longer matches
# decontx-refs.rds. Rerun it only when a change alters results on purpose,
# on R 4.7 too if an r47RefPaths result changed, and say in the PR which
# references changed and why.
pkgload::load_all(".", quiet = TRUE)
source(file.path("tests", "testthat", "helper-references.R"))

# The references use R 4.6's RNG settings, set by localRefRng() as in
# test-references.R
makeRefs <- function() {
  localRefRng()
  d <- refData()
  lapply(refPaths, function(path) path(d))
}
refs <- makeRefs()
fixtures <- file.path("tests", "testthat", "fixtures")
if (getRversion() >= "4.7.0") {
  main <- readRDS(file.path(fixtures, refFiles[["main"]]))
  shared <- setdiff(names(refPaths), r47RefPaths)
  differ <- shared[!vapply(shared, function(path) {
    isTRUE(all.equal(refs[[path]], main[[path]], tolerance = 1e-10))
  }, logical(1))]
  if (length(differ) > 0) {
    warning(
      "These paths don't match ", refFiles[["main"]], " on this R: ",
      paste(differ, collapse = ", "), ". Regenerate it on R 4.6, or add ",
      "them to r47RefPaths if they differ only on R 4.7."
    )
  }
  file <- refFiles[["r47"]]
  refs <- refs[r47RefPaths]
} else {
  file <- refFiles[["main"]]
}
saveRDS(refs, file.path(fixtures, file), compress = "xz")
message(
  "Wrote ", file, ". If ", paste(r47RefPaths, collapse = ", "),
  " changed, run this on ", if (getRversion() >= "4.7.0") "R 4.6" else
    "R 4.7 or later", " too."
)
