# Regenerates the reference outputs that test-references.R compares
# against, in the file for the R running it (refFile() in
# helper-references.R): decontx-refs.rds on R 4.6 and earlier,
# decontx-refs-r4.7.rds on R 4.7 and later. Run from the package root:
#   Rscript tests/testthat/fixtures/make-refs.R
# Rerun it only when a change alters results on purpose, on both R versions,
# and say in the PR which references changed and why.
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
saveRDS(refs, file.path("tests", "testthat", "fixtures", refFile()),
  compress = "xz"
)
