# Agent Log

Append-only log of automated / agent-run maintenance passes on decontX —
primarily the periodic dependency & deprecation audit described in
`dev/AUDIT.md`. Newest entry first.

Each entry records: the date, the tool versions used, findings grouped as
**errors / warnings / deprecations / drift**, and the list of issues (and
ADRs) opened. Full write-ups of large reviews live in `dev/audits/`; this
file is the running index of when each pass happened and what came out of
it.

<!-- Template for a new entry (copy above the previous one):

## YYYY-MM-DD — <short title>

- **Tools:** R x.y.z, BiocCheck x.y.z, BiocManager::valid(), lifecycle ...
- **Errors:** ...
- **Warnings:** ...
- **Deprecations:** ...
- **Drift:** ...
- **Issues/ADRs opened:** #NN, ADR-XXXX ...
- **Full write-up:** dev/audits/YYYY-MM-...md (if any)

-->

## 2026-12-29 — Bioconductor 3.25 devel-cycle audit

- **Tools:** decontX 1.13.5 (b213a06). R-devel 4.7 (r91052) with the
  Bioc 3.25 library made valid by `BiocManager::valid()`, with a
  scratch library holding DelayedArray 0.41.2 from GitHub ahead of it
  on the library path (that setup loads 0.41.2; the Bioc repo still
  serves 0.41.0, the builders run 0.41.1 or later). BiocCheck
  1.51.10, rstan 2.39.1, StanHeaders 2.39.2, scrapper 1.9.2, Rcpp
  1.1.2. Also R 4.6.1 with rstan 2.39.1 and StanHeaders 2.39.2 in a
  scratch library over the local 3.24 library. Upstream NEWS read from
  Bioconductor, CRAN and GitHub.
- **Errors:** none in decontX. On R-devel, `R CMD build` and
  `R CMD check` are OK. The Bioc 3.25 report of 2026-12-28 shows 1.13.5
  OK on nebbiolo1. Its other errors are not decontX's: kjohnson3
  (macOS) lacks MCMCprecision, rstan, scrapper, SeuratObject, RcppEigen
  and StanHeaders; kunpeng2 last built 1.13.3 (2026-12-24), which still
  called `DelayedArray::colsum()`; singleCellTK fails on all three
  builders through its own dependencies.
- **Warnings:** BiocCheck flags `src/stanExports_shrinkage.o` as over
  5MB. That object comes from BiocCheck's own install in its temporary
  copy: the tarball (2.8 MB) contains no object files. The seven
  NOTEs are the declined or expected ones from #57 (R version,
  function length, lines over 80 characters in generated files), the
  2-space indentation (`.lintr`), `sapply()` in the generated
  `R/stanmodels.R`, a suggested ATACSeq biocView that doesn't apply,
  and the bioc-devel mailing-list subscription BiocCheck can't verify.
- **Stan toolchain:** rstan 2.39.1 (CRAN 2026-12-13, so release users
  of 1.12.1 get it too). The regenerated Stan exports are identical
  to the committed ones, all 860 tests pass with no warnings, and
  `dev/check-decontpro-fit.R` removes 14.6% (ELBO -311,103; truth
  18.0%), against 14.9% (ELBO -312,180) with rstan 2.32.7.
- **Deprecations:**
  - R trunk asks for `forceSymbols = TRUE` (a NOTE in the GitHub
    bioc-devel job, not yet on the Bioc builders). `useDynLib(...,
    .forceSymbols = TRUE)` stops the install on R 4.6 and on the
    builders' R-devel ("no such symbol TRUE"), and calling
    `R_forceSymbols()` with Rcpp 1.1.2 breaks loading the Stan module.
    Rcpp 1.1.3 generates the call (RcppCore/Rcpp#1539): once it is on
    CRAN, require `Rcpp (>= 1.1.3)` and regenerate `RcppExports.cpp`.
  - `DelayedArray::type()` (`R/decon.R`) and `DelayedArray::rowsum()`
    (`R/plot_decontx.R`) still work only because DelayedArray exports
    these generics through `exportMethods()`; they belong to
    BiocGenerics and S4Arrays. scrapper moved to the owning packages on
    2026-12-22.
  - `scater::calculateUMAP(exprs_values = )` in the `legacyInit` path
    (`R/decon.R`) is the pre-1.28 name of `assay.type`, still accepted
    by scater 1.43.0.
  - Nothing else relevant in Matrix, ggplot2, Seurat/SeuratObject,
    SummarizedExperiment, SingleCellExperiment, S4Vectors, dbscan,
    RcppEigen (Eigen 5), BH, rstantools or R-devel NEWS.
- **Drift:** in `R/celda_functions.R`, `.rdirichlet()` and
  `retrieveFeatureIndex()` match celda devel (aecf7d2).
  `.logMessages()` differs on purpose: it writes the log file with
  `write()` instead of `cat()`, with the same text (#76,
  `dev/plans/2026-11-04-core-decomposition.md`). celda's 3.25 check
  fails on its own best-chain test, already fixed on celda's GitHub
  devel (celda#536, celda#537) but not yet pushed to Bioconductor. The
  local R 4.6 "3.24" library holds pre-release builds (for example
  DelayedArray 0.39.8), not the 3.24 releases.
- **Local environment:** the clone's untracked `.Renviron` now picks the
  library by R version (`~/Library/R/arm64/%v/bioc`, a symlink to
  `bioc-3.24` under 4.6 and `bioc-3.25` under 4.7).
- **Issues/ADRs opened:** #171 (forceSymbols, waits for Rcpp 1.1.3)
  and #172 (`type()`/`rowsum()` from their own packages, scater's
  `assay.type`), 2026-12-29. No ADR.

## 2026-10-27 — Deep review (Phase 0)

- **Tools:** R 4.6.1, local Bioc 3.23 (release) library, BiocCheck
  1.48.1, covr, lintr, bench/profvis via `dev/bench/bench-decontx.R`
  (installed -O2 builds); ExperimentSubset 1.23.16 (PR #54 branch),
  anndataR 1.2.2, SeuratObject 5.4.0 in scratch libraries.
- **Scope:** the Phase 0 review of the 2026-10-18 plan: baseline, status
  of the 2026-09 findings, and eight areas (R bugs, compiled code,
  tests, code quality, speed and memory, object coupling, docs,
  issue-driven methods checks), run as sequential subagents.
- **Errors:** none (`make check` OK, devel CI green).
- **Warnings:** two test warnings (#55, Seurat coercion); BiocCheck
  ERROR and WARNING are environmental.
- **Deprecations:** `Eigen::MappedSparseMatrix` (D2-10); scater
  normalization functions used by `legacyInit` (warnings shown, no
  change).
- **Drift:** local library is Bioc 3.23 while the package targets 3.24;
  a devel library is set up before Phase I.
- **Outcome:** no P0; 11 P1 bugs, mostly silent input-handling failures;
  coverage 74%; initialization is about 90% of large runs.
- **Issues/ADRs opened:** campbio/ExperimentSubset #2-#5 (2026-10-19)
  and #57-#59 (2026-10-27). decontX issues, replies and ADR-0004 to
  ADR-0007 are proposed in the audit, which the maintainer approved on
  2026-10-27 with a pkgdown development site added. On 2026-10-29:
  issues #65-#84 opened; replies posted on #40, #43, #44, #46, #39 and
  #56 (#40, #46, #39 and #56 closed); ADR-0004 to ADR-0007 committed as
  Proposed stubs.
- **Full write-up:** `dev/audits/2026-10-deep-review.md` (evidence in
  `dev/audits/2026-10-review-drafts.md`); `dev/ROADMAP.md` rewritten.

## 2026-09-21 — Comprehensive engineering review

- **Tools:** R 4.5, BiocCheck (Bioc devel container), `BiocManager::valid()`,
  r-lib lifecycle review, lintr.
- **Scope:** full engineering + targeted method checks (not a pure
  dependency audit); run as sequential subagents per dimension.
- **Outcome:** findings triaged into waves in `dev/ROADMAP.md`; structural
  items flagged as ADR proposals.
- **Full write-up:** `dev/audits/2026-09-comprehensive-review.md`
  (companion drafts in `dev/audits/2026-09-review-drafts.md`).
