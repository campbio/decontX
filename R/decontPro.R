#' Decontaminate using decontPro
#'
#' @name decontPro
#'
#' @param filtered_counts Count matrix NxM (feature x droplet) with only
#' filtered droplets after cell calling, with at least 2 ADTs and 2
#' droplets. The counts must be non-negative whole numbers with no NA.
#' If this is a \linkS4class[SingleCellExperiment]{SingleCellExperiment} or a
#' \linkS4class[SeuratObject]{Seurat} object,
#' expect \code{counts} in the assay slot. Split \code{counts} layers of a
#' Seurat v5 assay are joined first, so the droplets follow
#' \code{Cells()}.
#' @param cellType Vector of length M giving the cell type of each droplet,
#' with no NA. Any labels can be used, such as integers, character strings
#' or a factor. The rows of \code{r_est} in the returned parameters follow
#' the sorted labels, or a factor's levels with unused levels dropped.
#' Alias: \code{cell_type}.
#' @param deltaSd Standard deviation of the half-normal prior on how much
#' the ambient contamination levels vary around each droplet's mean level.
#' Smaller values keep the levels of a droplet closer together. Default
#' 2e-5. Alias: \code{delta_sd}.
#' @param backgroundSd Standard deviation of the half-normal prior on how
#' much the levels of the model's background component vary around each
#' ADT's mean level. This background is part of the model, not the
#' \code{background} counts. Default 2e-6. Alias: \code{background_sd}.
#' @param background Count matrix (feature x droplet) of empty droplets,
#' used to estimate the ambient ADT profile; without it, the profile comes
#' from \code{filtered_counts}. Only each ADT's total across these droplets
#' (the row sums) is used, pooled into one ambient profile, so the droplets
#' must be empty. Droplets whose barcodes (column names) are also in
#' \code{filtered_counts} are removed, so the raw matrix with every barcode
#' can be given. When either has no column names, nothing is removed, with
#' a warning. A warning is also given when no barcode matches but
#' \code{background} has at least a tenth as many droplets as there are
#' cells with at least the median cell's total count, as a raw matrix does
#' when the two name the same barcodes differently.
#' Barcodes are matched across all droplets, so with several samples they
#' must be unique across samples, for example with a sample prefix in both.
#' Similar to \code{filtered_counts}, if it is a wrapper object, expect
#' \code{counts} in the assay slot. When both have row names, its rows are
#' matched to the ADTs of
#' \code{filtered_counts} by name: ADTs that aren't in
#' \code{filtered_counts} are dropped, and every ADT of
#' \code{filtered_counts} must be present. Otherwise the rows are matched
#' by position. The ADTs used must have no NA or negative counts, and some
#' counts in total.
#' Default NULL. Alias: \code{ambient_counts}.
#' @param ... Only the aliases \code{cell_type}, \code{delta_sd},
#' \code{background_sd} and \code{ambient_counts}, which can be used in
#' place of \code{cellType}, \code{deltaSd}, \code{backgroundSd} and
#' \code{background}. Giving both names of an argument, or any other
#' argument, stops with an error.
#' @param iter Maximum number of iterations of Stan's variational
#' inference. The fit usually stops earlier, when it converges; each
#' iteration takes longer on larger data. Default 50000.
#' @param seed Seed for Stan's random number generator, a whole number
#' from 0 to \code{.Machine$integer.max}. Default 12345. When the labels
#' don't fit the data well, for example one label for two cell types
#' whose markers differ, the result can depend on the seed, so a fit with
#' a second seed is a way to check it.
#' @param verbose Whether to print messages and Stan's progress. With
#' \code{FALSE}, Stan's output is shown only if the fit fails. Default TRUE.
#'
#' @details decontPro warns when it removes more than half of all the
#' counts as ambient or background. This can be right for very contaminated
#' data, but it can also mean that the fit failed, that \code{cellType}
#' doesn't fit the data, or that \code{deltaSd} or \code{backgroundSd} is
#' too large. Check such a result with \code{\link{plotDensity}} before
#' using it.
#'
#' @return A list. Each count of \code{filtered_counts} is split into three
#' parts, which add up to it:
#' \describe{
#'   \item{decontaminated_counts}{The native part: the counts from the
#'   cell's own proteins. An ADT x droplet matrix with the row and column
#'   names of \code{filtered_counts}.}
#'   \item{ambient_counts}{The ambient part, a matrix like
#'   \code{decontaminated_counts}.}
#'   \item{background_counts}{The part from the model's background
#'   component, a matrix like \code{decontaminated_counts}.}
#'   \item{droplet_fractions}{The share of each droplet's total count in
#'   each part: a droplet x 3 matrix with the columns \code{native},
#'   \code{ambient} and \code{background}, rows named by the column
#'   names of \code{filtered_counts}, if it has them. Each row adds up
#'   to 1. The \code{ambient} column is the counterpart of decontX's
#'   contamination.}
#'   \item{adt_fractions}{The same shares for each ADT, over all
#'   droplets: an ADT x 3 matrix with the same columns, rows named by the
#'   row names of \code{filtered_counts}, if it has them. An ADT with no
#'   counts in any droplet gets NaN.}
#'   \item{parameters}{A list of the model's estimates:
#'   \code{delta_sd} and \code{background_sd}, the values of
#'   \code{deltaSd} and \code{backgroundSd} used;
#'   \code{r_est}, the native ADT profile of each cell type (cell type x
#'   ADT, rows named by the \code{cellType} labels, each row summing to 1);
#'   \code{p_est}, the ambient ADT profile (one value per ADT, summing to
#'   1, named by the row names of the matrix it comes from, if any);
#'   \code{delta_est}, the weight of the ambient profile in the
#'   non-background part of each ADT in each droplet, the native profile
#'   getting the rest (ADT x droplet); \code{delta_mean_est}, its mean
#'   level in each droplet; \code{background_est}, the background as a
#'   proportion of the droplet's total count (ADT x droplet); and
#'   \code{background_mean_est}, its mean level for each ADT. The ADTs and
#'   droplets of these estimates are named by the row and column names of
#'   \code{filtered_counts}, if it has them.}
#' }
#'
#' @examples
#' # Simulated counts of 10 ADTs (rows) in 8 droplets (columns)
#' set.seed(1)
#' counts <- matrix(rpois(80, lambda = 20), nrow = 10)
#'
#' # Name the droplets by their barcodes
#' colnames(counts) <- paste0("cell", 1:8)
#'
#' # The cell type of each droplet
#' cellTypes <- c("A", "A", "A", "A", "B", "B", "B", "B")
#'
#' # Simulated counts of the same 10 ADTs in 8 empty droplets (optional)
#' emptyDroplets <- matrix(rpois(80, lambda = 2), nrow = 10)
#' colnames(emptyDroplets) <- paste0("empty", 1:8)
#'
#' # Decontaminate the counts
#' out <- decontPro(counts, cellTypes, background = emptyDroplets)
#'
#' # The decontaminated counts
#' decontaminatedCounts <- out$decontaminated_counts
#'
#' # The share of each droplet's counts that is native, ambient or
#' # background
#' out$droplet_fractions
setGeneric("decontPro", function(filtered_counts,
                                 cellType,
                                 ...) {
  standardGeneric("decontPro")
}, signature = "filtered_counts")


#' @export
#' @rdname decontPro
#' @importClassesFrom SingleCellExperiment SingleCellExperiment
setMethod("decontPro", "SingleCellExperiment", function(filtered_counts,
                                                        cellType,
                                                        deltaSd = 2e-5,
                                                        backgroundSd = 2e-6,
                                                        background = NULL,
                                                        ...,
                                                        iter = 50000,
                                                        seed = 12345,
                                                        verbose = TRUE) {
  args <- .decontProArgs(environment(), ...)
  counts <- SummarizedExperiment::assay(filtered_counts, "counts")
  if (!is.null(args[["background"]])) {
    args[["background"]] <- SummarizedExperiment::assay(
      args[["background"]], "counts"
    )
  }
  .decontPro(counts, args)
})


#' @export
#' @rdname decontPro
#' @importClassesFrom SeuratObject Seurat
setMethod("decontPro", "Seurat", function(filtered_counts,
                                          cellType,
                                          deltaSd = 2e-5,
                                          backgroundSd = 2e-6,
                                          background = NULL,
                                          ...,
                                          iter = 50000,
                                          seed = 12345,
                                          verbose = TRUE) {
  args <- .decontProArgs(environment(), ...)
  counts <- .seuratCounts(filtered_counts)
  if (!is.null(args[["background"]])) {
    args[["background"]] <- .seuratCounts(args[["background"]])
  }
  .decontPro(counts, args)
})


#' @export
#' @rdname decontPro
setMethod("decontPro", "ANY", function(filtered_counts,
                                       cellType,
                                       deltaSd = 2e-5,
                                       backgroundSd = 2e-6,
                                       background = NULL,
                                       ...,
                                       iter = 50000,
                                       seed = 12345,
                                       verbose = TRUE) {
  args <- .decontProArgs(environment(), ...)
  .decontPro(filtered_counts, args)
})


# The permanent snake_case alias of each camelCase argument (ADR-0006)
.decontProAliases <- c(
  cellType = "cell_type",
  deltaSd = "delta_sd",
  backgroundSd = "background_sd",
  background = "ambient_counts"
)


# Collects the arguments of a decontPro() method from its frame `env` and
# the aliases in `...`. `argNames` records the name the user gave for each
# argument, so error messages use it.
.decontProArgs <- function(env, ...) {
  # Unknown arguments are reported before anything in `...` is evaluated
  dotNames <- ...names()
  if (is.null(dotNames)) {
    dotNames <- rep("", ...length())
  }
  .checkDecontProDots(dotNames[!dotNames %in% .decontProAliases])
  args <- list()
  argNames <- character()
  for (arg in names(.decontProAliases)) {
    alias <- .decontProAliases[[arg]]
    aliasCount <- sum(dotNames == alias)
    given <- !eval(call("missing", as.name(arg)), envir = env)
    if (aliasCount > 1) {
      stop("'", alias, "' is given more than once.")
    }
    if (given && aliasCount == 1) {
      stop(
        "Give '", arg, "' or its alias '", alias, "', not both. A value ",
        "given by position fills '", arg, "'."
      )
    }
    if (aliasCount == 1) {
      args[arg] <- list(...elt(which(dotNames == alias)))
      argNames[[arg]] <- alias
    } else if (given || arg != "cellType") {
      args[arg] <- list(get(arg, envir = env))
      argNames[[arg]] <- arg
    }
  }
  if (!"cellType" %in% names(args)) {
    stop("'cellType' is missing. Give the cell type of each droplet.")
  }
  args[c("iter", "seed", "verbose")] <- mget(
    c("iter", "seed", "verbose"),
    envir = env
  )
  args$argNames <- argNames
  args
}


# `background = <number>` used to be a partial match for background_sd, so
# a single number most likely means the prior
.checkBackgroundNotSd <- function(background, arg) {
  if (is.numeric(background) && length(background) == 1) {
    stop(
      "'", arg, "' must be a matrix of empty-droplet counts. To set the ",
      "prior of the background component, use 'backgroundSd' (or its ",
      "alias 'background_sd')."
    )
  }
}


# iter, seed and verbose are passed on to rstan
.checkDecontProFitArgs <- function(args) {
  if (!(.isWholeNumber(args$iter, min = 1) &&
          args$iter <= .Machine$integer.max)) {
    stop(
      "'iter' must be a single whole number from 1 to ",
      ".Machine$integer.max."
    )
  }
  if (!(.isWholeNumber(args$seed, min = 0) &&
          args$seed <= .Machine$integer.max)) {
    stop(
      "'seed' must be a single whole number from 0 to ",
      ".Machine$integer.max."
    )
  }
  .checkFlags(list(verbose = args$verbose))
}


# `args` comes from .decontProArgs(), with the counts of `background`
# already extracted from a wrapper object
.decontPro <- function(counts, args) {
  .checkDecontProFitArgs(args)
  ## Prep data
  counts <- as.matrix(counts)
  .checkDecontProCounts(counts)
  N <- nrow(counts)
  M <- ncol(counts)
  .checkDecontProDims(N, M)
  cellType <- .recodeCellType(args$cellType, M, args$argNames[["cellType"]])

  if (is.null(args[["background"]])) {
    temp <- counts
  } else {
    bgArg <- args$argNames[["background"]]
    .checkBackgroundNotSd(args[["background"]], bgArg)
    temp <- .matchBackgroundRows(
      counts = counts,
      background = args[["background"]],
      countsArg = "filtered_counts",
      bgArg = bgArg,
      feature = "ADTs",
      verbose = args$verbose
    )
    # Drop the called cells, like decontX() does (#131)
    temp <- .checkBackground(counts, temp,
      bgBatch = NULL, verbose = args$verbose,
      countsArg = "filtered_counts", bgArg = bgArg
    )$background
    .checkCountsDecon(temp, bgArg)
    # A zero total would give a NaN profile, which Stan rejects as "not a
    # simplex"
    if (sum(temp) == 0) {
      stop(
        "'", bgArg, "' has no counts in the ADTs of 'filtered_counts', so ",
        "it gives no ambient profile."
      )
    }
  }

  p <- Matrix::rowSums(temp)
  p <- p / sum(p)


  OC <- Matrix::colSums(counts)

  if (any(OC == 0)) {
    stop(
      "Droplets with 0 total counts detected.",
      " Remove them and try again."
    )
  }

  dat <- list(
    N = N,
    M = M,
    K = length(cellType$labels),
    cell_type = cellType$codes,
    counts = counts,
    OC = OC,
    p = p,
    run_estimation = 1,
    delta_sd = args$deltaSd,
    background_sd = args$backgroundSd
  )


  init <- .decontProInits(N, M, dat$K)


  ## Call inference
  out <- .callStanVb(
    dat, init,
    iter = args$iter, seed = args$seed, verbose = args$verbose
  )


  ## Process Stan output
  dat$cell_type_labels <- cellType$labels
  dat$cell_type_order <- cellType$order
  re <- .processStanVbOut(out, dat)
  .warnMostRemoved(
    re$ambient_counts, re$background_counts, sum(OC), args$argNames
  )


  re
}


# Warns when more than half of all counts were removed (#156). In #153 a
# failed fit removed 96% and nothing said so. The share is taken over all
# droplets because a normal fit can remove nearly all the counts of a few
# droplets. The default priors removed at most 26% of the counts on real
# data, and the failed fits of ADR-0011 at least 56.8%. `total` is the
# total of all counts; `argNames` holds the names the user gave the
# arguments.
.warnMostRemoved <- function(ambient, background, total, argNames) {
  removed <- (sum(ambient) + sum(background)) / total
  if (isTRUE(removed > 0.5)) {
    warning(
      "decontPro removed ", round(100 * removed, 1), "% of the counts as ",
      "ambient or background. This can be right for very contaminated ",
      "data, but it can also mean that the fit failed, that '",
      argNames[["cellType"]], "' doesn't fit the data, or that '",
      argNames[["deltaSd"]], "' or '", argNames[["backgroundSd"]],
      "' is too large. Check the result with plotDensity() before using it.",
      call. = FALSE
    )
  }
}


# Reads the counts of the default assay. Split Seurat v5 layers are joined
# on the extracted assay, so the columns follow Cells() and the user's
# object is left as it is.
.seuratCounts <- function(x) {
  assay <- x[[SeuratObject::DefaultAssay(x)]]
  countLayers <- SeuratObject::Layers(assay, search = "counts")
  if (methods::is(assay, "Assay5") && length(countLayers) > 1) {
    assay <- SeuratObject::JoinLayers(assay)
  }
  SeuratObject::LayerData(assay, layer = "counts")
}


# The Stan model declares the counts as non-negative integers
.checkDecontProCounts <- function(counts) {
  if (!is.numeric(counts)) {
    stop("'filtered_counts' must be numeric, not ", typeof(counts), ".")
  }
  if (anyNA(counts)) {
    stop("'filtered_counts' has NA values.")
  }
  if (any(counts < 0)) {
    stop("'filtered_counts' has negative values.")
  }
  # Integer matrices hold whole numbers already
  wholeNumbers <- is.integer(counts) ||
    all(is.finite(counts) & counts == round(counts))
  if (!wholeNumbers) {
    stop("'filtered_counts' must hold whole-number counts.")
  }
}


# rstan passes length-1 data to Stan as a scalar, so one ADT or one
# droplet would fail inside Stan with an unclear message (#110)
.checkDecontProDims <- function(N, M) {
  if (N < 2 || M < 2) {
    stop(
      "'filtered_counts' has ", N, ngettext(N, " ADT", " ADTs"), " and ",
      M, ngettext(M, " droplet", " droplets"),
      "; decontPro needs at least 2 of each."
    )
  }
}


# Stan needs cell types coded 1..K with every code used. The codes follow
# the order in which the cell types first appear in the droplets, so that
# renaming the labels or reordering a factor's levels gives Stan the same
# input and the same result (#148). `labels` holds the labels in the order
# of the output: sorted, or a factor's levels with unused levels dropped.
# `order` gives the code of each of them. `arg` is the name the user gave
# the argument.
.recodeCellType <- function(cell_type, M, arg = "cellType") {
  if (length(cell_type) != M) {
    stop(
      "'", arg, "' has ", length(cell_type), " entries but ",
      "'filtered_counts' has ", M, " droplets (columns)."
    )
  }
  if (anyNA(cell_type)) {
    stop("'", arg, "' has NA values. Give every droplet a cell type.")
  }
  if (is.factor(cell_type)) {
    cell_type <- droplevels(cell_type)
  } else {
    cell_type <- factor(cell_type)
  }
  # The level number of each droplet's label
  levelCodes <- as.vector(unclass(cell_type))
  firstSeen <- unique(levelCodes)
  list(
    codes = match(levelCodes, firstSeen),
    labels = levels(cell_type),
    order = order(firstSeen)
  )
}


# Starting values for every parameter of the Stan model, for N ADTs, M
# droplets and K cell types, so that Stan draws no random start (#148).
# Each native profile r starts uniform, the centre of the simplex: its
# N - 1 free values r_free start at 0, which the model's stick-breaking
# maps to 1/N for every ADT (ADR-0011). Starting r at the cell type's
# observed ADT proportions, which include the contamination, led to worse
# fits. Stan takes r_free as cell types x (ADTs - 1), delta as droplets x
# ADTs and background as ADTs x droplets; rstan silently ignores a start
# of the wrong form, such as a list of vectors.
.decontProInits <- function(N, M, K) {
  list(
    r_free = matrix(0, K, N - 1),
    delta = matrix(1e-4, M, N),
    background = matrix(1e-2, N, M),
    delta_mean = rep(1e-4, M),
    background_mean = rep(1e-2, N),
    tau_a = 1,
    tau_b = 1
  )
}


# `argNames` holds the names of the arguments in `...` that aren't
# aliases, "" for an unnamed one
.checkDecontProDots <- function(argNames) {
  if (length(argNames) == 0) {
    return(invisible(NULL))
  }
  argNames <- ifelse(argNames == "", "an unnamed value",
    paste0("'", argNames, "'")
  )
  stop(
    "Unknown arguments to decontPro(): ",
    paste(argNames, collapse = ", "), ". See ?decontPro."
  )
}
