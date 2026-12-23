#' Diagnose calibration quality
#'
#' Returns a data frame comparing original and weighted marginals to targets.
#'
#' @param data Data frame used in calibration.
#' @param target Named list of target proportions (same format as harvest()).
#' @param weights Numeric vector of calibrated weights, length nrow(data). Must be >= 0
#'   (a negative weight is an error).
#' @return Data frame with columns: variable, level, prop_original, prop_weighted,
#'   target, error_original, error_weighted.
#' @details All proportions of a variable are shares of the rows without a missing value in that
#'   variable, as in \code{\link{harvest}}. The targets are divided by their sum. A value without a
#'   target is an error.
#' @export
diagnose_weights <- function(data, target, weights) {
  if (!is.list(target))
    stop("target must be a named list of named numeric vectors")
  if (length(weights) != nrow(data))
    stop("weights length must equal nrow(data)")
  .check_nonneg_weights(weights, "diagnose_weights")
  margins <- .margin_view(data, target)
  do.call(rbind, lapply(names(margins), function(v) {
    ids    <- margins[[v]]$ids
    t      <- margins[[v]]$t / sum(margins[[v]]$t)
    counts <- tabulate(ids + 1L, length(t))
    # split + .pow2_sum: base sum() accumulates in long double (rowsum in plain double).
    sums   <- lapply(split(weights, factor(ids, levels = seq_along(t) - 1L)), .pow2_sum)
    orig   <- counts / max(sum(counts), 1L)
    wtd    <- vapply(sums, .pow2_share, numeric(1), .pow2_sum(weights[ids >= 0L]))
    data.frame(variable = v, level = names(t), prop_original = orig, prop_weighted = unname(wtd),
               target = unname(t), error_original = orig - unname(t), error_weighted = unname(wtd - t),
               stringsAsFactors = FALSE)
  }))
}
