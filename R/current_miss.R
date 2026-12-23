#' Current calibration miss (matching autumn's export name)
#'
#' @param data Data frame.
#' @param target Named list of target proportions.
#' @param weights Numeric weight vector. Must be >= 0 (a negative weight is an error).
#' @return Named numeric vector of max absolute errors per variable, the largest
#'   \code{error_weighted} of \code{\link{diagnose_weights}}.
#' @export
get_current_miss <- function(data, target, weights) {
  .check_nonneg_weights(weights, "get_current_miss")
  d <- diagnose_weights(data, target, weights)
  vapply(split(abs(d$error_weighted), factor(d$variable, levels = names(target))), max, numeric(1))
}
