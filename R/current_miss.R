#' Current calibration miss (matching autumn's export name)
#'
#' @param data Data frame.
#' @param target Named list of target proportions.
#' @param weights Numeric weight vector. Each must be finite and >= 0.
#' @return Named numeric vector of max absolute errors per variable, the largest
#'   \code{error_weighted} of \code{\link{diagnose_weights}}.
#' @export
get_current_miss <- function(data, target, weights) {
  d <- diagnose_weights(data, target, weights)
  vapply(split(abs(d$error_weighted), factor(d$variable, levels = names(target))), max, numeric(1))
}
