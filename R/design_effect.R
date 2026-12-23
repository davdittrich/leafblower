#' Kish (1965) design effect (1-argument) or Henry & Valliant (2015) calibration design effect (4-argument)
#'
#' When called with only \code{weights}, computes the Kish (1965) weighting design effect
#' \code{deff_K(w) = n * sum(w^2) / sum(w)^2}.
#'
#' When called with all four arguments, computes the Henry & Valliant (2015) calibration
#' design effect (Eq 3.5, zero-correlation approximation):
#' \deqn{deff_H \approx deff_K(w) \cdot \hat{\sigma}^2_u / \hat{\sigma}^2_y}
#' where \eqn{\hat{u}_i = y_i - x_i^T \hat{\beta}} are the GREG residuals from a survey-
#' weighted least-squares fit of \code{outcome} on the calibration covariate matrix
#' \eqn{X} (built from \code{data} + \code{target}), and \eqn{\hat{\sigma}^2_u, \hat{\sigma}^2_y}
#' are survey-weighted population unit variances per Eq 2.7. The fit is weighted least
#' squares on the span of all margin indicators, with the same weights as both variances.
#' That span contains the constant, so \eqn{deff_H \le deff_K(w)}. This bound comes from
#' the fit, not from Eq 3.5. Returns \code{deff_K(w)} when \code{target} is empty or the
#' outcome is constant on the rows with positive weight. Collinear and nested margins need
#' no special treatment. The fit calls LAPACK, whose threads can make it slower: see the section Threads of
#' \code{\link{harvest}}.
#'
#' All numerical computation is performed in C++17 via \code{.Call(C_rk_design_effect, ...)};
#' R + Python wrappers produce byte-identical output by construction.
#'
#' @param weights Numeric vector of calibrated weights. Must be finite, no NA, each >= 0, sum > 0.
#' @param outcome Numeric outcome vector (optional; 4-arg form only). Must match
#'   \code{length(weights)}, no NA, all finite.
#' @param data Data frame with the calibration covariate columns named in \code{target}.
#'   Must have \code{nrow(data) == length(weights)}. Each column named in \code{target}
#'   must contain only levels present in \code{names(target[[var]])} and no NAs.
#' @param target Named list of target proportions per categorical calibration margin
#'   (one named entry per margin variable in \code{data}). May be \code{list()}.
#' @return Numeric scalar design effect (\code{deff_K} for 1-arg, \code{deff_H} for 4-arg).
#' @references
#'   Kish, L. (1965). \emph{Survey Sampling}. Wiley.
#'
#'   Henry, K.A. and Valliant, R. (2015). A design effect measure for calibration weighting
#'   in single-stage samples. \emph{Survey Methodology}, 41(2), 315-331.
#'   Statistics Canada Catalogue No. 12-001-X. Equation 3.5.
#' @export
design_effect <- function(weights, outcome = NULL, data = NULL, target = NULL) {
  # R keeps the type gate; design_effect_compute checks finite, sign and positivity on
  # both entry paths (GH1-F16).
  if (!is.numeric(weights))
    stop("design_effect: weights must be a numeric vector")
  if (is.null(outcome)) return(.Call(C_rk_design_effect, as.double(weights), NULL, NULL, NULL)$deff_K)
  if (is.null(data) || is.null(target))
    stop("design_effect: 4-argument form requires both 'data' and 'target'")
  n <- length(weights)
  if (length(outcome) != n) stop("design_effect: 'outcome' length must equal length(weights)")
  if (nrow(data) != n) stop("design_effect: nrow(data) must equal length(weights)")
  ids <- .level_ids(data, target)
  for (v in names(ids)) if (any(ids[[v]] < 0L)) stop(sprintf("design_effect: data[['%s']] contains NA", v))
  .Call(C_rk_design_effect, as.double(weights), as.double(outcome), ids,
        vapply(target, function(t) length(unlist(t)), integer(1L)))$deff_H
}

#' Effective sample size given calibrated weights
#'
#' Computes \code{length(weights) / design_effect(weights)} (Kish 1965 form).
#'
#' @param weights Numeric vector of calibrated weights. Must be finite, no NA, each >= 0, sum > 0.
#' @return Numeric scalar effective sample size.
#' @references
#'   Kish, L. (1965). \emph{Survey Sampling}. Wiley.
#' @export
effective_sample_size <- function(weights) {
  length(weights) / design_effect(weights)
}
