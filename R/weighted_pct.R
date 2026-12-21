#' Weighted proportions
#'
#' @param x Factor or character vector.
#' @param weights Numeric weights, same length as x. Must be >= 0 (a negative weight is an error).
#' @return Named numeric vector of weighted proportions summing to 1.
#' @export
weighted_pct <- function(x, weights) {
  .check_nonneg_weights(weights, "weighted_pct")
  lvls    <- if (is.factor(x)) levels(x) else sort(unique(x[!is.na(x)]))
  total_w <- .pow2_sum(weights[!is.na(x)])
  # xc1s.13(f): one split pass instead of L masked scans. NA obs fall out, an empty level
  # sums to 0. Base sum() keeps the long-double accumulation (NOT rowsum, whose C kernel
  # accumulates in plain double).
  s <- lapply(split(weights, factor(as.character(x), levels = lvls)), .pow2_sum)
  stats::setNames(vapply(s, .pow2_share, numeric(1), total_w), lvls)
}

# Shared sign guard of the standalone aggregators (NA weights stay out of scope).
.check_nonneg_weights <- function(weights, fn) {
  if (any(weights < 0, na.rm = TRUE))
    stop(sprintf("%s: weights must be non-negative", fn), call. = FALSE)
  invisible(weights)
}

# GH1-F16: x * 2^k for an integer k in [-2148, 2046], in two half steps so each power of
# two is a finite nonzero double; only the last step rounds where the result matters.
.ldexp <- function(x, k) x * 2^(k %/% 2) * 2^(k - k %/% 2)

# GH1-F16: sum(w) as c(s, k) with sum(w) = s * 2^k. The rows are scaled by a power of
# two that puts max(w) in (0.5, 1 + 2^-51], so no sum overflows. NA, Inf and an
# all-zero w pass through unscaled (k = 0).
.pow2_sum <- function(w) {
  m <- if (length(w)) max(w) else 0
  if (!is.finite(m) || m == 0) return(c(sum(w), 0))
  k <- ceiling(log2(m))
  c(sum(.ldexp(w, -k)), k)
}

# GH1-F16: share sum(a) / sum(e) of a subset a of e from two .pow2_sum pairs. Each
# sum keeps its own scale, so a small share is not flushed against a large total.
.pow2_share <- function(a, e) if (e[1] > 0) .ldexp(a[1] / e[1], a[2] - e[2]) else 0
