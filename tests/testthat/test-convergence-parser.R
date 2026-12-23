# GH #1 F118: the same table as python/leafblower/test_convergence_parser.py. absolute sets only the
# absolute tolerance, improvement and pct only the relative one, tol the one that the rule uses.
test_that("each key combination gives these tolerances and this rule", {
  case <- function(conv, pct_tol, absolute_tol, rule) {
    p <- parse_convergence(conv)
    expect_identical(list(p$pct_tol, p$absolute_tol, p$rule), list(pct_tol, absolute_tol, rule),
                     info = deparse(conv))
  }
  case(list(), .001, 0, "improvement")
  case(list(absolute = .1), 0, .1, "threshold")
  case(list(improvement = .01), .01, 0, "improvement")
  case(list(pct = .02), .02, 0, "plateau")
  case(list(absolute = .1, rule = "improvement"), 0, .1, "improvement")
  case(list(absolute = .1, rule = "plateau"), 0, .1, "plateau")
  case(list(improvement = .01, rule = "threshold"), .01, 0, "threshold")
  case(list(improvement = .01, absolute = .1, rule = "threshold", stop_when = "any"), .01, .1, "threshold")
  case(list(pct = .02, rule = "threshold"), .02, 0, "threshold")
  case(list(pct = .02, absolute = .1), .02, .1, "plateau")
  case(list(rule = "threshold"), .001, 0, "threshold")
  case(list(tol = .5), .5, 0, "improvement")
  case(list(tol = .5, rule = "threshold"), 0, .5, "threshold")
  case(list(absolute = .1, tol = .5), 0, .5, "threshold")
  case(list(absolute = .1, tol = .5, rule = "improvement"), .5, .1, "improvement")
  case(list(improvement = .01, tol = .5), .5, 0, "improvement")
})
