# CR-D wave 10 direct-.Call hardening (subprocess-isolated so a regression crash
# surfaces as a test failure, not a whole-suite abort).
#   D17 (j7x8.17): group_ids=list() (K=0) must produce a graceful R error, not reach
#     weights(n) outside the try and std::terminate.

# Build the 32-arg C_rk_calibrate argument list (mirrors R/harvest.R), overriding
# individual positions by index. Runs in a fresh subprocess.
.run_call <- function(overrides) {
  callr::r(function(ov) {
    library(leafblower)
    args <- list(
      list(as.integer(c(0L, 1L, 0L, 1L))),  # 1 group_ids (1 margin, 4 obs)
      2L,                                    # 2 cat_counts
      list(c(0.5, 0.5)),                     # 3 targets
      4L,                                    # 4 n_obs
      0.0, 5.0, "raking", 0L, 10L, NULL,     # 5..10
      1e-6, 0L,                              # 11 tol, 12 bounds_mode
      1L, 1.0, 0.5,                          # 13..15 homotopy
      "round_robin", "fixed", 1.0, 1.0, 0.5, # 16..20
      0.001, 0.0, 0L, 1L, 0L,                # 21..25
      0L, 0L, 1.0, 0.3, -1.0,                # 26..30
      0L, 0.0)                               # 31..32
    for (nm in names(ov)) args[[as.integer(nm)]] <- ov[[nm]]
    tryCatch({
      do.call(function(...) .Call("C_rk_calibrate", ..., PACKAGE = "leafblower"), args)
      "OK"
    }, error = function(e) paste0("ERR:", conditionMessage(e)))
  }, args = list(ov = overrides))
}

test_that("group_ids=list() (K=0) errors gracefully, no crash (CR-D17)", {
  skip_if_not_installed("callr")
  msg <- .run_call(list("1" = list(), "2" = integer(0), "3" = list()))
  expect_match(msg, "at least one margin", fixed = TRUE)
})
