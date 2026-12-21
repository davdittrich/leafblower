# benchmarks/ sits at the package root; test_path() does not depend on the cwd.
# A missing report is an error, never a skip: LBW_BENCH_GATE asked for the gate.
bench_path <- function(...) testthat::test_path("..", "..", "benchmarks", ...)
