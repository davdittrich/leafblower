# leafblower 0.1.2

* `attr(result, "result")$best_weights` is gone from the R result. It was a second copy of the returned weights in every
  method. Use the weights themselves.

* The Python result has `weight_kl`, `design_effect` and `effective_observations`, as the R result does. The core
  computes them for both.

* The Python result has `lm_mu_final`, as the R result does. The warning about sparse categories comes after the solve,
  so a call that stops at a wrong argument no longer gives it.

* A run that has too little memory for its setup stops with an error. Before, it ended the R or Python session.

* Runs are faster, with the same weights. On 1.6 million rows in 9 factor columns, with one thread, `oris` takes .06
  seconds in place of .11 in R, `logit` .35 in place of .51, and the other methods 25% to 48% less time.

* An R binary that was built with AVX2 now stops with an error when a CPU without AVX2 loads it. Before, the first run
  ended the R session.

* The help page of `harvest()` and the README say when the threads of the BLAS library help and how to limit them.

* Error messages name the cause in the words of the call. A target that no row can fill gives the variable and the level,
  in place of `margin 0, category 2`. Bounds that cannot hold name `max_weight` or `min_weight` and the sum they allow. A
  target without names, a target that does not sum to 1 and a weight vector of the wrong length say so.

* The columns of a run are read faster in R: a text column in about a tenth of the time, a factor in about a sixth.
  A corrupt factor with a code outside its levels stops the call. Before, its rows could count as missing.
  The codes of a labelled column of the package `haven` now match as numbers, so the code `100000` matches the target
  name `"100000"`.

* Python reads the text columns of a run in a fraction of the time: a run of 1.6 million rows and 9 columns of text
  took .80 seconds and now takes about .10 seconds.

* `weight_column` must be one non-empty string. Before, `weight_column = 1` replaced the first data column in R, and
  `None` added a column named `nan` in Python.

* Ctrl-C stops a run in R and Python, usually within .1 seconds. Before, a long run ended only with its session.
  `setTimeLimit()` in R and signal handlers in Python work, too. With `verbose` set, an interrupt in R could leak the
  memory of the run.

* Python accepts `method="auto"`, as R does. The Python result has the names of the R result: `algorithm_used` is the
  name of the method, not its number. `convergence_used["solver_objective"]` replaces `["objective"]`. The fields
  `convergence_metric`, `convergence_rule`, `convergence_tol`, `convergence_iter` and `convergence_solver_objective`,
  copies of those in `convergence_used`, are gone.

* A numeric column matches its target by number. Before, R compared the text of the number, so the code `100000` in a
  column of doubles did not match the target name `"100000"` (its text is `1e+05`), and the call stopped.

* `anesrake()` is gone. Its argument order was not that of the package `anesrake`: a case ID in third place became the
  starting weights, without a warning. Use `harvest()`.

* `attach_weights`, `auto_collapse` and `add_na_proportion` accept only `TRUE` and `FALSE` (`True` and `False` in Python).
  Before, R read `1` as `FALSE` without a message, and Python read `"no"` as `True`.

* `max_iterations` must be a whole number from 1 to 2147483647. R stops at `2.5` now, as Python did. An empty target, a
  missing `verbose` and a Python argument of the wrong type stop with a message that names the cause.

* `weighted_pct()` accepts numbers that differ only after the 15th digit. They count as one value.

* Python reads a decimal category with 15 digits, as R does: `0.1 + 0.2` matches the target name `"0.3"`.

* A Python build with AVX2 code stops the import with a clear error on a CPU without AVX2. Before, Python crashed. A
  build from source on such a CPU has no AVX2 code. PyPI has wheels for Python 3.14 and 3.15.

* `max_iterations` now caps the sweeps and the refinement steps of `"oris"` together, and `iterations` counts both.
  Before, each had its own count, so a run could take almost twice as many steps. A run with a small budget can now
  return status 4 where it met the tolerance before.

* The metric `l1_weight` is the weight change of one sweep in every method. Before, `"oris"` and `"sinkhorn"` stopped on
  the change over 10 sweeps but reported that of one sweep. Such runs now stop earlier, at a less exact fit; use a
  smaller tolerance for a closer one. `l1_weight_change` of these two methods under another metric is now that of the
  last sweep, too.

* The metrics `chi2` and `grake_norm` count a margin with missing values by its shares, as all other metrics do. Before,
  they were multiplied by the weight of its rows with a value. With little such weight, a run could report status 0 at
  a share error of .2. Their values rise in data with missing values, and other data give the same values as before.
  `"greg"` minimizes the new `chi2` when no weights meet the targets.

* A run that misses its tolerance no longer returns weights that fit worse than the design weights by the selected
  metric. Before, `"oris"` could do so when no weights meet the targets and a category has target 0. One exception
  stays: `"greg"` keeps the rows of such a category at `min_weight`, also when the design weights fit better. A run that
  meets its tolerance keeps its weights, also when the design weights fit better.

* Weights that leave no weight in the categories of a margin have no fit value, so no method prefers them. Before,
  `"greg"` could return them in data with missing values when no weights meet the targets. If the rows of a category
  with target 0 are the only ones with a value in some margin, `"greg"` can return the design weights.

* `"greg"` goes on to weights with a low `chi2` when its first rounds move all weight to the rows without a value. Before,
  it stopped there and returned one of its earlier steps.

* `"greg"` with `bounds_mode = "unit"` could run without end when design weights differ by many powers of ten. It now ends.

* `"raking"` and `"sinkhorn"` no longer lose a row with an extremely small design weight (near 1e-320) that the targets
  need.

* `"greg"` reports status 1 after a numerical failure, as the other methods do, and `"newton_kl"` and `"chebyshev"` name
  the part that failed. `"greenkhorn"` with `accelerate` no longer reports `fired_at_iter` when the status is not 0.

* `harvest()` returns the columns of your data unchanged, also with `auto_collapse`. Before, it wrote `__other__` into
  the column, and `diagnose_weights()` then stopped on that data. The weights do not change.

* Python matches the levels of a target as R does. The keys `1`, `"1"` and `1.0` all name the code 1, also in a column
  that pandas stores as floats because values are missing. A target that names one level twice is an error.

* `diagnose_weights()`, `get_current_miss()` and `weighted_pct()` need finite weights. Before, `NaN` gave a share of 0
  in Python, and `Inf` gave a share of `NaN` in R. `diagnose_weights()` in Python takes 20% to 85% less time on a
  million rows.

* `design_effect()` accepts a target with more levels than the data has rows, and a target with one level, as
  `harvest()` does.

* R and Python give the same status and the same text for each run. Before, about 35 of 48 compared texts differed, and
  a target for a level without rows was an invalid argument in R but an infeasible problem in Python. In R, an
  infeasible problem now stops with a condition of class `leafblower_infeasible`.

* R no longer warns about a "PCT convergence stall". That warning came only when the run had met your tolerance.

* A convergence tolerance or a `ridge_lambda` that is negative or not finite is an error. Before, Python accepted a
  negative tolerance or `NaN` with status 0, and a negative `ridge_lambda` ended `"newton_kl"` with uncalibrated weights.

* C API: `rk_design_effect()` takes `group_ids` as one array per margin, as `rk_calibrate()` does, and no longer one
  interleaved array. `rk_calibrate()` writes a text into `message` for every status. Compile C code against the new
  header.

* Python collapses the rare categories of the variables in `collapse_vars`, also without `auto_collapse = True`, as R
  does. Before, `collapse_vars` alone did nothing. A name that is no target variable now gives a warning.

* `accelerate` takes only `TRUE`, `FALSE` or `NULL` (Python: `True`, `False` or `None`). Any other value stops with an
  error. Before, R read a value such as `1` or `"TRUE"` as `FALSE` without a message.

* The C structs `rk_params_t` and `rk_result_t` no longer have the field `epsilon` and the reserved fields that no code
  read, so their size and layout change. Compile C code that uses them again.

* `bounds_mode = "unit"` now gives the closest weights within the caps, also when design weights differ inside a
  cell (one combination of the margin categories). Before, the solvers applied the cap to the mean of a cell, and
  the caps of the single rows only at the end. The weights kept the caps and the targets, but were too far from the
  design weights: in the median by 4% (`"oris"`, `"sinkhorn"`, `"greenkhorn"`), 7% (`"greg"`) and 26% (`"logit"`).
  `"raking"` now trims at the caps of the rows in each step. Such calls take 4% to 40% more time, `"logit"` up to
  twice the time. Cell mode and calls with equal design weights inside the cells keep their weights. A row with
  less than 1e-13 (`"greg"`, `"sinkhorn"`) or 1e-20 (`"oris"`) of the design weight of its cell can still miss its
  closest weight.

* The weight KL is accurate near its minimum and never negative, in `convergence_used$solver_objective` (Python:
  `objective`) of `"oris"`, `"raking"`, `"sinkhorn"`, `"greenkhorn"` and `"newton_kl"`, and in `weight_kl` (R).
  Before, terms of both signs cancelled: at weights 1e-9 from the design weights the value was 111 times too high.

  - `solver_objective` now describes the returned weights, not the cell totals before the last scaling and capping, also
    for `"greg"` and `"logit"`. With `bounds_mode = "unit"` it was too low, in the median by 25% to 41%.
  - Rows with design weight 0 add nothing to it. If they get a positive weight (`bounds_mode = "unit"` with a
    positive `min_weight`), the value is now higher than before, because the other rows then have a lower total.
  - No weight and no status changes.

* `"raking"` and `"sinkhorn"` report status 0 whenever the returned weights meet the tolerance, as every other method.
  Before, `"raking"` gave status 5 when one category could not reach its exact target within the bounds, and both gave
  4 or 5 when an earlier sweep met the tolerance and the last one did not. The weights are the same.

* A run now ends when more iterations cannot help, and it reports the tolerance that it used.

  - The rules `"improvement"` and `"plateau"` also end a run whose fit counts as exact for `max_err`, `mean_err`,
    `grake_norm`, `l1_weight` and `chi2`, not only for the KL metrics. Before, a solved problem could spend all of
    `max_iterations` and return status 4 at an error of 1e-13. Such a run can now end at an error of up to 2.2e-8.
    For a closer fit, set `absolute`; a value below 1e-15 now counts too.
  - `"oris"` and `"sinkhorn"` with a named metric stop when the fit is flat and they prove that no weights within the
    bounds meet the tolerance. Before, they used all of `max_iterations`. `"oris"` then returns status 6 and not 4,
    `"sinkhorn"` 5 and not 4. The value of the metric can be higher than after all iterations: with `max_err` and at
    most 500 iterations, by more than 1% in 12 of 341 random problems without a solution, and by 9% at most.
    With `chi2` it was more than 1% higher in 20 of 338, and 3.6 times as high in the worst one.
  - `convergence_used$tol` and `$rule` name the tolerance that ended the run, or the one that it misses, for every
    method. Before, a missed `absolute` was reported as .001 or 0. `"newton_kl"`, `"logit"`, `"chebyshev"` and
    `"greg"` test only the absolute tolerance, so they report the rule `"threshold"`.
  - `"chebyshev"` can return other weights, because its `"oris"` warm start now ends earlier.

* `method = "auto"` now always runs `"oris"` first. Before, it chose `"oris"`, `"raking"` or `"newton_kl"` from the
  shape of the data. It runs `"newton_kl"` as a second method only when that can still help: after status 1 or 4 of
  `"oris"`, and after status 6 when the metric is not `"marginal_kl"`. It returns the better fit.

  - On 846 timed problems the total time fell from 25.5 to 11.2 seconds. `margin_kl` became lower in 129 of the 135
    problems without a solution where `"auto"` started with another method before, and higher in none.
  - 130 of the 846 calls take more than 10% longer. Most have 5 or more margins and targets that can be met: 14% to
    21% longer, at most 28 ms. For the times of before, name `"newton_kl"` or `"raking"`.
  - With `metric = "l1_weight"` or `pct`, `"auto"` more often ends with status 0 at the weights of `"oris"`, because
    this metric does not measure the fit. The margin KL can then be higher than before, in one of 70 such runs almost
    3 times as high.
  - With `metric = "max_err"` or `"mean_err"` the fit is better on average. Of 73 problems without a
    solution, 2 got a higher max error (at most 1.2 times) and 1 a higher mean error (1.6 times).

* Python reads `convergence` as R does. `absolute` sets only the absolute tolerance, `improvement` and `pct` only the
  relative one, and `tol` the one that the rule uses. Before, Python put the value of a shorthand into the tolerance
  of the named rule: `{"absolute": x, "rule": "improvement"}` set the relative tolerance to `x`.
  R no longer accepts the key `criterion` or the value `metric = "pct"`; use `metric` and `"l1_weight"`.

* BREAKING: a run that names no metric now always uses the default metric of its method: `"marginal_kl"` for `"oris"`,
  `"raking"`, `"sinkhorn"`, `"greenkhorn"`, `"newton_kl"` and `"auto"`, `"chi2"` for `"greg"`, `"max_err"` for
  `"chebyshev"` and `"logit"`. Before, the shorthands `convergence = list(absolute = )` and
  `list(improvement = )`, the raw Python binding and `rk_calibrate()` in C used `"max_err"`.

  - `marginal_kl` grows with the square of the share errors. With `absolute = 1e-6`, a share can now miss its target
    by up to .0007 (`sqrt(1e-6 / 2)`). For a limit on the share errors, use
    `list(metric = "max_err", absolute = 1e-6)`; it gives the weights of before.
  - In C, `rk_params_init()` sets `metric` to -1, the default of the method. The value 0 still selects `max_err`.
  - `harvest()` in R no longer ignores `metric`, `rule`, `tol`, `absolute` and `stop_when` next to `improvement`.

* BREAKING: `"raking"` runs accelerated by default, and the argument `sor` is gone from `harvest()` in R and Python.
  `accelerate` is now `NULL` (Python: `None`): on for `"raking"` and off for `"greenkhorn"`. The acceleration of
  `"raking"` is now SQUAREM (Varadhan & Roland 2008) and no longer Anderson acceleration. `accelerate = FALSE` gives
  the weights of classical raking as before.

  `"raking"` meets the targets within the caps. When a cap binds, its weights are not the closest ones to the
  design weights, as the documentation said before; `"oris"` gives those.

  - On 494 random problems that weights within the caps can solve, the new default solved all, with 36% of the
    sweeps. On 3,000 problems with tiny design weights and at most 500 sweeps it solved 2,274, and the old default
    1,769, with no problem lost.
  - The default convergence metric is now `"marginal_kl"`, the sum of the margin KLs (before: `"kl"`, the largest
    one). The stop can come later. With at most 5,000 sweeps, 7 of those 3,000 problems now end with status 4 or 5
    and not 0, and 268 more are solved.
  - A run without a solution stops as soon as its best fit is flat and the solver can prove that no weights within
    the caps meet the targets. On random data with 100,000 rows the default call took 30% less time on
    average, and none of 12 calls took longer. With `accelerate = TRUE`, a run without a solution can take twice
    the time of before; its margin KL was then 3% to 4% lower.
  - With missing values and a target of 0, a sweep now keeps the total weight when only rows with target 0 have
    room for it.

* `"raking"` and `"greenkhorn"` no longer stop early when the targets are out of reach and the fit gets worse before
  it gets better, as a target of 0 with a positive `min_weight` can cause. Now the present fit must also have
  stopped to fall. On 4,500 random problems with targets of 0, 13 `"greenkhorn"` runs ended at a margin KL that was
  1% to 42% lower and none at a higher one, for 1% more steps.

* `"greenkhorn"` with `accelerate = TRUE` now solves problems that it could miss although the plain method solves
  them, mostly with tiny design weights. An accelerated step could undo earlier progress while the metric did not
  change. Each such step must now raise the objective that the method maximizes. On 1,500 random problems, each with
  a loose and a strict tolerance, no solved run was lost, 6 more were solved, and the runs took a third fewer steps
  in total. Weights with `accelerate = TRUE` can change: without a solution, the margin KL fell by more than 1% in
  32 runs and rose by more than 1% in 20 (by 44% at most). Without `accelerate`, the weights are the same.

* `"chebyshev"` no longer stops far above the smallest `max_err`, and it takes fewer steps on some problems without
  a solution. The second-order term of each step is now damped by the part of the first step that is possible. On
  4,800 random problems with random targets, 14 runs had stopped at 1.7 to 4.5 times the smallest `max_err`; all
  of them now reach it. On 16 problems without a solution, with 100,000 or 300,000 rows, the total time fell by 4%
  (by 22% on the best one).

* `"chebyshev"` now chooses by the margin KL among the weights that share the smallest `max_err`. After the steps for
  `max_err`, further steps move only the cells and shares that can move at this error. On 686 random problems without a
  solution, the sum of the margin KLs fell by 19%: it fell by more than 1% in 558 and rose by more than 1% in 3,
  where the first part ended at another point in the last digits and a tiny change of the error moves the KL a lot. On
  the stepstone data at `max_weight = 5`, the margin KL goes from .047 to .0052, with the same `max_err`.

  - The further steps cost run time on problems without a solution. Together with the faster passes of the next item,
    a call takes up to 10% longer than before on the stepstone data. On 6 generated problems with 100,000 rows, where
    the further steps cost most, it takes 5% to 52% less time.
  - The choice is made at the `max_err` that was found, and a slightly larger one can allow a much lower KL. With
    missing values the result is only a local minimum. There is no choice by KL when the tolerance is met, when
    `max_iterations` ends the first part, or with another metric. For the lowest margin KL at any `max_err`, use
    `convergence = list(metric = "marginal_kl")`.

* `"logit"`, `"newton_kl"`, `"greg"` and `"chebyshev"` need less time on large data, because neighbouring margins now
  share one pass over the data. On 100,000 rows with 6 or 10 margins, `"logit"` takes 32% to 44% of the time of before,
  `"newton_kl"` 63% to 71%, and `"greg"` 78% to 87%. On the stepstone data, where most of a call is spent before the method
  starts, they take 96% to 100%. Small problems take the same time. Weights change only by rounding. With
  `"chebyshev"`, rounding moved the margin KL by more than 1% in 12 of 586 random runs, up in 6 and down in 6. In
  `"oris"`, the scores of the sweeps use the same passes, and their rounding can end a run at another sweep.

* `"oris"` can now give weight to rows of a category with target 0 when no weights within the caps meet the
  targets and this lowers `marginal_kl`. Before, it held these rows at `min_weight`. On 779 random problems
  of this kind, `marginal_kl` fell by more than 1% in 322 and rose by more than .1% in one (by .2%).
  Problems with a solution keep their weights.

* `"oris"` is faster when no weights within the caps meet the targets. A call took 4 to 14% less time in the
  median of 8 sets of timed problems. The fit stays the same, but weights can differ in problems where many
  weights have about the same `marginal_kl`.

* `"oris"` no longer fails with "the returned weights sum to 0" when every row lies in a category with
  target 0.

* The C result and the Python result now have `margin_kl`, the sum of the margin KLs of the returned
  weights, as the R result does.

* The default convergence metric of `"sinkhorn"` and `"greenkhorn"` is now `"marginal_kl"`, the sum of the
  margin KLs (before: `"kl"`, the largest one). Both methods take the same steps; the metric selects the step
  they return and drives the stop. On 500 random problems, problems with a solution were solved as before.
  Without a solution the margin KL fell far more often than it rose.

* Every method starts faster on large data, because rows are now grouped into cells without a sort.
  At 300,000 rows with 2 to 20 margins, a call took 34% to 85% of the time it took before. With 9 or
  more margins, or when the category combinations of the margins need more than 64 bits, the cells
  have a new order, and `"chebyshev"` and `"greg"` can take a different number of iterations. In 60
  test problems with 9 to 12 margins whose targets can be met, no weight moved by more than 2e-14.
  In 60 whose targets cannot be met, `"oris"` weights moved by more than 1e-5 in 6 (at most 0.26)
  and the other methods by less than 1e-5. There the largest margin error moved by less than 5e-5
  and the margin KL by -0.1% to +1.3%.

* `"chebyshev"` now returns the smallest `max_err` that it reports (proven within a factor of 1.00001 where
  rounding allows) when a variable has missing values and no weights meet the targets. Before, it minimized
  the error relative to the total weight, not relative to the non-missing weight of the variable. On 7,200
  random problems the error fell by more than 1% in half of the runs without a solution; in one run it rose,
  by .03%.

* `"greenkhorn"` no longer repeats one variable without progress when that variable has missing values
  and some of its categories can only have weights at `max_weight` or `min_weight`. Such runs ended
  with status 4 or 5 although weights that meet the targets exist. This happens mostly with tiny
  design weights or with `min_weight` above 0. Data without missing values gives the same weights.

* `"oris"`, `"raking"`, `"sinkhorn"` and `"greenkhorn"` no longer stop early on some problems that
  weights within the caps can solve. This happened when a target needs a cell with a tiny design
  weight, because the fit stays the same for many steps while that cell grows. The rules
  `"improvement"` and `"plateau"` now also ask whether the run still moves toward the targets. Of
  340 random problems with tiny design weights and a solution, `"sinkhorn"` now solves 171 and not
  102, and `"oris"` 326 and not 251. Such runs take more steps, and some now end with status 4: give
  them a larger `max_iterations`. Problems with ordinary design weights take the same steps as
  before, apart from a few runs.

  `"sinkhorn"` no longer skips a category whose weight is below 1e-300, and it keeps a design weight
  as small as 5e-324.

* `"oris"` now meets the targets in more problems with tiny design weights.
    * It uses weights below 1e-285 in every step. Before, it took them for 0 within a sweep.
    * When the targets cannot be met and no value is missing, the fit is now within .1% of the best one
      also when a category with a tiny design weight needs weight.
    * When its second stage meets the tolerance first, the run goes on to the weights that are closest
      to the design weights. A few runs take more steps, up to `max_iterations`.

* `"oris"` no longer damps its steps. The damping acted only when the targets contradict each other
  or a category has almost no weight, and it did not help there. The arguments `eta_schedule`,
  `eta_start`, `eta_end` and `eta_schedule_power`, the result fields `min_alpha_seen`,
  `final_alpha` and `eta_final`, and the environment variable `LBW_ORIS_FORCE_DAMPING` are gone.

* `"oris"` solves at `max_weight` only. The arguments `homotopy_levels`, `homotopy_start_factor` and
  `homotopy_budget_p`, which first solved with a looser cap, and the result fields
  `homotopy_levels_used` and `homotopy_final_factor` are gone. At least 400 of 420 test problems kept
  the same fit, and the levels took 1.8 to 5.4 times the run time on 100,000 rows. For the smallest
  `max_err` when the targets cannot be met, use `"chebyshev"`. In R, the arguments after
  them move forward, so give them by name. The C struct `rk_homotopy_cfg_t` is gone.

* `scheduler = "greedy"` is now an option of `"raking"` only. Every other method stops with an error.
  In `"oris"` it changed the fit in 18 of 420 test problems, 9 for the better and 9 for the worse,
  and it took 1.5 to 4.3 times the run time on 100,000 rows. The other methods ignored it. The result
  field `greedy_sweeps_taken` is gone.

* The result fields `metric_first_check`, `metric_prev_check`, `prev_check_iter` and (R only)
  `sraa_demoted` are gone. The first three were filled for `"oris"` only, and nothing used them
  there. `sraa_demoted` was always `FALSE`. The warning of status 4 no longer has a text about an
  asymptotic rate, which could never appear.

* `"oris"` needs far fewer sweeps when margins overlap or caps bind. Between two sweeps it now takes
  one longer step, and only when this step cannot move it away from the solution. It also stops as
  soon as it can prove that no weights within the caps meet the targets. On 4,500 random
  problems it needed a fifth of the sweeps. A tiny cell now also reaches its solution weight when
  the cap lies above it.

  Problems that need few sweeps take about the same time as before. With a `max_iterations` of only
  a few sweeps, the fit can be worse than before.

  `"oris"` has no `sor` any more. The result list `sor`, the result field
  `n_xcur_writes_per_iter_last` and the environment variable `LBW_ORIS_FORCE_PATH` are gone.

* `"oris"` now keeps very small weights exact. Before, its log path raised a weight below about
  1e-304 to a larger value, in one case 4431 times too large. With a fixed `sor` factor that makes
  the run diverge, `"oris"` now returns its best usable weights. Before, it could stop with "the
  returned weights sum to 3.9e-304".

* `"newton_kl"` now meets targets next to very small design weights when a variable has missing values.
  Design weights of 1e-40, 2e-40 and 3, with the third value missing, used to end with status 5; now
  4 steps meet the targets.

* `convergence_used$minimized_metric` is gone, because it did not name what a method minimizes. The
  method name does, and `solver_objective` (Python: `objective`) holds the value.

* `"oris"` now finds a better fit when no weights within the caps meet the targets. When its sweeps
  stall above the tolerance, a refinement lowers `marginal_kl` within the caps. When it proves that
  the targets cannot be met, the run ends with status 6. Without missing values, the returned
  `marginal_kl` is then at most .1% above the lowest one within the caps. Runs whose sweeps meet the tolerance, and runs with another metric, return the same
  weights as before. A larger `max_iterations` can now return a `marginal_kl` up to about .1%
  higher, because the run stops at the proof. `"auto"` runs `"oris"` first and gets the
  better fit too.

  The method `"oris_soft"` is gone, with its arguments `capacity_penalty` and `alm_penalty` and the
  four `alm_*` result fields. Use `"oris"`, which now fits better under a cap. There is no alias. In
  R, the arguments after `max_weight` move two places forward, so give them by name. In C,
  algorithm number 8 is an error.

* A target is now a share of the weight of the rows with a value in that variable. Before, every
  method compared the weight of a category with the total weight, so rows with a missing value
  counted as a category with target 0. The methods shrank the weights of these rows to about 0, or
  they stopped without a fit. Now these rows keep a weight, their total share is free, and all
  methods meet targets that can be met. All metrics use the same shares.

  `add_na_proportion = TRUE` holds the share of the missing rows at their share of the design
  weights. Before, it used their share of the rows. A level with the name `"NA"` is now an ordinary
  level everywhere, also next to missing values.

  A value in the data without a target is now an error in `harvest()`, `diagnose_weights()` and
  `get_current_miss()`. Before, `harvest()` gave a warning and the other two gave none. Give a
  level a target of 0 if it should get no weight. Targets must sum to 1 within 1e-6 and are then
  divided by their sum. `margin_kl` is now the value that the solver uses.

* `"greg"` now returns the calibrated weights when the targets can be met within the bounds. Before,
  cells could change between their bounds for the whole run, or the run could stop early. On 1,447
  small random problems with a solution, 772 ended with status 0; now all do. A category with a
  very small design weight or target no longer blocks the method. On 15,000 solvable problems
  with very small targets and very light cells, 14,992 end with status 0 (before 14,979).

  When no weights within the bounds meet the targets, it returns the weights with the smallest
  Pearson chi-square of the margins, with a proof and status 5. On the stepstone data
  (1.58 million rows) this value falls at `max_weight = 5` from 19241 to 11341, in 1.2 instead of
  2.5 seconds.

  This holds for the chi-square that `greg` reports, also on data with missing values. There it
  stops when the value is proved to be at most .1% above the smallest one, or when it no longer
  falls. The second is no proof: with extreme targets the value can be higher.

  Rows of a category with target 0 stay at `min_weight`, unless all other rows are at
  `max_weight`. This can make the chi-square larger than before. For `max_err` without a
  solution, `greg` still minimizes the chi-square, so its `max_error` can be higher than before.
  A few runs that stopped early take longer now.

  Cells with less than 1e-13 of the total design weight share a target equally. `ridge_lambda` no
  longer has an effect on `"greg"`. `convergence_used$solver_objective` is now the chi-square
  distance to the design weights. The warning "greg converged but max_err" is gone.

* `"newton_kl"` now keeps every weight within the bounds. Before, its steps ignored them: up to 5% of the
  rows could break the cap under status 0, and above 5% the result was the design weights with
  status 1. Twenty rows with one row of category x, target .147 and `max_weight = 2` in unit mode
  returned a weight of 2.94; now 2, with status 5.

  When no capped weighting can meet the targets, it returns the best capped weights with status 5.
  It stops once it has proved that no weights within the bounds have a `marginal_kl` more than 1%
  lower. On the stepstone data (9 margins) at `max_weight = 5`, `marginal_kl` goes from 4.2e-4 to
  4.7e-5. A category with a very small design weight or target no longer stops the run: with a
  design weight of 1e-12 on a row with target .001, the row now gets its weight of 1.

  The default metric is now `marginal_kl`, before `kl`. `best_error` and `best_weights` now describe
  the returned weights.

* `harvest()` no longer has the argument `newton_tsvd_ratio`, and the result no longer has
  `n_projected_dims`. They set and reported a cutoff that `"newton_kl"` no longer uses.

* `"greenkhorn"` with a cap now reaches targets that can be met, and returns the weights closest
  to the design weights. Before, it cut a mass at the cap and forgot the rest. On 225 solvable
  problems with a cap, 35 runs ended with status 0; now all do. A category with a very small start
  weight no longer blocks the method, and a category with target 0 that holds almost all start
  mass is no longer an error.

  When no capped weights meet the targets, the run now stops with status 5 as soon as the fit no
  longer improves and the solver can prove that no solution exists (with `accelerate = TRUE`, as
  soon as it has the proof). On the stepstone data
  (9 margins) `kl` goes from .00043 to .00028 at `max_weight = 10.439`, from .0080 to .0029 at 5
  and from .0124 to .0111 at 3 (default `max_iterations`), after 20 steps in place of 500.

  Limits: on problems without a solution the fit can also be worse, because no step looks for the
  best fit there. On 500 random problems `kl` is lower in 262, higher in 142 and more than 10%
  higher in 97 (at most 2.8 times); the mean falls from .316 to .309. `max_error` can be higher too
  (stepstone at 5: .0062 to .0069). A large problem without a solution can take longer: 100,000
  rows with 6 margins at `max_weight = 3` go from .12 to .18 seconds, and from .13 to .16 seconds
  with `accelerate = TRUE`.

* `"logit"` now returns the weights closest to the design weights. Before, the design weights set
  only the start, and a converged run returned the weights closest to the middle of the bounds. On
  200 rows, 50 in each cell of a 2x2 table, a design weight of 8 for one cell changed nothing: the
  cell got a total of 60 with and without it. Now it gets 85.1 (`"raking"`: 82.7). With unequal
  design weights all converged weights change. With equal design weights and no missing values
  they stay the same, up to the tolerance.

  The distance is `(w - L) log((w - L) / (D - L)) + (U - w) log((U - w) / (U - D))`, summed over
  the combinations of categories, with design weight `D` and bounds `L` and `U`; see `?harvest`
  for a design weight close to a bound. With equal design weights this is the logit distance of
  Deville and Sarndal and of `autumn::calibrate()`. With unequal design weights it is not, although
  the documentation said so. `convergence_used$solver_objective` reports this distance.

  Runs also need fewer steps. On 465 random solvable problems with `max_iterations = 2000`, all now
  meet the tolerance (before 448), and the longest takes 127 steps (before 1900). A
  `max_weight` of 1e8 or more no longer makes a solvable run spend `max_iterations`. The full stepstone data (1.58
  million rows, 9 margins) takes 3.0 to 4.2 seconds, before 3.2 to 5.7; at `max_weight = 10.439`,
  `marginal_kl` goes from .0058 to .0010.

  Limits: on 339 random problems without a solution, `marginal_kl` is lower in 74 and higher in
  92, in 4 of them by more than 10% (at most 1.4 times). On the 200,000-row stepstone sample,
  which has no solution, a run takes .54 to .60 seconds, before .47 to .52, with a `marginal_kl`
  that is 1 to 2% lower.

* `"logit"` now returns its best capped weights with status 5 when no capped weighting can meet
  the targets. Before, a category above its capacity was an error, and targets that conflict only
  together spent all of `max_iterations`. Three rows (x, z, z) with targets 1 / 0 and
  `max_weight = 2` stopped with an error; now `(2, .5, .5)` with `max_error` 1/3. On the stepstone
  data (9 margins) at `max_weight = 5` the error is now a fit with `max_error` .00119 and a
  `margin_kl` of .0063 after 120 steps. The solver stops early only when a step no longer improves
  the fit and it can prove that the targets are out of reach. A solvable problem can still spend
  `max_iterations` (status 4).

  Status 0 now means that the metric you select meets its tolerance. Before, `"logit"` tested the
  margin counts whatever the metric: with `metric = "chi2"` and a tolerance of .01 it returned
  status 0 at a chi2 of .28. A run can now take more or fewer steps than before, so converged
  weights can change. `convergence_used` reports the rule `"threshold"` and the tolerance used.
  A numerical failure inside a step now gives status 1 and the best weights reached, not an error.

  A variable with missing values whose other rows have very small design weights no longer slows the
  steps to almost 0: design weights of 1e-12, 2e-12 and 3, with the third value missing, used all
  of 5,000 steps; now 4 steps meet the targets.

* `"sinkhorn"` now empties a category with target 0. Before, such a category kept its rows' mass.
  On 300 rows with targets .6 / .4 / 0, the third category kept a share of .002 at status 4;
  now 0 at status 0. On 200,000 rows with 8 margins and `max_weight = 4`, a solvable problem
  ended after 2,000 steps with a `margin_kl` of 3.7e-4; it now reaches 6.7e-13 in 210 steps.
  Where the caps cannot hold n without the zero-target rows, those rows share the rest.
  When no solution exists, `margin_kl` is lower in most runs (.0387 to .0169 on the same rows
  with population targets), but it can be higher. The clearest case is a category with a
  positive target whose rows all belong to zero-target categories: it is now empty.
  With a positive `min_weight` it can be higher too: no step looks for the best fit there.

  Each step now projects onto the cell bounds exactly, not by bisection. Bounds that pass the
  entry check no longer stop with "infeasible", and the advice to loosen the bounds is gone.
  With a positive `min_weight`, a cell at its lower bound keeps its correction up to date:
  4 of 808 solvable test runs that missed the tolerance now reach it. A run at binding caps
  takes about a third of the time.

* A category level without rows is now valid for every method when its target is 0. Before,
  a margin with more levels than rows stopped with "more categories than observations". The C
  function `rk_calibrate()` now checks all inputs before the automatic choice of a method.

* `"chebyshev"` now reaches the smallest possible `max_err` within the caps. Before, its
  interior-point steps used a wrong direction and stopped at the first bound. On the stepstone
  data (9 margins) at `max_weight = 5`, `max_err` goes from .00301 to .00119, the minimum of the
  linear program. The smallest `max_err` is not the best KL fit: `margin_kl` goes from .0051 to
  .0293 there. Such a run now ends with status 5 before `max_iterations`, not with status 4 after
  it. Status 5 alone does not prove the optimum: a run also stops with it when rounding ends its
  progress. A category with a very small start weight no longer stops the method.

* Under `metric = "max_err"` or `"mean_err"`, every method now treats values
  that differ only by rounding as a tie and returns the weights with the smaller `marginal_kl`.
  Before, the last bit decided. One `"oris"` run at `max_weight = 1.5` returns `marginal_kl` .162
  for .187, at the same `max_err` .2.

* Every method now returns the best weights it reached, judged by the metric
  you select, and a larger `max_iterations` never returns a worse value. Before, only `"oris"` and
  `"oris_soft"` did; the other methods returned the last step or judged the steps by another
  metric. On 500 rows with no capped solution, `"greg"` returned a `marginal_kl` up to .54 worse
  with a larger budget, and `"chebyshev"` one of .842 after 80 steps for .437 after 4.
  `best_error` is now the selected metric of the returned weights, `best_weights` equals them, and
  `best_iter` 0 means the start weights. `"sinkhorn"` and `"greenkhorn"` score steps 1 to 10 and
  every 10th step, the other methods every step.

  The `"oris"` warm start of `"chebyshev"` now takes up to 50 iterations whatever the budget
  is; before, it took a tenth of `max_iterations`. A run with `max_iterations` of 50 or less ends
  inside the warm start and returns the best weights of the warm start.

* `convergence = list(metric = "l1_weight")` and `list(pct = )` are now an error for `"greg"`,
  `"chebyshev"`, `"logit"` and `"greenkhorn"`, which do not measure that change. The message lists
  the supported metrics. Before, they used `"max_err"` without notice. The C API returns
  `RK_ERR_BADARG`. `"newton_kl"` now measures the change of its steps; before, it used `"max_err"`.
  With `"l1_weight"`, `"raking"` and `"sinkhorn"` now report the change of one sweep; before, the
  change over up to 10 sweeps.

* Every method now returns weights that sum to n in both `bounds_mode` values, up to rounding.
  Before, cells at their caps could lose mass, and a run could report status 0 with a wrong
  total. Three rows (x, z, z) with targets 1 / 0 and `max_weight = 2` gave `(2, 0, 0)`; now
  `(2, .5, .5)`. A feasible 2x2 table in unit mode gave sum 3 for n = 4 in `"oris"`. Design
  weights `c(2.55, .05, 1.35, .05)` with bounds .3 and 1.1 gave sum 3.45; now
  `(1.1, .7, 1.1, 1.1)`. A row with target 0 now sits at `min_weight`, not below it.

  Bounds that cannot hold a total of n stop at entry with rounding as the only slack, before
  1e-6: `max_weight = .9999999` on three rows now stops. The message prints the capacity in
  full. A returned total that is not n gives status 2 and a message with the total. This
  replaces the unit-mode rule "the bounds win" described below.

* `kl` and `marginal_kl` are now accurate near a perfect fit and never negative. Before, they
  were a sum of terms with both signs, so below about 1e-16 the value was rounding noise and
  could be negative. That noise ended runs, chose the best iterate and ranked the two runs of
  `method = "auto"`. The new sum has only terms >= 0. The value moves by at most 2.4e-9 per bin:
  a missing category with target .1 gives 1.977502121774 for 1.977502119713.

  A tolerance below the rounding level of the KL, `K * g^2 / 2` with `g = 8 (n + 4) 2^-53` (`K`
  is 1 for `kl`), ends the run at that level. The status is then 5 (6 for `"oris"`), not 0. Before, noise could return 0 for such a tolerance: `"newton_kl"` did
  at `tol = 1e-300` with a KL of 4e-16.
  Under `rule = "plateau"`, a KL of 1e-15 or less has stopped improving, as under
  `rule = "improvement"`. On a synthetic set of 100,000 rows and 6 margins some runs get
  shorter (`"raking"` .51 to .14 seconds, `"sinkhorn"` .20 to .10), and three get longer:
  `"greenkhorn"` by up to 24% at `max_weight = 3` and up to 16% without a real cap, and
  `"auto"` by up to 17% without a real cap.

* C API: an `algorithm` number that names no method returns `RK_ERR_BADARG` with a message.
  Before, it ran the automatic choice without notice, also for the removed methods 2 and 7.

* `"chebyshev"` no longer stops with an "infeasible" error when its interior-point steps break
  down. It returns the best weights it reached with status 1, and the warning names the cause.
  A run with missing values that reaches the best fit rounding allows now ends with status 5, not 1.

* `"newton_kl"` prints nothing. Before, a degenerate spectrum printed a line even at
  `verbose = 0`.

* `"oris"` now returns the best weights it reached, not the last ones. It
  scores the start weights and every sweep on the weights it would return, by the metric that
  the run selects (`marginal_kl` by default). A larger `max_iterations` never returns a worse
  value of that metric. Before, a run on infeasible caps could drift: `marginal_kl` .0176 after
  1,000 sweeps and .0182 after 2,000. `best_weights` now equals the returned weights, and
  `best_iter` 0 means the start weights.

  Status 6 is new, `"best_reached"`: the run stopped before `max_iterations`, and the best
  weights miss the tolerance. `"oris"` returns it where it returned 5.
  Status 0 needs the metric under its tolerance and the `convergence` rule. A run that meets
  only an `absolute` tolerance under `stop_when = "all"` now returns 0, before 4.

  With `metric = "l1_weight"`, a run is scored on the weight change of each single sweep and
  returns the weights with the smallest one. Before, one check could add up to nine sweeps.

* `method = "auto"` keeps its `"newton_kl"` retry only when the retry is finite, inside the
  bounds and better by the selected metric (by `marginal_kl` for `"l1_weight"`). Before, the
  retry always replaced the first result: one run returned `marginal_kl` .996 for .057, another
  a weight of 121 over `max_weight = 10`. The retry never takes more steps than `max_iterations`.

* `max_iterations` alone caps every method, and a run that spends it without meeting its
  tolerance returns status 4. Before, `"sinkhorn"`, `"greg"`, `"chebyshev"` and `"newton_kl"`
  returned 1, and `"greenkhorn"`, `"logit"` and a stop of `"raking"` on the last allowed sweep
  could return 5. Status 1 now means a numerical failure or a rejected result.

  `"greg"` and `"logit"` stopped after 50 steps, `"chebyshev"` after 500, and `"newton_kl"` in R
  ran up to 50 steps for any `max_iterations`. All four now run up to `max_iterations`. The
  `"oris"` warm start of `"chebyshev"` counts toward it, and accelerated `"raking"` and
  `"greenkhorn"` never spend one evaluation too many.

  The C function `rk_calibrate()` rejects `inner_max_iter` below 1 for every method, and the
  field `outer_max_iter` of `rk_params_t` is gone.

* Warnings for status 4, 5 and 6 state what happened and give no advice. They no longer say
  "constrained optimum" or "fixed point". In Python, `convergence_used` has the new key
  `convergence_reason`, as in R.

* `convergence_reason` has one word per status, the same in R and Python: `"criterion"` (0),
  `"failed"` (1, before `"legacy"`), `"budget"` (4), `"stall"` (5, before `"stall_kl"` or
  `"stall_wchange"`) and `"best_reached"` (6).

* The 4-argument `design_effect()` is now accurate to rounding. `deff_H` no longer depends
  on the unit or the location of the outcome: before, `1e-8 * y` returned `deff_K`, and on
  a test set of 300 rows `1e8 + y` returned 45.94 where 1.0808 is correct. Light categories and light rows in
  nested margins are fitted without shrinkage, outcomes and weights near the limits of a
  double no longer give `NaN` or `Inf`, and `deff_H <= deff_K` holds without a tolerance.
  Dependent margins need no fallback, so the warning "rank-deficient" and the field
  `rank_def` of the C result are gone. More than 2,048 categories work. One million rows
  take less time than before.

* Tiny design weights, down to the smallest double (2^-1074), now give finite weights that
  carry the solved cell totals. All methods share one expansion from cell totals to rows,
  and it has no absolute cutoff. Before, a cell with a design total below 1e-10 kept its
  design weights in `"raking"`, `"sinkhorn"`, `"greg"` and `"chebyshev"`, and a subnormal
  total could return `Inf` or `NaN`. Example: 200 rows of design weight 1 and 200 of
  1e-320, two margins at 0.5 / 0.5, `min_weight = 0.1`. `"oris"` returned 200 `Inf`
  weights; all weights are now finite. `"raking"` returned finite weights, but
  `best_weights` held 200 non-finite values and the reported objective was 0; both are
  now correct. `"newton_kl"` and `"greenkhorn"` no longer round a supported tiny row to 0,
  and the `max_error` of `"newton_kl"` stays finite when the rows with a known category
  have a tiny total.

  `"chebyshev"` no longer returns a negative weight (about -1e-14, at worst -2e-4 on 1,500
  random inputs) when the caps are too low for the targets.

  A run that returns `NaN` or `Inf` in the weights or in `best_weights` now ends with
  status 1, and `harvest()` (R and Python) warns with the number of such weights. Before,
  it could report status 0.

  In `bounds_mode = "unit"`, a cell with a row outside the bounds is now filled from the
  design weights up to the total that the solver fitted. Example: design weights
  `(3.75, 2^-1074, .125, .125)` on `x x y y`, targets .375 / .625, `max_weight = 1.25`:
  the `x` rows were `(1.25, 0)` with status 5; they are now `(1.25, 0.25)` with status 0.

  `"oris"` and `"oris_soft"` hold the rows of a zero-target category at `min_weight` on
  every path, exactly 0 when `min_weight` is 0, and count that mass in the other margins.
  The linear path now changes to the log path when a factor becomes too small to divide
  by. The log path now reads the correct multiplier for a capped cell with an extreme
  ratio; before, it could treat the category as empty and damp its steps.

  Without rows in zero-target categories, the weights of all methods change in the last
  bits (largest relative change 8e-14 on 240 test runs); status and iteration counts of
  these runs do not change. With such rows, the log path of `"oris"` and `"oris_soft"` now
  starts without their mass, so a run that stops early can end at a slightly different
  fit. Largest change on a data set with 1.6 million rows: `scheduler = "greedy"` at
  `max_weight = 5` gives `margin_kl` .010744 (before .010734) and `max_error` .003725
  (before .003727). A
  `"chebyshev"` run that ends with status 1 because no weights meet the targets can return
  a different result, because its iteration is sensitive to the last bits of its start.

* Results no longer depend on the scale of the design weights. The core scales them to
  sum n before every solve, in the C API as in `harvest()`, so `d` and `2 * d` give the
  same weights and status. Very small and very large totals are now valid: `harvest()`
  used to reject a total below 1e-15. A design weight above 0 stays above 0.
  `design_effect()`, `diagnose_weights()`, `get_current_miss()` and `weighted_pct()` give
  the same result for any scale of the weights and accept weights up to the largest
  double. `harvest()` and `design_effect()` now report invalid weights with the core's
  messages, such as `total weight is zero or negative`.
* `harvest()` no longer has the argument `homotopy_end_factor` (R and Python). The last
  homotopy level of `"oris"` and `"oris_soft"` always solves at `max_weight`, so the
  returned weights, the score and the exit box use one cap. Before, any end factor other
  than 1 solved the last level at `max_weight * homotopy_end_factor` while the score and
  the exit box read `max_weight`, and a start factor such as 49 left the last level one
  ulp below `max_weight` (`homotopy_final_factor` 0.99999999999999989, now exactly 1).
  The entry check for the total weight capacity now reads `max_weight` and no longer the
  loosest level of the schedule. A capacity below `n` at `max_weight` stops at entry
  with the infeasible status. Before, it ran with a start factor above 1 and returned
  status 5 with weights that sum to 240 (n = 300, `max_weight` 0.8, start factor 2) or
  1200 (n = 2000, `max_weight` 0.6, start factor 2). Passing the old name now gives the
  "unknown argument(s) ignored" warning in R and a `TypeError` in Python.
* A negative `min_weight` now stops with `min_weight must be >= 0; got -1` for every
  method and both `bounds_mode` values, in `harvest()` (R and Python) and in the C API
  (status `RK_ERR_BADARG`). Before, the KL methods returned a weight of -1 with status 0.
  Example: design weights `c(1, 1, 0)` and `min_weight = -1` in `bounds_mode = "unit"`.
  `min_weight = 0` and `-0` stay valid.

* In `bounds_mode = "cell"`, a cell whose rows all have design weight 0 now counts at
  `min_weight`, not `max_weight`, in the capacity check at entry. No solver can lift such
  a cell, because weights stay multiples of the design weights. An input whose reachable
  capacity is below n now stops with `sum(U_c)=... < n=...` in every method. Example:
  a 2x2 table with one row per cell, design weights `c(1, 1, 1, 0)`, targets 0.5 / 0.5,
  `min_weight = 0` and `max_weight = 1.2`. Before, `"raking"`, `"chebyshev"`, `"logit"`,
  `"greg"`, `"oris"` and `"oris_soft"` returned status 5 and `sum(w)` 3.6. `"greenkhorn"`
  returned status 4 and `sum(w)` 3.6. `"newton_kl"` returned status 1, and each weight
  of 1.33 was above the cap. `"sinkhorn"` failed in its capacity bisection. Now all
  stop at entry and give one message.

  The check for a zero-start cell and a positive `min_weight` is now strict, in both
  modes. Before, `min_weight <= 1e-12 / n_c` passed it, and a run could return a weight
  of 0 below `min_weight`. It now stops and reports `X_init=0 but L_c=... > 0`.

* The status-0 check on the returned weights now reads the real weight change for
  `convergence = list(metric = "l1_weight")` and for the `pct` shorthand. Before, it read
  an unset value of 0, so it never demoted a run. A run whose last change stays at or
  above the tolerance now ends with status 5 instead of 0. For a relative rule (such as
  `plateau`) the tolerance is the fallback `tol_abs`, 1e-6. This affects `"oris"`,
  `"oris_soft"`, `"sinkhorn"` and `"raking"`. `method = "auto"` does not retry such a run
  with `"newton_kl"`, because only status 4 and the no-convergence status retry. On the
  8-observation test case `"oris"` at `max_weight = 2` returned status 0 with a last
  change of 0.08; it now returns status 5.

  `"logit"` now meets the tolerance you configure. With
  `convergence = list(rule = "threshold", pct = 1e-6, absolute = 1e-3, stop_when = "all")`
  it returned status 0 at `max_error` 3.3e-05; it now iterates to 1.7e-08.

  Accelerated `"raking"` now judges, counts, adapts and publishes only the iterate it
  keeps. An outer revert drops the reverted step: it skips the convergence check and the
  STALL count, restores the best iterate's adaptive SOR state, and reports the change
  to the restored weights, also when the budget ends right after the revert. After an
  AA rejection the metrics and the SOR state are those of the kept iterate. Some runs end
  with a different status or iteration count. On 1,984 test runs, 236 of 992 changed with
  SOR off and 820 of 992 with `sor = list(auto = TRUE)`. Example (8 observations, three
  binary margins, `max_iterations = 80`): status 0 after 12 iterations with a last
  change of 0.0034 before; status 5 after 13 iterations with 0.0018 now.

* A negative design weight is now an error, never silently used. Every method and
  `"auto"` return status 3 (R: error) that names the first bad row, for example
  `weights[0] = -0.1 is negative; design weights must be >= 0`. Before, a solve with
  one design weight of `-0.1` returned status 0 with a negative output weight (`"newton_kl"`
  dropped the row). `design_effect()` and `effective_sample_size()` also error on a
  negative weight when the sum is positive: `design_effect(c(-1, 2))` returned 10 and
  now fails (Python raises `ValueError`). `diagnose_weights()`, `get_current_miss()` and
  `weighted_pct()` (Python: `diagnose_weights()`) stop with "weights must be finite and non-negative".
  A weight of 0 or -0 stays valid.

* `bounds_mode = "unit"` now builds the cell box from the rows that can reach the cap.
  A row with design weight 0 cannot rise above `min_weight`, so the upper limit of a
  cell is `max_weight` times its rows with design weight above 0, plus `min_weight`
  times its other rows. Before, every row counted at `max_weight`. The solver then fit
  a cell mass that the exit could not return, and `max_error` stayed above the
  tolerance. On a 20-row fixture with four zero design weights and `max_weight = 3`,
  `"raking"` ended with status 5 and `max_error` 0.00704; it now returns status 0 below
  1e-6, and the zero rows stay at 0. `"cell"` mode and input with all design weights
  above 0 return the same weights bit for bit.

  One verdict changes in unit mode. A problem whose reachable capacity is below n
  now stops at entry with an infeasible status, for every method. Design weights
  `(1, 0, 1, 0)` on margin `x x y y`, `max_weight = 1.5`: `"raking"` returned
  `(1.5, 0, 1.5, 0)` with status 0 and sum 3; now `sum(U_c)=3 < n=4`. This includes
  `"newton_kl"`, which had no such check. With one category, design weights
  `(2, 0, 1 x 18)` and `max_weight = 1.02`, `"newton_kl"` returned status 0 with a weight of 2
  (above the cap); it now stops with `sum(U_c)=19.38 < n=20`.

* `"greg"`, `"logit"` and `"chebyshev"` no longer read or write outside their buffers
  when a margin has NA rows. Before, `"greg"` and `"logit"` could abort the process
  with "malloc(): corrupted top size" when the NA margin came last, and `"chebyshev"`
  read past the end of a buffer without an error. With the NA margin elsewhere,
  `"greg"` and `"logit"` counted the NA rows in the first category of the next margin,
  so their weights depended on the margin order. They no longer do. A `"logit"` run
  that reported status 0 from that miscounted system can now report status 5. The
  other methods return the same weights byte for byte.

* `bounds_mode = "cell"` (the default) now keeps the mean weight of every cell within
  `[min_weight, max_weight]`, with the sum of the weights at n. This holds for
  every method. Before, the exit
  scaled to sum n and nothing else, and that scale pushed a capped cell past its cap.
  Rows `x x` plus 8 `y`, targets `.5/.5`, `max_weight = 2`: `"oris"` and `"raking"`
  returned `x = 2.2222`, and `"greenkhorn"` returned `x = 2.5` with status 0. With
  targets `.1/.9` and `min_weight = .8`, `"oris"` and `"raking"` returned `x = .7547`.

  Now a cell outside its bounds moves to the nearest bound, and the others take up the
  difference through the same KL projection as `bounds_mode = "unit"`: here `x = 2`,
  `y = .75`, `max_error = .1`, status 5. Every row of that cell moves by one factor, so
  one row can still leave the limits when design weights differ inside its cell. Rows
  that share one weight within a cell end exactly inside the limits. If
  `min_weight > 1` or `max_weight < 1`, the limits win over sum n. Results that already
  meet the limits stay byte for byte the same. The `"oris"` checks
  now score the limited weights, so their stop point and best iterate can change where
  a limit binds.

* `marginal_kl` now has one definition. Per margin bin with target `T > 0` and achieved
  share `S` the term is `(S - T) - t * log((S + 1e-10) / t)` with `t = T + 1e-10`; a bin
  with `T = 0` adds `S`. The terms are summed over bins and margins. The `"oris"` convergence check, the cell metrics of every
  other solver and `result$margin_kl` all use it. Before, the ORIS check dropped bins
  with `S <= 1e-300` (start weights `(1e-100, 4/3, 4/3, 4/3)`, targets `.1/.9`: first
  check 22.83 against 1.9775 here; a zero bin could even give a negative KL), and
  `margin_kl` floored `S` at `1e-15`. A targeted level with no observations now counts
  as zero mass and gives a finite `margin_kl`; before it was `Inf`. ORIS now exits with
  `status = 2` (infeasible) when the total mass of a check is not positive.

* Every method now returns `status = 0` only when the run's selected convergence metric
  (`convergence$metric`), computed on the returned weights, meets its tolerance. Otherwise
  the status is 5 (`STALL`, weights valid), or 6 for `"oris"`. The tolerance is the one the
  stop test uses (`absolute`, or `pct` under `rule = "threshold"`, else `tol_abs`); a
  relative-change rule has no absolute part and is judged on `tol_abs`. Before, only
  `greenkhorn`, `logit` and `oris` (unit mode) re-checked, so `raking`, `sinkhorn`,
  `greg`, `chebyshev`, `newton_kl` and `oris_soft` could report 0 with a returned
  `max_error` above the tolerance (for example `newton_kl` on the stepstone K = 9 data,
  `max_error` 2.6e-4, is now 5).

* `"oris"` in `bounds_mode = "unit"` no longer rescales to sum n after the per-cell
  water-fill. The returned weights are `finalize_weights` applied once to the final
  iterate: one scale to sum n, then the water-fill. When a cell has no room, bounds win
  and the sum of weights may differ from n. Before, a rescale and a second clamp ran
  after the water-fill, which broke the normalize-then-bounds order.

* Every output-bounds projection is now the exact KL box projection
  `w_i = clamp(g * v_i, lo_i, hi_i)` with the total kept, through one kernel
  (`lbw::kl_box_project`, variable fixing). It replaces the greedy per-cell water-fill
  in `bounds_mode = "unit"` (all methods), the raking category fill, the `"oris_soft"`
  exit projection and the Chebyshev warm start. Before, a cell with one unit above
  `max_weight` and one below `min_weight` pinned both in one pass and lost mass (a
  cell `(10, .1)` with bounds `[.5, 2]` and mass 2.865 returned `(2, .5)` and not
  `(2, .865)`). Raking could also return a category unwritten (so above its cap) and
  send small positive buckets to the lower bound. A tiny unit next to a large one no
  longer overflows. `n_bounds_clamped` still counts units returned at a bound that
  differs from their input.

* Every solver now reports `max_error` from the weights it returns, by its own
  definition (see `?harvest`), in both `bounds_mode`s. Before, `raking`, `sinkhorn`,
  `greg` and `chebyshev` reported the solver iterate and not the weights after the
  exit scale to sum n and the unit water-fill (one margin `x x y y`, start weights
  `(2, 0, 1, 1)`, unit cap 1.5: they reported 0 or 7e-9 and returned a margin error
  of 1/14). `greenkhorn` refreshed only in unit mode and now does so in both.
  `newton_kl` scored an iterate that it discarded when more than 5% of the rows
  violated the bounds; it now scores the weights it returns. `mean_error`, `kl`,
  `chi2` and `grake_norm` follow `max_error` for the five solvers that report them
  from the cell metrics. The unit-mode status re-gate (`RK_OK` to `RK_ERR_STALL` when
  the returned error exceeds the absolute tolerance) now also runs in
  `bounds_mode = "cell"`, for `greenkhorn` and `logit`.

* Removed the dead ORIS `jacobi_log` option and its Jacobi snapshot path from the C++
  core. No caller set it, so the solver output stays the same.

* `accelerate = TRUE` now raises an error for every method without acceleration.
  Only `"raking"` and `"greenkhorn"` accept it. `"auto"` errors too. R, Python and
  the raw C API all behave the same. The message names the supported methods.
  Before, R and Python warned and dropped the flag. The raw C API ignored it.
  Calls with `accelerate = FALSE` do not change. One C++ predicate
  (`lbw::accelerate_supported`) owns the method list.

* BREAKING: removed the SRAA (Anderson) acceleration path from `"oris"` and
  `"oris_soft"`. It iterated the uncapped fixed-point map and applied the cap once
  at the end of each homotopy level, so `oris_soft` returned what `oris` returned,
  and the returned fit was worse than the plain iteration whenever the cap bound
  (on the full Stepstone data the accelerated `marginal_kl` stayed at 1.24e-2 from 10
  to 20,000 iterations, while the plain path reached 5e-3 by 20). ORIS carries the
  capacity multipliers and, in `"oris_soft"`, the ALM multipliers, so it is not a
  fixed-point map of the log factors alone. `accelerate = TRUE` is now an error for
  both methods.

* `method = "auto"` no longer runs ORIS with acceleration.

* `"oris"` and `"oris_soft"` now report `max_error`, `mean_error`, `kl`, `chi2` and
  `grake_norm` computed once from the weights they return. Before, `"oris_soft"`
  reported the error of the iterate before the ALM projection and the bounds step
  (for example `.001801` against `.004228` on the returned weights).

* `"oris"` and `"oris_soft"` now score every convergence check on the weights they
  would return at that point: the `"oris_soft"` projection, then the scale to sum n
  and the bounds step. The stopping test, the best iterate and `best_error` use this
  score. Before, they read the iterate before the projection. On rows `x y y y` with
  target `.63/.37`, `max_weight = 2.5` and `convergence = list(absolute = .002)`,
  `"oris_soft"` stopped with status 0 after 1 iteration, but the returned weights
  missed the margin by .005. Now it reports status 4 (budget). `best_weights` now
  goes through the same exit as the returned weights, so in `"oris_soft"` it stays
  within the caps, and `best_error` is its error. Before, `best_error` could differ
  from it by 13% to 100% in `bounds_mode = "unit"`.

* fix(calibration): a category with a positive target and no positive start weight (for example `design_weights = c(0, 4/3, 4/3, 4/3)`, `min_weight = 0`, target `x = .1, y = .9`) now returns structural infeasibility, and `harvest()` raises an error. Before, every method except `chebyshev`, `raking` and `newton_kl` returned status 0 with the start weights unchanged and `max_error` 0.1. The check runs once in the shared pre-entry validation, so all methods follow it. The error text names the margin and category ("structural zero"), for every method including `oris`, `oris_soft`, `auto` and `raking`. (GH #1, leafblower-5gyp.2)

# leafblower 0.1.1

* fix(design_effect): the 4-argument `design_effect()`'s Henry & Valliant (2015) Eq 3.5
  calibration design matrix omitted the constant/intercept column, so its "GREG
  residuals" were not true GREG residuals (the reference cell's residual equaled its raw
  outcome), and the returned `deff_H` could exceed `deff_K` — a mathematical
  impossibility once the intercept is nested in the calibration model. On the documented
  seed-2024, uniform-weight fixture the value moves from `8.2930209003` to
  `0.1976715311`, matching an independent PracTools/glm oracle. Any `deff_H` value
  recorded from a 4-argument `design_effect()` call under 0.1.0 or an earlier 0.1.1 build
  is superseded by this fix. (leafblower-xfz4)

* Wired `python/pyproject.toml`'s `readme` field (symlinked to the repo-root `README.md`)
  so the PyPI project page renders a long description — `0.1.0`'s PyPI upload shipped
  with no `readme` field and rendered an empty project page.

# leafblower 0.1.0

* Removed dead over-relaxation knobs `gk_omega`, `sk_omega`, and `sk_omega_mode_id` (e65t.2/e65t.3/e65t.4 NO-GO experiments). ABI shrunk from 288B to 264B; `harvest()` arity reduced from 43 to 40 positional C args.

* ORIS SOR: `omega_mode_id=2` (iterate-change θ₂) is now the default. The v1 marginal-residual estimator stalled on bounded problems (mj1p.2 redux); v2 uses free-coordinate iterate-change ‖ΔX_free‖² which is feasibility-agnostic. Ship gate e18t.9 SHIP: 240 vs 350 iters on T2 unconstrained, 50 vs 140 iters on bounded stepstone. R, Python, and C APIs all default to mode-2.

* BREAKING: solver method "ieppa"/"ieppa_soft" renamed to "oris"/"oris_soft" (ORIS — Over-Relaxed Iterative Scaling). No alias; update calls. Algorithm, numeric output, and enum values unchanged.

* `design_effect()` (R) and `design_effect()` (Python) now share a single C++17
  core implementation (`src/design_effect.cpp`). Both 1-argument Kish (1965) and
  4-argument Henry & Valliant (2015) Eq 3.5 calibration design effects produce
  byte-identical output across languages by construction. Previously the 4-argument
  form was R-only and used a Cochran (1977) reliability-weight variance ratio that
  diverged from the H&V 2015 paper it claimed to implement. (leafblower-on7a v3)

* harmonize(chebyshev): align c_api.cpp ieppa warm-start floor to r_bridge.cpp source-of-truth (5 not 50). Restores mirror invariant declared at c_api.cpp:352 'mirrors r_bridge.cpp:628-657'; was hand-copy typo at c_api.cpp:359. Fixes latent floor mismatch; only triggers when `inner_max_iter < 50` (i.e. `max_iterations < 500`). Does NOT close the stepstone chebyshev R-Py divergence (separate cause tracked in leafblower-8u2y). Closes leafblower-2apm.4.

* fix(ieppa_soft)!: harmonize R/Python `capacity_mu` ALM scaling — R now uses `estimate_M_cell()` matching c_api path (Py-winner per leafblower-yh0l benchmark; was: exact `M_cell/n` via `build_cell_table.capacity_mu_auto`, ~14× tighter at K>8 fulldata, slower convergence on production scale).

## Breaking changes

* `harvest()` default changed: `sor` is now `NULL` (disabled) instead of
  `list(auto = TRUE, omega_min = 0.3)`. SOR caused 2–3× slowdowns at loose
  bounds (`max_weight ≥ 5`, `K ≤ 3`) — the common calibration scenario.
  To opt in: `harvest(..., sor = list(auto = TRUE))`.

* `anesrake()` now defaults to `choosemethod = "ieppa"` (was `"rake"` which triggered a deprecation warning).

## Newton-KL calibration

* Epic-Dβ verdict: **PARTIAL** — Newton-KL pipeline shipped with LM scale-invariant
  damping (Marquardt gain ratio), truncated-SVD pseudoinverse (LAPACK `dsyevd`),
  and Steihaug-CG trust-region in retained subspace. LM damping adapts via gain-ratio
  ρ (ρ>0.75 ⇒ Δ ×2; ρ<0.25 ⇒ Δ ÷4), with LSE stabilization in dual evaluation
  and weight recovery (fixes NaN weights on K=20 severe-skew). Best-iterate fallback
  rolls back rank-deficient drift; `LEAFBLOWER_NEWTON_TRACE` audit shows fires
  across all scenarios (25 T1/T4/T5, 3 T7-K4, 9 T2-stepstone, 37 regression).
  Diagnostic fields: `n_projected_dims` (truncation ratio `1e-8 × λ_max`), `lm_mu_final`.
  Stepstone K=9 basin floor at ~2.6e-4 appears intrinsic to dual landscape
  (from 2.79e-4 master, 6.5% improvement). Full regression FAIL=0 outside
  documented basin; T7 K=4 over-projection PASS (2.84e-7); kk1204 K=20 severe-skew
  converges status=0 at gap=6.24e-2 (vs master diverged). Closure to <1e-4
  deferred to Epic-E (continuation methods, multi-start, alternative algorithm).

## Breaking changes

* `harvest()` parameter `jacobi_sweep` removed. The parameter has been
  C++-inert since its introduction (the underlying sweep order is always
  Gauss-Seidel). Callers passing `jacobi_sweep=` get the warning
  "harvest: unknown argument(s) ignored".

* `harvest(method="greenkhorn", accelerate=TRUE)` and `harvest(method="raking", accelerate=TRUE)`:
  calibrated weights will differ from previous versions. The prior SQUAREM/CBB
  acceleration overshot the bounded optimum (greenkhorn: 35% worse quality than plain).
  Replaced by Safeguarded Regularized Anderson Acceleration (SRAA-m, m=5), which
  guarantees quality >= plain per super-step. Reproducible pipelines using
  `set.seed() + accelerate=TRUE` will produce different (more accurate) results.

* **AUTO routing for K≥5 severe-skew problems** (`max_T/min_T > 5`): `harvest(method="auto", ...)`
  now selects `method="ieppa"` with `accelerate=TRUE` instead of `method="newton_kl"`.
  Motivated by Epic-Dβ kk1204 K=20 evidence (Newton-KL converges to high-error fixed point
  at gap=6.24e-2 on severe-skew). Moderate-skew K≥5 (max_T/min_T ≤ 5) still routes to
  Newton-KL. Affected users: AUTO callers with K≥5 categorical strata and order-of-magnitude
  target imbalance. Migration: pin `method="newton_kl"` explicitly to retain prior behavior.

* `harvest()` now errors on a bare `weights=` argument (previously silently ignored via the
  generic unknown-argument warning) — rename to `design_weights=`.

## Acceleration

* Replaced SQUAREM/CBB with SRAA-m (Type II Anderson Acceleration, window m=5) for
  `method="greenkhorn"` and `method="raking"`. SRAA-m fixes the 35%/9% quality
  regression on bounded calibration problems. Uses 2 F-evals/accepted step vs
  SQUAREM's 3. Automatic restart on residual divergence (||R_k||^2 > 4*||R_{k-1}||^2)
  and Tikhonov regularization on the m*m Gram system.

## Breaking changes

* **Convergence API redesigned** — `criterion` key replaced by `metric` + `rule`:
  - **Default changed** to `metric = "max_err"`, `rule = "improvement"`, `tol = 0.001`
    (was: `pct = 0.001`, i.e., l1_weight plateau). To restore the old `pct` default:
    `convergence = list(pct = 0.001)` (still accepted as a shorthand).
  - `convergence[["criterion"]]` is removed. Replace with `metric`.
  - `convergence[["pct"]]` is now a shorthand for `metric="l1_weight"` +
    `rule="plateau"`. Previously it controlled an L1 weight-change threshold.
  - Valid `metric` values: `"max_err"`, `"mean_err"`, `"kl"`, `"chi2"`,
    `"grake_norm"`, `"l1_weight"`.
  - Valid `rule` values: `"improvement"`, `"threshold"`, `"plateau"`.
  - `tol` replaces the implicit tolerance in `pct`/`absolute` shortcuts.
  - Python `harvest()` convergence API updated in lockstep.

* **`pct_change` removed from result** — renamed to `l1_weight_change` to
  match the field name in the C struct (`rk_result_t::l1_weight_change`).
  Update any code reading `attr(result, "result")$pct_change` or
  `df.attrs["result"]["pct_change"]` to use `l1_weight_change`.

* `method="ieppa"` now runs the paper-faithful algBCD (Chu, Liang, Toh &
  Yang 2022, arXiv:2011.14312) at C=0, using cell-compressed representation
  with log-space Sinkhorn factors and a capacity BCD block. The previous
  implementation was an IPF+Dykstra hybrid misnamed "iEPPA"; it is renamed
  `method="raking"`.

* New `method="raking"` exposes the renamed classical IPF+Dykstra hybrid
  (Deming-Stephan 1940 / Csiszár 1975 cyclic IPF + Boyle-Dykstra 1986
  additive projections). Same implementation as pre-rename `method="ieppa"`.

* `method="auto"` continues to route to `method="ieppa"` (now the faithful
  algBCD).

## New features

* Pluggable convergence via `convergence = list(metric = "kl", rule = "threshold", tol = 1e-4)`:
  six metrics (`max_err`, `mean_err`, `kl`, `chi2`, `grake_norm`, `l1_weight`),
  three rules (`improvement`, `threshold`, `plateau`). `stop_when` controls
  whether any or all conditions must fire.

* `convergence_used` nested list in `attr(result, "result")$convergence_used`
  (R) and `df.attrs["result"]["convergence_used"]` (Python) documents the
  metric, rule, tol, and `fired_at_iter` that caused the solver to stop.

* Six quality metrics always returned in `attr(result, "result")`:
  `max_error`, `mean_error`, `kl`, `chi2`, `l1_weight_change`, `grake_norm`.

* SOR adaptive under-relaxation for iEPPA via `sor` argument (default:
  auto-enabled). Diagnostics in `attr(result, "result")$sor`.

* Best-iterate tracking: `attr(result, "result")$best_weights` populated
  with weights at minimum observed marginal error.

* Python `harvest()` updated with matching `convergence` and `sor` arguments;
  new result fields exposed via `df.attrs["result"]`.

* Cell-compressed computation: faithful iEPPA operates at cell-level
  (unique (g_1,...,g_K) tuples) rather than observation-level, yielding
  up to 1000× speedup on surveys with low tuple diversity.
