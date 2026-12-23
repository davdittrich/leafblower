#' Generate calibrated weights (drop-in for autumn::harvest)
#'
#' @param data A data frame containing columns to calibrate.
#' @param target A named list of named numeric vectors (variable -> proportions). A target is a
#'   share of the weight of the rows without a missing value in that variable. The proportions of
#'   a variable must sum to 1 within 1e-6; they are divided by their sum. Every value in the data
#'   needs a target: a value without one is an error. Use a target of 0 for a level that should
#'   get no weight. When no weights within the bounds meet the targets, rows of such a level can
#'   still get weight, because this can fit the other targets better.
#' @param min_weight Lower bound on weights. Default 0 (no lower bound). Must be finite
#'   and at least 0; a negative value stops with an error for every method.
#' @param max_weight Upper bound on weights. Default 5.
#' @param method Calibration method (ORIS: Over-Relaxed Iterative Scaling). One of
#'   \code{"oris"} (default: over-relaxed iterative scaling with hard caps, then a
#'   margin-KL refinement),
#'   \code{"auto"} (runs \code{"oris"}. When it misses its tolerance, \code{"newton_kl"} runs too and
#'   the better fit is returned. No second run follows status 6 with the metric \code{"marginal_kl"}.
#'   Without missing values, the fit of \code{"oris"} is then proven to be within .1\% of the best one.
#'   With missing values it is not proven best when the targets cannot be met),
#'   \code{"raking"} (iterative proportional fitting that trims the weights inside each step), \code{"sinkhorn"} (KL Bregman Dykstra),
#'   \code{"greg"} (Newton QP, Deville-Sarndal 1992), \code{"chebyshev"}
#'   (L-infinity LP via IPM), \code{"greenkhorn"} (greedy coordinate-descent IPF -- Altschuler-Weed-Rigollet 2017;
#'   each step takes the margin with the largest KL to its targets within the bounds; supports
#'   \code{accelerate=TRUE}. Distinct from \code{scheduler="greedy"} on raking,
#'   which sorts all K margins but still sweeps all per round),
#'   \code{"logit"} (Newton calibration with a logistic link: the bounds hold without
#'   clamping; see \strong{Logit calibration} for the distance it minimizes).
#' @param verbose Integer verbosity: 0=silent, 1=progress, 2=debug.
#' @param max_iterations Largest number of steps of every method: sweeps, Newton steps or
#'   interior-point steps. The \code{"oris"} warm start of \code{"chebyshev"} counts toward
#'   it. A run that spends it without meeting its tolerance returns status 4. Default 500.
#'   The unit is one sweep over all margins. \code{"raking"} also counts the sweeps that
#'   \code{accelerate} rejects. \code{"greenkhorn"} counts single margin steps, and with
#'   \code{accelerate = TRUE} evaluations of as many steps as there are margins.
#'   \code{"oris"} with the metric \code{marginal_kl} lowers the margin KL further when its
#'   sweeps stall. The sweeps and this refinement each count from the sweep where the refinement
#'   starts. If no proof ends the sweeps, both can use the rest of \code{max_iterations}.
#' @param start_weights Starting weights vector or NULL (uniform). Any positive scale:
#'   the core scales them to sum n.
#' @param attach_weights If TRUE, return data frame with weights column. Default TRUE.
#' @param weight_column Name of weight column. Default "weights".
#' @param convergence Named list controlling the stopping criterion. Accepted keys:
#'   \itemize{
#'     \item \code{metric}: quality metric to monitor. One of \code{"max_err"},
#'       \code{"mean_err"}, \code{"kl"}, \code{"chi2"},
#'       \code{"grake_norm"}, \code{"l1_weight"}, \code{"marginal_kl"}. The default depends on
#'       the method, see below.
#'       \code{"l1_weight"} is the weight change of the solver from one step to the next.
#'       Status 0 needs that change below the tolerance. \code{greg}, \code{chebyshev},
#'       \code{greenkhorn} and \code{logit} do not measure it, so \code{"l1_weight"} and
#'       \code{pct} are an error for them.
#'     \item \code{rule}: stopping rule. One of \code{"improvement"} (default) --
#'       stop when metric improves by less than \code{tol} relative; \code{"threshold"} --
#'       stop when metric falls below \code{tol} absolutely; \code{"plateau"} --
#'       stop when metric changes less than \code{tol} over a window. \code{"improvement"} and
#'       \code{"plateau"} do not end a run that misses its tolerance while its factors still
#'       move the weights toward the targets. They also end a run whose fit counts as exact: a value of
#'       \code{kl}, \code{marginal_kl} or \code{chi2} below 1e-15, or of another metric below 2.2e-8.
#'       A lower \code{absolute} replaces this limit.
#'     \item \code{tol}: tolerance value (default \code{0.001}).
#'     \item \code{stop_when}: \code{"any"} (default) or \code{"all"}.
#'   }
#'   Shorthand keys (each sets rule and tol; \code{pct} also sets the metric):
#'   \itemize{
#'     \item \code{pct}: sets \code{metric="l1_weight"}, \code{rule="plateau"},
#'       \code{tol=pct}. Example: \code{list(pct = 0.001)}.
#'     \item \code{absolute}: sets \code{rule="threshold"},
#'       \code{tol=absolute}. Example: \code{list(absolute = 1e-4)}.
#'     \item \code{improvement}: sets \code{rule="improvement"},
#'       \code{tol=improvement}. Example: \code{list(improvement = 0.001)}.
#'   }
#'   Shorthands and explicit keys may be combined; explicit keys override shorthand
#'   defaults. Without any key, \code{rule="improvement"} and \code{tol = 0.001} apply. When no
#'   \code{metric} (or \code{pct}) is named, also with \code{absolute} or \code{improvement}, the
#'   metric is that of the method:
#'   \itemize{
#'     \item \code{oris}, \code{auto}, \code{raking}, \code{newton_kl}, \code{greenkhorn},
#'       \code{sinkhorn}: \code{marginal_kl}
#'       (calibration quality: sum_k sum_j t_kj log(t_kj/achieved_kj), each share plus
#'       1e-10; a sum of terms that are never negative, exact also near a perfect fit).
#'     \item \code{greg}: \code{chi2}.
#'     \item \code{chebyshev}, \code{logit}: \code{max_err}.
#'   }
#'   \code{marginal_kl} grows with the square of the share errors: below the tolerance
#'   \code{tol}, a share can still miss its target by up to \code{sqrt(tol / 2)}, for example
#'   .0007 with \code{absolute = 1e-6}. For a limit on the share errors, name the metric:
#'   \code{list(metric = "max_err", absolute = 1e-6)}.
#'
#'   \strong{A tolerance out of reach:} \code{oris} and \code{sinkhorn} stop when the fit is flat and they can
#'   prove that no weights within the bounds meet the tolerance. The value of the metric can then be higher than
#'   after all of \code{max_iterations}. There is no such proof for \code{l1_weight}.
#'
#'   \strong{chi2 cross-solver note:} chi2 is not directly comparable
#'   across methods. ORIS uses unnormalized cell mass as \code{W_total};
#'   raking uses \code{n}. Use chi2 as a convergence criterion
#'   within one method; do not compare values across methods.
#'
#'   \strong{chebyshev note:} \code{method="chebyshev"} minimizes the largest margin error. Many
#'   weights can share the smallest such error; it returns those with (nearly) the lowest margin KL. This choice is
#'   made at the error that the first part of the run reached: a slightly larger error can allow a much lower KL, and
#'   with missing values the choice is only a local minimum. There is no such choice when the tolerance is met, when
#'   \code{max_iterations} ends the first part, or with another \code{metric}. Its
#'   interior-point steps ignore \code{rule}; its \code{"oris"} warm start uses \code{rule} and
#'   \code{stop_when}. \code{metric} selects which of its candidates it returns; the default is
#'   \code{max_err}. With another metric this is often the \code{"oris"} warm start. The warm start
#'   takes up to 50 iterations: with \code{max_iterations} of 50 or less the run ends inside it and
#'   returns the best weights of the warm start.
#' @param bounds_mode One of "cell" (default) or "unit". Controls per-observation
#'   vs cell-aggregate bound enforcement. A cell is one combination of the margin
#'   categories. \code{"cell"} keeps the mean weight of every cell within
#'   \code{[min_weight, max_weight]} and \code{sum(weights) = n}: a cell outside its
#'   bounds moves to the bound and the other cells take up the difference. The weights
#'   in a cell keep their ratios, so a single weight can fall outside the bounds when
#'   design weights differ within its cell. \code{"unit"} keeps every single weight
#'   within the bounds and \code{sum(weights) = n}. Methods that return the
#'   weights closest to the design weights (all but \code{"raking"} and \code{"chebyshev"})
#'   then return the closest ones under these bounds. They are farther from the design
#'   weights than those of cell mode, where single weights can pass the cap.
#'   Bounds whose cell box cannot hold a total of n stop at entry with an infeasible status. In unit mode a row with design
#'   weight 0 stays at \code{min_weight}, so only rows with design weight above 0 count
#'   at \code{max_weight} in the cell box. In unit mode a problem stops with an
#'   infeasible status at entry when the weights the box can reach sum to less than n.
#'   The same stop applies in cell mode, where a cell
#'   whose rows all have design weight 0 counts at \code{min_weight}, not
#'   \code{max_weight}. A positive \code{min_weight} on such a cell is infeasible.
#' @param scheduler Order of the margins in a sweep of \code{method="raking"}:
#'   \code{"round_robin"} (default) or \code{"greedy"} (largest error first).
#'   With \code{accelerate} the order changes only between two extrapolations. \code{"greedy"} with
#'   any other method stops with an error.
#' @param accelerate \code{TRUE}, \code{FALSE} or \code{NULL} (default: \code{TRUE} for
#'   \code{"raking"}, \code{FALSE} for \code{"greenkhorn"}).
#'   \code{"raking"}: after two sweeps SQUAREM (Varadhan & Roland 2008) extrapolates the factors of the
#'   categories. The next sweep starts from there and counts only when it does not raise the margin KL.
#'   Each sweep uses one of \code{max_iterations}, also a sweep that does not count.
#'   \code{accelerate = FALSE} gives classical raking. It often needs two to three times as many
#'   sweeps when weights within the bounds meet the targets. When none do, it often stops sooner, but
#'   its margin KL is often slightly higher. The weights of the two forms can differ slightly.
#'   \code{"greenkhorn"}: Anderson acceleration of the log factors.
#'   \code{TRUE} with any other method, \code{"auto"} included, is an error.
#' @param ridge_lambda Tikhonov ridge penalty on the dual lambda (default 0.0 = off).
#'   Only \code{"newton_kl"} reads it: it adds \code{ridge_lambda} to the diagonal of
#'   the Hessian before factorization. All other methods ignore it.
#' @param add_na_proportion What to do with the rows that have a missing value in a margin.
#'   \code{FALSE} (default): these rows keep a weight, and their total share is free. The
#'   targets are met among the rows with a value. \code{TRUE}: their share is held at their
#'   share of the design weights, and the targets are met among the other rows. An error is
#'   raised if a margin has no row with a value. A level with the name \code{"NA"} is an
#'   ordinary level.
#' @param auto_collapse When \code{TRUE}, automatically merge rare categories
#'   (target proportion < 0.01 or fewer than 30 observations) into an
#'   \code{"__other__"} bin across all target variables. The returned column keeps its
#'   values. Default \code{FALSE}.
#' @param collapse_vars Optional character vector of target variable names to
#'   collapse. When supplied it \emph{always} takes effect (rare categories in
#'   those variables are merged into \code{"__other__"}), independent of
#'   \code{auto_collapse}. \code{NULL} (default) collapses nothing unless
#'   \code{auto_collapse = TRUE}, in which case all target variables are scanned.
#' @param target_map Passed through for data-frame target format handling.
#' @param design_weights Optional design weights vector. When non-NULL and
#'   \code{start_weights} is NULL, used as starting weights. Any positive
#'   scale: the core scales them to sum n. Length must equal \code{nrow(data)}.
#' @param ... Additional arguments ignored.
#' @return data frame with weights column if \code{attach_weights=TRUE}, else a numeric
#'   vector of length \code{n}. In both cases the object carries attributes:
#'   \describe{
#'     \item{\code{result}}{Named list of solver diagnostics. Key fields:
#'       \itemize{
#'         \item \code{status}: integer status code. 0=converged (RK_OK): the run's
#'           selected convergence metric, computed on the returned weights, meets its
#'           tolerance, and the \code{convergence} rule is met;
#'           1=numerical failure or rejected result (RK_ERR_NOCONV). When a log-space
#'           overflow stops \code{"oris"}, the best weights
#'           reached before it are returned;
#'           2=infeasible (RK_ERR_INFEAS); 3=bad argument (RK_ERR_BADARG);
#'           4=\code{max_iterations} spent before the convergence criterion was met
#'           (RK_ERR_BUDGET);
#'           5=stopped early without progress, the selected metric misses its tolerance
#'           (RK_ERR_STALL, not \code{"oris"});
#'           6=best reached, \code{"oris"} only
#'           (RK_ERR_BEST_REACHED): the run stopped before \code{max_iterations}, and
#'           the best weights it reached miss the tolerance.
#'         \item \code{iterations}: number of outer iterations completed.
#'         \item \code{max_error}: maximum marginal error at the returned weights,
#'           recomputed from them at exit in both \code{bounds_mode}s, for every method:
#'           \code{max |achieved / D - target|}, with D the weight of the rows without a
#'           missing value in the variable.
#'         \item \code{margin_kl}: sum over the variables of the Kullback-Leibler divergence of
#'           the achieved shares from the targets, at the returned weights.
#'         \item \code{weight_kl}: Kullback-Leibler divergence of the returned weights from equal
#'           weights, not from the design weights: the mean of \eqn{w \log w}{w log w}, with \eqn{w}
#'           scaled to mean 1.
#'         \item \code{l1_weight_change}: L1-normalized weight change sum|dw|/n.
#'           With \code{metric = "l1_weight"} it is the change of the returned sweep and
#'           equals \code{best_error}. With another metric it is measured over the last
#'           convergence-check interval: sum|dX|/W_input (total input weight) for
#'           \code{oris}, and sum|dw|/n for \code{sinkhorn}. For \code{raking} it is the
#'           change sum|dw|/n of the last sweep that counts.
#'           Computed start-to-final (calibrated minus input,
#'           sum|dw|/n) for \code{logit}. Reported as \code{0} for \code{greg},
#'           \code{chebyshev}, \code{newton_kl}, and \code{greenkhorn} (not tracked
#'           by those solvers).
#'         \item \code{grake_norm}: survey-grake normalized residual
#'           max_k|misfit|/(1+|pop|).
#'         \item \code{convergence_used}: Named list with \code{metric}, \code{rule},
#'           \code{tol}, and \code{fired_at_iter}. \code{tol} is the tolerance that ended the run, or the one
#'           that the run misses. \code{newton_kl}, \code{logit}, \code{chebyshev} and \code{greg} test only
#'           the absolute tolerance (1e-6 when none is set).
#'         \item \code{convergence_used$solver_objective}: for \code{oris}, \code{raking},
#'           \code{sinkhorn}, \code{greenkhorn} and \code{newton_kl} the distance of the returned
#'           weights \eqn{w} from the design weights \eqn{d}, both with sum \code{n}: the sum of
#'           \eqn{w \log(w/d) - w + d}{w log(w / d) - w + d} over the rows with a design weight above 0,
#'           divided by \code{n}. No term is negative. Rows with design weight 0 add nothing: their
#'           distance has no finite value, and in unit mode they stay at \code{min_weight} in every
#'           solution. If all design weights are above 0, this is the Kullback-Leibler divergence.
#'         \item \code{best_error}: the value of the selected metric
#'           (\code{convergence_used$metric}) for the returned weights. Every method
#'           scores the start weights and its iterates on the weights it
#'           would return at that point (\code{sum(w)=n}, then the bounds step) and returns
#'           the best one. \code{best_iter} is its iteration (0 = the start weights), and a
#'           larger \code{max_iterations} never returns a worse value. Exception: \code{"oris"} stops when it proves that
#'           no weights within the caps meet the targets, and can then return a margin KL up to
#'           about .1% higher. \code{"sinkhorn"} and
#'           \code{"greenkhorn"} score iterations 1 to 10 and every 10th one after that, the
#'           other methods every iteration. For \code{"l1_weight"} it is the smallest weight
#'           change of one sweep, not a property of \code{best_weights}.
#'           Surfaced verbatim in the warning for status 4, 5 and 6.
#'         \item \code{best_weights}: numeric vector (length \code{n}), equal to the
#'           returned weights.
#'         \item \code{convergence_used$convergence_reason}: Character.
#'           Why the solver exited: \code{"criterion"} (convergence criterion met),
#'           \code{"failed"} (numerical failure or rejected result, status 1),
#'           \code{"budget"} (\code{max_iterations} spent before the criterion was met),
#'           \code{"stall"} (stopped early without progress), or
#'           \code{"best_reached"} (status 6).
#'       }
#'     }
#'     \item{\code{algorithm}}{Character name of the solver used.}
#'     \item{\code{iterations}}{Convenience alias for \code{result$iterations}.}
#'   }
#' @details
#' \strong{Greenkhorn}: \code{method="greenkhorn"} implements the
#' Altschuler-Weed-Rigollet (2017) greedy coordinate-descent Sinkhorn variant.
#' Each step takes the single margin with the largest KL to its targets, exactly and
#' within the bounds -- unlike raking, which sweeps all K margins every round. The
#' solver keeps one log factor per category, so a solvable problem gives the weights
#' closest to the design weights. When the fit is flat (not needed with
#' \code{accelerate=TRUE}) and the solver proves that no weights within the bounds
#' meet the targets, it stops with status 5 and its best fit.
#' \code{accelerate=TRUE} applies SRAA-m to the log factors.
#'
#' \strong{Logit calibration}: \code{method="logit"} returns the weights within the bounds
#' that meet the targets and are closest to the design weights. For the summed weight
#' \eqn{w}, the design weight \eqn{D} and the bounds \eqn{L} and \eqn{U} of each
#' combination of categories, the distance is the sum of
#' \eqn{(w-L)\log((w-L)/(D-L)) + (U-w)\log((U-w)/(U-D))}{(w-L) log((w-L)/(D-L)) + (U-w) log((U-w)/(U-D))}.
#' The solver uses at least \eqn{.01 D} for \eqn{D-L} and \eqn{U-D}, and then scales both
#' to the sum \eqn{U-L}. With equal design weights this is the logit distance of Deville
#' and Sarndal (1992), as in \code{autumn::calibrate()}. With unequal design weights it is
#' not, because \code{min_weight} and \code{max_weight} limit the weight, not its ratio to
#' the design weight. With a large \code{max_weight} the result approaches raking. A
#' logistic link holds the bounds without clamping. Most runs need 5 to 35 Newton steps.
#' @examples
#' \dontrun{
#' df  <- data.frame(sex = factor(sample(c("M","F"), 500, TRUE)))
#' tgt <- list(sex = c(M = 0.5, F = 0.5))
#'
#' # Greenkhorn (greedy coordinate-descent IPF)
#' r_grk <- harvest(df, tgt, method = "greenkhorn")
#'
#' # Newton calibration with a logistic link
#' r_logit <- harvest(df, tgt, method = "logit")
#' }
#' @export
harvest <- function(
  data,
  target,
  min_weight       = 0,
  max_weight       = 5,
  method           = "oris",
  verbose          = 0,
  max_iterations   = 500,
  start_weights    = NULL,
  attach_weights   = TRUE,
  weight_column    = "weights",
  convergence      = list(),
  bounds_mode      = "cell",
  scheduler        = c("round_robin", "greedy"),
  accelerate       = NULL,
  add_na_proportion = FALSE,
  auto_collapse    = FALSE,
  collapse_vars    = NULL,
  target_map       = NULL,
  design_weights   = NULL,
  ridge_lambda = 0.0,
  ...
) {
  # RVAL.2: warn on unknown ... args (typos / removed params)
  dots <- list(...)
  # RVAL.4: bare weights= is a plausible-but-wrong typo for design_weights= --
  # silently falling into ... would produce a plausible-but-wrong unweighted
  # result with only a non-fatal warning (SC3); reject it hard, ahead of the
  # generic unknown-arg warning below.
  if ("weights" %in% names(dots))
    stop("leafblower: unrecognized argument 'weights' -- did you mean 'design_weights'? ",
         "harvest() takes per-observation design weights via design_weights=, not weights=.",
         call. = FALSE)
  if (length(dots) > 0L)
    warning("harvest: unknown argument(s) ignored: ",
            paste(names(dots), collapse = ", "), call. = FALSE)

  # Not-in-v1 hard stops
  target  <- parse_target(target, target_map)

  # Validate data: must be a non-empty data.frame
  if (!is.data.frame(data) || nrow(data) == 0L)
    stop("leafblower: 'data' must be a non-empty data.frame", call. = FALSE)

  margins <- .margin_view(data, target)

  # --- 81bx: auto_collapse -- merge rare categories into __other__ ---
  # CR-F2 (dtkn.2): explicit collapse_vars ALWAYS takes effect. The prior
  # `!isFALSE(auto_collapse)` guard was dead -- auto_collapse defaults FALSE, so
  # `!isFALSE(FALSE)` is FALSE and a bare collapse_vars silently no-op'd.
  if (isTRUE(auto_collapse) || !is.null(collapse_vars)) {
    vars_to_collapse <- if (!is.null(collapse_vars)) collapse_vars else names(target)
    # CR-F2 (dtkn.2): a collapse_vars entry naming no target variable is the same
    # silent-no-op class this ticket fixes -- surface it loudly.
    if (!is.null(collapse_vars)) {
      unknown_cv <- setdiff(collapse_vars, names(target))
      if (length(unknown_cv) > 0L)
        warning("collapse_vars: no target margin named ",
                paste0("'", unknown_cv, "'", collapse = ", "),
                "; ignored", call. = FALSE)
    }
    vars <- intersect(vars_to_collapse, names(target))
    margins[vars] <- lapply(margins[vars], .collapse_rare)
  }

  method  <- map_method(method, verbose)
  conv    <- parse_convergence(convergence)
  # CR-D2 (dtkn/j7x8.2): reject NA/non-finite iteration budgets and bounds before
  # they reach the C layer as INT_MIN / NaN and return garbage weights as RK_OK.
  if (length(max_iterations) != 1L || is.na(max_iterations) ||
      !is.finite(max_iterations) || max_iterations < 1) {
    stop("max_iterations must be a single positive integer; got: ",
         deparse(max_iterations), call. = FALSE)
  }
  if (length(min_weight) != 1L || is.na(min_weight) || !is.finite(min_weight)) {
    stop("min_weight must be a single finite number; got: ",
         deparse(min_weight), call. = FALSE)
  }
  if (length(max_weight) != 1L || is.na(max_weight)) {   # +Inf allowed (unbounded)
    stop("max_weight must be a single non-NA number (Inf allowed); got: ",
         deparse(max_weight), call. = FALSE)
  }

  # accelerate = TRUE for a method without acceleration is rejected by the C++ validator.
  # NULL is the default of the method, resolved in C++: on for raking.
  if (!(is.null(accelerate) || isTRUE(accelerate) || isFALSE(accelerate)))
    stop("accelerate must be TRUE, FALSE or NULL; got: ", deparse1(accelerate), call. = FALSE)
  accelerate_int <- if (is.null(accelerate)) -1L else as.integer(accelerate)

  # design_weights: used as start_weights when supplied (any positive scale; dispatch_solver scales to sum n)
  if (!is.null(design_weights)) {
    if (!is.null(start_weights))
      warning("leafblower: both design_weights and start_weights supplied; design_weights ignored")
    else
      start_weights <- design_weights
  }
  sw_vec  <- as_start_weights(start_weights, nrow(data))
  if (isTRUE(add_na_proportion)) margins <- .pin_missing(margins, sw_vec)

  # --- c8w1: sparseness diagnostic (pre-solve) ---
  sparse_diag <- compute_sparseness_diag(margins)
  if (length(sparse_diag) > 0) {
    n_flagged <- sum(vapply(sparse_diag, length, FUN.VALUE = integer(1)))
    warning(sprintf(
      "leafblower: %d sparse categories detected (T_kj < %g%% or n_kj < %d); see result$diagnostics$sparseness",
      n_flagged, 100 * .RARE$target, .RARE$obs), call. = FALSE)
  }

  # parse_bounds_mode() is match.arg-based over c("cell","unit"), so it either
  # returns one of those or errors -- bounds_mode_int can never be NA (CR-H13(d):
  # removed the unreachable is.na guard).
  bounds_mode_char <- parse_bounds_mode(bounds_mode)
  bounds_mode_int  <- match(bounds_mode_char, c("cell", "unit")) - 1L

  # Overlay arg resolution
  scheduler <- match.arg(scheduler)

  # CalibMetric: -1=default of the method (default_metric in C++)
  #              0=MAX_ERR 1=MEAN_ERR 2=KL 3=CHI2 4=GRAKE_NORM 5=L1_WEIGHT 6=MARGINAL_KL
  # META.2: pct alias resolved to l1_weight in parse_convergence; no duplicate entry here
  metric_int    <- c(max_err = 0L, mean_err = 1L, kl = 2L, chi2 = 3L,
                     grake_norm = 4L, l1_weight = 5L,
                     marginal_kl = 6L)
  # CalibRule: 0=THRESHOLD 1=IMPROVEMENT 2=PLATEAU
  rule_int      <- c(threshold = 0L, improvement = 1L, plateau = 2L)
  stop_when_int <- c(any = 0L, all = 1L)

  n_obs        <- nrow(data)

  # xc1s.13(b): registered-symbol form (matches design_effect.R's .Call(C_rk_design_effect,
  # ...)); NAMESPACE useDynLib(.registration = TRUE) binds C_rk_calibrate as a symbol object,
  # so the string lookup + PACKAGE= are unnecessary.
  raw <- .Call(C_rk_calibrate,
               lapply(margins, `[[`, "ids"),
               vapply(margins, function(m) length(m$t), integer(1L)),
               lapply(margins, function(m) unname(m$t)),
               as.integer(n_obs),
               as.double(min_weight),
               as.double(max_weight),
               as.character(method),
               as.integer(verbose),
               as.integer(max_iterations),
               sw_vec,
               as.double(if (conv$absolute_tol > 0) conv$absolute_tol else 1e-6),  # legacy tol_abs
               as.integer(bounds_mode_int),
               as.character(scheduler),
               ## Convergence config (WU-A)
               as.double(conv$pct_tol),
               as.double(conv$absolute_tol),
               if (is.null(conv$metric)) -1L else metric_int[[conv$metric]],
               as.integer(rule_int[[conv$rule]]),
               as.integer(stop_when_int[[conv$stop_when]]),
               ## accelerate: 1 on, 0 off, -1 the default of the method
               accelerate_int,
               ## Tikhonov ridge on dual lambda (default 0.0 = off)
               as.double(ridge_lambda))

  weights <- raw$weights
  calib_result    <- raw$result

  # WU-E2: nest convergence diagnostics under $convergence_used for clean namespace.
  # metric_names and rule_names mirror CalibMetric/CalibRule enum order in leafblower.h.
  .metric_names <- c("max_err", "mean_err", "kl", "chi2", "grake_norm", "l1_weight", "marginal_kl")
  .rule_names   <- c("threshold", "improvement", "plateau")
  # C1: guard +1L indexing -- integer index from C may be NA or out of range.
  .safe_lookup <- function(v, idx) {
    if (is.integer(idx) && !is.na(idx) && idx >= 0L && idx < length(v)) v[idx + 1L]
    else NA_character_
  }
  calib_result$convergence_used <- list(
    metric           = .safe_lookup(.metric_names, calib_result$convergence_metric),
    rule             = .safe_lookup(.rule_names,   calib_result$convergence_rule),
    tol              = calib_result$convergence_tol,
    fired_at_iter    = calib_result$convergence_iter,
    solver_objective = calib_result$solver_objective,   # Task 2: solver mathematical objective
    convergence_reason = {
      s <- calib_result$status
      if (is.null(s) || is.na(s)) NA_character_
      else switch(as.character(s),
        "0" = "criterion",
        "1" = "failed",
        "4" = "budget",
        "5" = "stall",
        "6" = "best_reached",
        NA_character_
      )
    }
  )
  # xc1s.13(c): drop the now-nested flat fields in one assignment.
  calib_result[c("convergence_metric", "convergence_rule", "convergence_tol",
                 "convergence_iter", "solver_objective")] <- NULL

  # Check hard-stop statuses before normalization: status 2/3 mean weights are
  # meaningless; normalizing near-zero weights before stopping produces NaN.
  # NULL-guard required: `NULL == 2L` returns logical(0), and `if (logical(0))`
  # throws "argument is of length zero" (it does NOT silently skip). The C layer
  # always returns a status, so these guards are defensive-parity only.
  if (!is.null(calib_result$status) && calib_result$status == 2L)
    stop("leafblower: ", if (nchar(calib_result$message) > 0) calib_result$message
         else "infeasible problem")
  if (!is.null(calib_result$status) && calib_result$status == 3L)
    stop("leafblower: invalid arguments \u2014 ", calib_result$message)

  # Solver returns sum(weights) = n (enforced at exit by
  # lbw::finalize_weights_buf and checked by lbw::dispatch_solver, status 2 otherwise).
  # No wrapper-level
  # normalization -- removing it preserves the bounds_mode="unit" strict-bounds
  # guarantee (oris's water-fill clamps are final; not re-pushed by post-scale).

  # NOTE: No post-normalization clamp to [min_weight, max_weight]. Clamping
  # here would break sum(weights * d) == target totals when per-cell mixing
  # parameters d are non-uniform: individual weights may legitimately exceed
  # per-cell bounds after expansion even when cell aggregates are in range.
  # The ORIS/raking solvers enforce bounds on the cell aggregate X[c], which
  # is the invariant that preserves calibration. See
  # tests/testthat/test-oris-nonuniform-d.R.

  e_final  <- calib_result$best_error
  b_iter   <- calib_result$best_iter
  iters    <- calib_result$iterations
  mstr     <- calib_result$convergence_used$metric
  if (is.na(mstr)) mstr <- "<metric>"
  if (!is.null(calib_result$status) && calib_result$status == 4L)
    warning(sprintf(
      "leafblower: budget exhausted -- %s=%.2e at %d iters; the convergence criterion is not met.",
      mstr, e_final, iters), call. = FALSE)
  # dtkn.15: guard the bare status-equality branches (NULL == 5L -> logical(0), which
  # errors in `if`), matching the 2L/3L/4L guards (dtkn.10). Defensive-parity only --
  # the C layer always returns a status.
  if (!is.null(calib_result$status) && calib_result$status == 5L)
    warning(sprintf(
      "leafblower: stopped without progress at %d iterations; %s=%.2e misses the tolerance",
      iters, mstr, e_final), call. = FALSE)
  if (!is.null(calib_result$status) && calib_result$status == 6L)
    warning(sprintf(
      "leafblower: %s best reached in %d iterations (best at iteration %d); %s=%.2e misses the tolerance",
      calib_result$algorithm_used, iters, b_iter, mstr, e_final), call. = FALSE)
  if (!is.null(calib_result$status) && calib_result$status == 1L) {
    if (isTRUE(grepl("^(chebyshev: numerical failure|logit: numerical failure|non-finite weights:)", calib_result$message)))
      warning("leafblower: ", calib_result$message)
    else
      warning("leafblower: did not converge (status 1: numerical failure or rejected result)")
  }

  # Stall detection: PCT converged (status=0) but max_error >> pct_tol
  # signals infeasible problem. Threshold: 10x pct_tol.
  # Threshold derivation: well-posed problems have errRp/pct_change ratio 1-5x;
  # infeasible stalls show 100x+; 10x cleanly separates the two regimes.
  if (!is.null(calib_result$status) && calib_result$status == 0L &&
      mstr %in% c("max_err", "mean_err") &&
      !is.null(conv$pct_tol) && conv$pct_tol > 0 &&
      !is.null(calib_result$max_error) &&
      calib_result$max_error > 10 * conv$pct_tol) {
    warning(sprintf(
      "leafblower: PCT convergence stall: max_error=%.3g >> pct_tol=%.3g (%.0fx). Possible contradictory or infeasible targets.",
      calib_result$max_error, conv$pct_tol,
      calib_result$max_error / conv$pct_tol),
      call. = FALSE)
  }

  if (!is.null(calib_result$n_bounds_violated) && calib_result$n_bounds_violated > 0) {
    warning(sprintf(
      "cell-mode bounds: %d weights fell outside [%.3f, %.3f] due to skewed base weights within cells. Consider bounds_mode='unit' for strict per-observation bounds.",
      calib_result$n_bounds_violated, min_weight, max_weight))
  }
  if (!is.null(calib_result$n_bounds_clamped) && calib_result$n_bounds_clamped > 0) {
    warning(sprintf(
      "unit-mode bounds: %d weights clamped to [%.3f, %.3f] during per-cell water-filling.",
      calib_result$n_bounds_clamped, min_weight, max_weight))
  }

  # algorithm_used is emitted as a character string by C++ (single source of truth).
  alg_used <- calib_result$algorithm_used

  # Tier-1/2 calibration quality metrics.
  # margin_kl (Tier 1) comes from the core; weight_kl / design_effect /
  # effective_observations (Tier 2) from this helper.
  qm <- compute_quality_metrics(weights)
  calib_result[names(qm)] <- qm

  # --- c8w1: attach sparseness diagnostics to result ---
  calib_result$diagnostics <- list(
    sparseness = list(
      sparse_categories  = sparse_diag,
      pct_bounds_clamped = if (!is.null(calib_result$n_bounds_clamped))
                             calib_result$n_bounds_clamped / n_obs
                           else 0,
      thresholds         = .RARE
    )
  )

  if (!attach_weights) {
    attr(weights, "result")     <- calib_result
    attr(weights, "algorithm")  <- alg_used
    attr(weights, "iterations") <- calib_result$iterations
    return(weights)
  }

  col <- if (!is.null(weight_column)) weight_column else "weights"
  data[[col]] <- weights
  attr(data, "algorithm") <- alg_used
  attr(data, "result") <- calib_result
  attr(data, "iterations") <- calib_result$iterations
  data
}

# --- Helpers (each <= 15 lines, independently testable) ---

# The 0-based category of every row (-1 for a missing value) per target variable, matched by level name.
# A value without a target is an error. The values of the targets are not read.
.level_ids <- function(data, target) {
  absent <- setdiff(names(target), names(data))
  if (length(absent) > 0L)
    stop("leafblower: variable(s) not found in data: ", paste(absent, collapse = ", "), call. = FALSE)
  lapply(stats::setNames(nm = names(target)), function(v) {
    col  <- data[[v]]
    levs <- names(unlist(target[[v]]))
    # A factor needs one match per level, not one per row.
    ids <- if (is.factor(col)) match(levels(col), levs)[as.integer(col)]
           else match(as.character(col), levs)
    bad <- col[is.na(ids)]
    bad <- as.character(bad[!is.na(bad)])
    bad <- bad[!is.na(bad)]  # NA as a factor level
    if (length(bad) > 0L)
      stop(sprintf("leafblower: variable '%s': %d row(s) have a value without a target: %s", v, length(bad),
                   paste0("'", utils::head(unique(bad), 5L), "'", collapse = ", ")), call. = FALSE)
    ids[is.na(ids)] <- 0L
    ids - 1L
  })
}

# One entry per target variable: its name, the category of every row (.level_ids) and the targets by level name.
.margin_view <- function(data, target) {
  ids <- .level_ids(data, target)
  lapply(stats::setNames(nm = names(target)), function(v) {
    t <- unlist(target[[v]])
    if (!(is.numeric(t) && isTRUE(all(t >= 0)) && abs(sum(t) - 1) <= 1e-6))
      stop(sprintf("leafblower: the target of variable '%s' does not sum to 1 (within 1e-6) or has a negative value", v),
           call. = FALSE)
    list(name = v, ids = ids[[v]], t = stats::setNames(as.double(t), names(t)))
  })
}

# Which categories of a margin are rare: a target below .RARE$target or fewer rows than .RARE$obs.
.RARE <- list(target = 0.01, obs = 30L)
.rare <- function(m, n_kj = tabulate(m$ids + 1L, length(m$t))) m$t < .RARE$target | n_kj < .RARE$obs

# auto_collapse: the rare categories of a margin become one category "__other__", with a level of that name.
.collapse_rare <- function(m) {
  into <- .rare(m)
  if (!any(into)) return(m)
  into  <- into | names(m$t) == "__other__"
  slot  <- ifelse(into, sum(!into), cumsum(!into) - 1L)
  m$ids <- c(-1L, slot)[m$ids + 2L]
  m$t   <- c(m$t[!into], "__other__" = sum(m$t[into]))
  m
}

# add_na_proportion: the missing rows of a margin become one more category. Its target is their share
# of the design weight w (NULL: 1 per row), and the other targets share the rest.
.pin_missing <- function(margins, w) {
  if (is.null(w)) w <- rep(1, length(margins[[1L]]$ids))
  if (!isTRUE(all(w >= 0 & w < Inf))) return(margins)  # the core reports these weights
  total <- .pow2_sum(w)
  lapply(margins, function(m) {
    miss <- m$ids < 0L
    if (!any(miss)) return(m)
    if (!any(w[!miss] > 0))
      stop(sprintf("add_na_proportion: all observations are NA for margin '%s', or have a design weight of 0",
                   m$name), call. = FALSE)
    # Two sums, not 1 - share: a tiny share keeps its digits.
    m$t <- c(m$t / sum(m$t) * .pow2_share(.pow2_sum(w[!miss]), total),
             stats::setNames(.pow2_share(.pow2_sum(w[miss]), total), NA))
    m$ids[miss] <- length(m$t) - 1L
    m
  })
}

compute_sparseness_diag <- function(margins) {
  sparse <- lapply(margins, function(m) {
    n_kj <- tabulate(m$ids + 1L, length(m$t))
    lapply(which(.rare(m, n_kj)),
           function(j) list(level = names(m$t)[j], T_kj = m$t[[j]], n_kj = n_kj[j]))
  })
  lapply(sparse[lengths(sparse) > 0L], unname)
}

parse_target <- function(target, target_map) {
  if (!is.data.frame(target)) {
    if (!is.list(target))
      stop("target must be a named list of named numeric vectors or a data frame.")
    return(target)
  }
  if (!is.null(target_map)) {
    vcol <- target_map[["variable"]]; lcol <- target_map[["level"]]
    pcol <- target_map[["proportion"]]
  } else if (all(c("variable","level","proportion") %in% names(target))) {
    vcol <- "variable"; lcol <- "level"; pcol <- "proportion"
  } else if (ncol(target) == 3) {
    stop("target data frame has 3 columns but no 'variable'/'level'/'proportion' names. ",
         "Add column names or pass target_map=list(variable=..., level=..., proportion=...).")
  } else {
    stop("Cannot determine variable/level/proportion columns in target data frame.")
  }
  vars <- unique(target[[vcol]])
  lapply(stats::setNames(vars, vars), function(v) {
    sub <- target[target[[vcol]] == v, , drop = FALSE]
    # CR-E13 (5ye4.13): a duplicated (variable, level) row is ambiguous; setNames would
    # keep both under duplicate names. Reject in both R + Python.
    if (anyDuplicated(sub[[lcol]]))
      stop(sprintf("target for '%s' has duplicate level(s): %s", v,
                   paste(unique(sub[[lcol]][duplicated(sub[[lcol]])]), collapse = ", ")))
    stats::setNames(sub[[pcol]], sub[[lcol]])
  })
}

parse_bounds_mode <- function(x = c("cell", "unit")) {
  match.arg(x)
}

# CR-F8 (dtkn.8): exact-match validation for user-facing string arguments. base
# match.arg partial-matches (method="sink" -> "sinkhorn", metric="max" -> "max_err"),
# silently accepting typos/abbreviations.
# Require an exact choice, else raise a clear error naming the valid choices.
match_exact <- function(value, choices, arg_name) {
  if (length(value) != 1L || !is.character(value) || !(value %in% choices))
    stop(sprintf("%s must be exactly one of: %s; got: %s", arg_name,
                 paste0("\"", choices, "\"", collapse = ", "), deparse(value)),
         call. = FALSE)
  value
}

map_method <- function(method, verbose = 0) {
  method <- tolower(method)
  if (method %in% c("rake", "nrake")) {
    warning("method='", method, "' (IPF); using raking", call. = FALSE)
    method <- "raking"
  } else if (method == "nr") {
    warning("method='nr' (Newton-Raphson); using newton_kl", call. = FALSE)
    method <- "newton_kl"
  }
  match_exact(method, c("auto", "oris", "raking", "sinkhorn",
                        "chebyshev", "greg", "greenkhorn", "logit", "newton_kl"),
              "method")
}

parse_convergence <- function(convergence) {
  if (!is.null(convergence) && !is.list(convergence))
    stop("convergence must be a named list or NULL (e.g. list(pct = 0.001))")
  valid_keys <- c("pct", "absolute", "metric", "rule", "stop_when",
                  "tol", "improvement")
  bad <- setdiff(names(convergence), valid_keys)
  if (length(bad))
    stop(sprintf("Unknown convergence key(s): %s. Valid keys: %s",
                 paste(bad, collapse = ", "),
                 paste(valid_keys, collapse = ", ")))
  `%||%` <- function(a, b) if (is.null(a)) b else a
  explicit_pct         <- !is.null(convergence[["pct"]])
  explicit_abs         <- !is.null(convergence[["absolute"]])
  explicit_improvement <- !is.null(convergence[["improvement"]])
  explicit_tol         <- !is.null(convergence[["tol"]])

  # C2: improvement= and absolute= together without stop_when is ambiguous -- error.
  if (explicit_improvement && explicit_abs && is.null(convergence[["stop_when"]])) {
    stop("convergence: 'improvement' and 'absolute' cannot be combined without ",
         "'stop_when'. Use stop_when = 'any' or 'all' to fire on either or both.")
  }

  pct_tol <- if (explicit_improvement) as.double(convergence[["improvement"]])
             else if (explicit_pct) convergence[["pct"]]
             else if (!explicit_abs) 0.001
             else 0.0
  absolute_tol <- convergence[["absolute"]] %||% 0.0

  metric_raw <- convergence[["metric"]] %||%
                (if (explicit_pct && !explicit_improvement) "l1_weight")
  metric <- if (!is.null(metric_raw)) match_exact(metric_raw,
    c("max_err", "mean_err", "kl", "chi2", "grake_norm", "l1_weight", "marginal_kl"),
    "convergence$metric")

  # pct is autumn/anesrake compatible: stops when sum|dw| STOPS IMPROVING (plateau).
  # Default its rule to "plateau" when pct is specified without an explicit rule.
  # absolute= with no explicit rule maps to "threshold" (hard stopping criterion).
  rule_explicit <- !is.null(convergence[["rule"]])
  rule_default  <- if (explicit_improvement) "improvement"
                   else if (!rule_explicit && explicit_pct) "plateau"
                   else if (!rule_explicit && explicit_abs && !explicit_pct) "threshold"
                   else "improvement"
  rule_raw      <- convergence[["rule"]] %||% rule_default
  rule         <- match_exact(rule_raw, c("threshold", "improvement", "plateau"),
                              "convergence$rule")

  # "tol" shorthand: overrides pct_tol for threshold rule, pct_tol otherwise.
  if (explicit_tol) {
    tol_val <- as.double(convergence[["tol"]])
    if (rule == "threshold") {
      absolute_tol <- tol_val
      pct_tol      <- 0.0
    } else {
      pct_tol <- tol_val
    }
    # 5ye4.17: check finiteness FIRST -- a NaN/Inf tol makes `tol_val <= 0` return NA,
    # which throws base-R's "missing value where TRUE/FALSE needed" before this stop().
    # The canonical (bridge-neutral) message matches the Python bridge exactly.
    if (rule == "plateau" && (!is.finite(tol_val) || tol_val <= 0 || tol_val >= 1))
      stop("convergence tol must be a finite value in (0,1) for rule='plateau'")
  }

  # CR-F9 (dtkn.9): the (0,1) plateau range check above guarded ONLY the explicit
  # `tol` entry path. The `pct` shorthand (convergence=list(pct=5)) resolves to the
  # same plateau pct_tol but bypassed it, silently admitting values the long form
  # rejects. Apply the identical range check to the resolved pct-shorthand tol.
  if (explicit_pct && rule == "plateau" && (!is.finite(pct_tol) || pct_tol <= 0 || pct_tol >= 1))
    stop("convergence pct must be a finite value in (0,1) for rule='plateau'")

  stop_when <- match_exact(convergence[["stop_when"]] %||% "any", c("any", "all"),
                           "convergence$stop_when")
  list(pct_tol = pct_tol, absolute_tol = absolute_tol,
       metric = metric, rule = rule, stop_when = stop_when)
}

as_start_weights <- function(start_weights, n) {
  if (is.null(start_weights)) return(NULL)
  # CR-E10b (5ye4.14): reject a 2-D (matrix/array) start_weights for parity with the
  # Python 1-D guard; as.double() would otherwise silently flatten it.
  if (!is.null(dim(start_weights)) && length(dim(start_weights)) > 1L)
    stop("start_weights must be a 1-D vector")
  if (length(start_weights) == 1) {
    sw <- rep(as.double(start_weights), n)
  } else {
    if (length(start_weights) != n)
      stop("start_weights length must equal nrow(data)")
    sw <- as.double(start_weights)
  }
  sw
}

compute_quality_metrics <- function(weights) {
  # Tier-2 quality metrics of the returned weights.
  if (!(length(weights) > 0L && is.finite(sum(weights)) && sum(weights) > 0)) {
    return(list(design_effect = NA_real_, effective_observations = NA_real_, weight_kl = NA_real_))
  }
  Z  <- sum(weights)
  n  <- length(weights)
  # leafblower-on7a v3 boundary: compute_quality_metrics uses Kish (1965) deff_K
  # (cheap observation-level path). H&V 2015 4-arg deff_H lives in design_effect(w, y, data, target).
  deff <- n * sum(weights^2) / Z^2

  list(
    design_effect = deff,
    effective_observations = if (is.finite(deff) && deff > 0) n / deff else NA_real_,
    weight_kl = .Call(C_lbw_weight_kl, as.double(weights), rep(Z / n, n), n) * n / Z
  )
}
