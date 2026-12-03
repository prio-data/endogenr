
#' Prepares simulation data (subset data, expand simulations, include future horizon)
#'
#' @param data A data.table with training data.
#' @param ctx A panel_context object.
#' @param train_start Integer.
#' @param test_start Integer.
#' @param horizon Integer.
#' @param inner_sims Integer.
#' @param keep_cols Optional character vector of column names to keep from the
#'   merged training data (in addition to unit/time/sim). `NULL` keeps all.
#'
#' @return A data.table with CJ grid of (unit, time, sim) filled with training data.
#' @keywords internal
prepare_simulation_data <- function(data, ctx, train_start, test_start, horizon, inner_sims,
                                    keep_cols = NULL) {
  unit_col <- ctx_unit(ctx)
  time_col <- ctx_time(ctx)

  # Training data only (data is already filtered to train_start..test_start+horizon-1)
  train <- .dt_rows(data, data[[time_col]] < test_start)

  # Simulate only units present at the forecast origin; units that exit before
  # test_start - 1 stay in the training data but get no grid rows.
  all_units <- unique(train[[unit_col]][train[[time_col]] == (test_start - 1L)])
  all_times <- seq(train_start, test_start + horizon - 1)

  # Memory warning for large grids
  ncols <- if (is.null(keep_cols)) ncol(train) else length(keep_cols)
  grid_rows <- length(all_units) * length(all_times) * inner_sims
  est_mb <- grid_rows * ncols * 8 / 1e6  # rough estimate: 8 bytes per cell
  if (est_mb > 1000) {
    warning("Simulation grid will have ~", format(grid_rows, big.mark = ","),
            " rows (estimated ", round(est_mb), " MB). ",
            "Consider reducing inner_sims, horizon, or number of units.",
            call. = FALSE)
  }

  grid <- data.table::CJ(
    unit_placeholder = all_units,
    time_placeholder = all_times,
    sim = seq_len(inner_sims),
    sorted = FALSE
  )
  data.table::setnames(grid, c("unit_placeholder", "time_placeholder"), c(unit_col, time_col))

  # Merge training data onto grid (only needed columns if keep_cols supplied)
  if (!is.null(keep_cols)) {
    merge_cols <- union(c(unit_col, time_col), intersect(keep_cols, names(train)))
    train <- train[, ..merge_cols]
  }
  result <- merge(grid, train, by = c(unit_col, time_col), all.x = TRUE, allow.cartesian = TRUE)

  # Sort by unit, sim, time for positional lag correctness
  data.table::setkeyv(result, c(unit_col, "sim", time_col))

  return(result)
}

# Clamp a model's outcome column(s) of a prediction data.table to its bounds,
# in place. `bounds` is NULL (no-op) or c(lower, upper) from build_model().
#
# pmin/pmax clamp finite values and map +Inf -> upper, -Inf -> lower. A draw
# can still come back NaN (e.g. a heavy-tailed family evaluated at a degenerate
# linear predictor); NaN survives pmin/pmax and, left in the grid, becomes a
# non-finite lag predictor that crashes the next prediction. So any value that
# is still non-finite after clamping is reset to a finite in-range fallback:
# the midpoint of two finite bounds, or the single finite bound for a one-sided
# limit. This guarantees a bounded outcome is always finite and within range.
# Only numeric outcome column(s) are touched.
.apply_bounds <- function(pred, cols, bounds) {
  if (is.null(bounds) || length(cols) == 0L) return(pred)
  lo <- bounds[1L]; hi <- bounds[2L]
  fill <- if (is.finite(lo) && is.finite(hi)) (lo + hi) / 2
          else if (is.finite(lo)) lo
          else if (is.finite(hi)) hi
          else NA_real_
  for (cc in cols) {
    v <- pred[[cc]]
    if (!is.numeric(v)) next
    w <- pmin(pmax(v, lo), hi)
    if (!is.na(fill)) w[!is.finite(w)] <- fill
    data.table::set(pred, j = cc, value = w)
  }
  pred
}

#' Imputes the time-independent forecasts
#'
#' @param simulation_data A data.table.
#' @param models List of fitted models.
#' @param ctx A panel_context object.
#' @param test_start Integer.
#' @param horizon Integer.
#' @param inner_sims Integer.
#'
#' @return The simulation_data data.table, updated by reference.
#' @keywords internal
process_independent_models <- function(simulation_data, models, ctx, test_start, horizon, inner_sims) {
  if (!is.numeric(test_start)) {
    stop("`test_start` must be numeric")
  }

  join_keys <- c(ctx_keys(ctx), ctx_time(ctx))

  independent_models <- models[vapply(models, function(x) x$independent, logical(1))]

  for (model in independent_models) {
    outcome <- tryCatch(
      parse_formula(model)$outcome,
      error = function(e) "unknown"
    )

    pred <- tryCatch(
      predict(model, data = simulation_data, ctx = ctx,
              test_start = test_start, horizon = horizon, inner_sims = inner_sims),
      error = function(e) {
        stop("Prediction failed for independent model '", outcome, "': ",
             conditionMessage(e), call. = FALSE)
      }
    )

    cols <- setdiff(names(pred), join_keys)
    pred <- .apply_bounds(pred, cols, model$bounds)
    simulation_data[pred, (cols) := mget(paste0("i.", cols)), on = join_keys]
  }

  return(simulation_data)
}

#' Dynamic simulation of the time-dependent models
#'
#' @param simulation_data A data.table.
#' @param models List of fitted models.
#' @param ctx A panel_context object.
#' @param test_start Integer.
#' @param horizon Integer.
#' @param execution_order Character vector of model outcomes in topological order.
#' @param schedules Optional named list (keyed by outcome) of length-`horizon`
#'   model lists. When an outcome has a schedule, the model used at forecast
#'   step `h` is `schedules[[outcome]][[h]]`, overriding the single model in
#'   `models`. Used by the sliding-window simulation; `NULL` reproduces the
#'   single-model behaviour.
#'
#' @return The simulation_data data.table, updated by reference.
#' @keywords internal
process_dependent_models <- function(simulation_data, models, ctx, test_start, horizon,
                                     execution_order, schedules = NULL, scenario = NULL) {
  dependent_models <- models[vapply(models, function(x) !x$independent, logical(1))]
  outcomes <- vapply(dependent_models, function(x) parse_formula(x)$outcome, character(1))
  names(dependent_models) <- outcomes

  # Sliding-window schedules contribute their own (per-step) outcomes; union
  # them with the single-model outcomes and keep topological order.
  all_outcomes <- union(outcomes, names(schedules))
  execution_order <- execution_order[execution_order %in% all_outcomes]

  join_keys <- c(ctx_keys(ctx), ctx_time(ctx))

  for (t in test_start:(test_start + horizon - 1)) {
    h <- t - test_start + 1L
    for (model_name in execution_order) {
      model <- if (!is.null(schedules[[model_name]])) schedules[[model_name]][[h]]
               else dependent_models[[model_name]]
      pred <- tryCatch(
        predict(model, t = t, data = simulation_data, ctx = ctx,
                scenario = scenario, test_start = test_start),
        error = function(e) {
          stop("Prediction failed for model '", model_name,
               "' at time step ", t, ": ",
               conditionMessage(e), call. = FALSE)
        }
      )
      cols <- setdiff(names(pred), join_keys)
      pred <- .apply_bounds(pred, cols, model$bounds)
      simulation_data[pred, (cols) := mget(paste0("i.", cols)), on = join_keys]
    }
  }

  return(simulation_data)
}


#' Set up an endogenr system
#'
#' Validates the input panel, validates that the model system is closed,
#' builds the dependency graph from the model specifications, and prepares
#' the simulation grid. No models are fit here: fitting (including bootstrap
#' refits on random windows) is a separate step performed by [fit_system()].
#' The returned setup object is the input to [fit_system()].
#'
#' @details
#' During setup the following happens, in order:
#' \enumerate{
#'   \item The panel is coerced to a `data.table`, sorted by
#'     `(groupvar, timevar)`, and filtered to
#'     `[train_start, test_start + horizon - 1]`.
#'   \item [validate_panel()] checks contiguous integer time per unit,
#'     correct sort order, and complete initial state at `test_start - 1`
#'     for units present there (panels may be unbalanced).
#'   \item [validate_system_closure()] checks that every RHS variable is
#'     produced either by another model or by a data column, that all
#'     formula-referenced columns exist in `data`, and that no two models
#'     share an outcome.
#'   \item The dependency graph is built directly from the specs (no fitting
#'     is required to determine variable dependencies) and a topological
#'     execution order is computed via [get_execution_order()].
#'   \item The cross-join simulation grid is created via
#'     `prepare_simulation_data()`.
#' }
#'
#' The returned list carries two contexts: `ctx` (with `sim = "sim"`, used at
#' predict time) and `fit_ctx` (without `sim`, used when fitting). Both are
#' produced by [panel_context()].
#'
#' `min_window` is recorded on the setup and consumed later by [fit_system()]:
#' when set, the parametric regression families (`linear`/`glm`/`heterolm`/`glmmTMB`)
#' are refit on a random training window per coefficient draw. Leave it `NULL`
#' for a fixed window `[train_start, test_start - 1]` (one shared fit).
#'
#' `globals` is forwarded as-is to `future.apply::future_lapply()` so that
#' user-defined functions referenced by formulas (e.g. closure helpers) are
#' visible on parallel workers in both [fit_system()] and [simulate_system()].
#'
#' @param models A list of model specs created by [build_model()]. Elements
#'   may also be lists of specs (e.g. from [mundlak_means()]); they are
#'   flattened in order.
#' @param data A data.frame, data.table, or tsibble. Must contain all
#'   variables referenced by model formulas, plus `groupvar`, `timevar`, and
#'   future exogenous data through `test_start + horizon - 1`.
#' @param train_start Integer. Earliest training time to include.
#' @param test_start Integer. First time step in the forecast period.
#' @param horizon Integer. Number of forecast time steps.
#' @param groupvar Character. Column name identifying panel units.
#' @param timevar Character. Column name identifying time periods.
#' @param inner_sims Integer. Number of inner simulations per outer sim.
#' @param min_window Integer or `NULL`. If set, `linear`/`glm`/`heterolm`/`glmmTMB`
#'   models are refit on a random training window of at least this length
#'   per coefficient draw in [fit_system()].
#' @param globals Named list of user functions to export to parallel workers.
#'
#' @return An `endogenr_system_setup` object (a list) to pass to
#'   [fit_system()].
#' @seealso [build_model()], [fit_system()], [simulate_system()],
#'   [validate_panel()], [validate_system_closure()]
#' @family simulation
#' @export
#'
#' @examples
#' \dontrun{
#' df <- endogenr::example_data
#' system <- list(
#'   build_model("deterministic",
#'               formula = gdppc ~ I(abs(lag(gdppc) * (1 + gdppc_grwt)))),
#'   build_model("parametric_distribution",
#'               formula = ~gdppc_grwt, distribution = "norm"),
#'   build_model("exogen", formula = ~population)
#' )
#' sys <- setup_system(system, df,
#'   train_start = 1970, test_start = 2010, horizon = 5,
#'   groupvar = "gwcode", timevar = "year", inner_sims = 2)
#' fit <- fit_system(sys, nsim = 10)
#' res <- simulate_system(fit)
#' }
setup_system <- function(models, data, train_start, test_start, horizon, groupvar, timevar,
                         inner_sims, min_window = NULL, globals = NULL) {
  # Create panel context (without sim dimension, used when fitting)
  ctx <- panel_context(unit = groupvar, time = timevar)

  # Convert to data.table
  if (!data.table::is.data.table(data)) {
    data <- data.table::as.data.table(as.data.frame(data))
  }

  # Filter to relevant time range
  data <- .dt_rows(data, data[[timevar]] >= train_start &
                           data[[timevar]] <= (test_start + horizon - 1))
  data.table::setkeyv(data, c(groupvar, timevar))
  train <- .dt_rows(data, data[[timevar]] < test_start)

  # Extract model outcomes for validation
  specs <- .flatten_specs(models)
  model_outcomes <- vapply(specs, .spec_outcome, character(1))

  # Validate panel integrity
  validate_panel(data, ctx, test_start, model_outcomes)

  # Validate system closure (before fitting)
  validate_system_closure(specs, names(data), keys = c(groupvar, timevar))

  # Unbalanced panels: units with no row at the forecast origin are kept for
  # fitting but excluded from the simulation grid (see prepare_simulation_data).
  origin_units <- unique(train[[groupvar]][train[[timevar]] == (test_start - 1L)])
  train_only   <- setdiff(unique(train[[groupvar]]), origin_units)
  if (length(train_only) > 0L) {
    message(length(train_only), " unit(s) have no data at the forecast origin (",
            test_start - 1L, ") and will be used for training only: ",
            paste(utils::head(train_only, 10L), collapse = ", "),
            if (length(train_only) > 10L) ", ..." else "")
  }

  # Entering units must supply the history depth the model formulas require.
  .check_entry_depth(train, ctx, specs, test_start)

  # Build the dependency graph directly from the specs. parse_formula() only
  # needs the formula, the class token, and (for heterolm) the variance
  # formula, so the graph is identical to one built from fitted models without
  # paying for any fitting.
  dependency_graph <- igraph::make_empty_graph(directed = TRUE)
  for (spec in specs) {
    dependency_graph <- update_dependency_graph(.spec_to_node(spec), dependency_graph)
  }
  execution_order <- get_execution_order(dependency_graph)

  # Create a simulation context WITH sim dimension
  sim_ctx <- panel_context(unit = groupvar, time = timevar, sim = "sim")

  # Compute the columns the simulation actually needs: keys, time, sim, plus all
  # variables referenced in any spec's formula or variance formula. This prunes
  # every column that no model reads, shrinking the grid and every per-draw copy.
  formula_vars <- unique(unlist(lapply(specs, function(spec) {
    extra <- Filter(function(a) inherits(a, "formula"), spec$args)
    c(all.vars(spec$formula),
      unlist(lapply(extra, all.vars), use.names = FALSE))
  })))
  keep_cols <- union(c(groupvar, timevar, "sim"), formula_vars)

  simulation_data <- prepare_simulation_data(data, sim_ctx, train_start, test_start, horizon,
                                             inner_sims, keep_cols = keep_cols)

  structure(
    list(
      "simulation_data" = simulation_data,
      "specs" = specs,
      "train_data" = train,
      "full_data" = data,
      "train_start" = train_start,
      "test_start" = test_start,
      "horizon" = horizon,
      "execution_order" = execution_order,
      "ctx" = sim_ctx,
      "fit_ctx" = ctx,
      "groupvar" = groupvar,
      "timevar" = timevar,
      "inner_sims" = inner_sims,
      "min_window" = min_window,
      "globals" = globals
    ),
    class = "endogenr_system_setup"
  )
}

#' Check that origin units can supply the models' history depth
#'
#' Computes the maximum finite history depth required by any spec formula (and
#' heterolm variance formula) via [.required_history()], and errors when a unit
#' present at the forecast origin enters the panel too late to supply rows
#' `[test_start - max_need, test_start - 1]` (contiguity is already validated).
#' Infinite needs (cumulative ts functions) are ignored: they consume whatever
#' history exists, by design (see `.history_subset()`).
#'
#' @param train A data.table with the training rows (`time < test_start`).
#' @param ctx A panel_context object (unit/time, no sim).
#' @param specs A list of model specs from [build_model()].
#' @param test_start Integer. First forecast time step.
#' @return Invisible NULL; throws on violation.
#' @keywords internal
.check_entry_depth <- function(train, ctx, specs, test_start) {
  unit_col <- ctx_unit(ctx)
  time_col <- ctx_time(ctx)

  needs <- vapply(specs, function(spec) {
    extra <- Filter(function(a) inherits(a, "formula"), spec$args)
    need  <- .required_history(spec$formula)
    for (f in extra) need <- max(need, .required_history(f))
    as.numeric(need)
  }, numeric(1))
  needs <- needs[is.finite(needs)]
  max_need <- if (length(needs) > 0L) max(needs) else 0
  if (max_need < 1) return(invisible(NULL))

  origin_units <- unique(train[[unit_col]][train[[time_col]] == (test_start - 1L)])
  entry <- vapply(origin_units,
                  function(u) min(train[[time_col]][train[[unit_col]] == u]),
                  numeric(1))
  bad_units <- origin_units[entry > test_start - max_need]
  if (length(bad_units) > 0L) {
    stop("Unit(s) enter too late for the models' history depth (models need ",
         max_need, " time step(s) before test_start = ", test_start, "): ",
         paste(utils::head(bad_units, 10L), collapse = ", "),
         ". Drop these units, reduce lag depth, or move test_start.", call. = FALSE)
  }
  invisible(NULL)
}

#' Build a lightweight dependency-graph node from a model spec
#'
#' Produces the minimal object [parse_formula()] needs to derive the
#' input/output dependency edges without fitting the model: the formula, the
#' model-type class token, and (for heterolm) the variance formula. For
#' glmmTMB specs the node carries a bar-free `graph_formula` so that
#' `parse_formula()` never sees random-effects bars.
#'
#' @param spec An `endogenr_spec` from [build_model()].
#' @return A list classed `c(spec$type, "endogenmodel")`.
#' @keywords internal
.spec_to_node <- function(spec) {
  if (identical(spec$type, "glmmTMB")) {
    dec <- .glmmTMB_decompose(spec$formula, spec$args$dispformula, spec$args$ziformula)
    return(structure(
      list(formula = spec$formula, graph_formula = dec$graph_formula),
      class = c("glmmTMB", "endogenmodel")
    ))
  }
  if (identical(spec$type, "gamlss")) {
    dec <- .gamlss_decompose(spec$formula,
                             spec$args[["sigma.formula"]],
                             spec$args[["nu.formula"]],
                             spec$args[["tau.formula"]])
    return(structure(
      list(formula = spec$formula, graph_formula = dec$graph_formula),
      class = c("gamlss", "endogenmodel")
    ))
  }
  structure(
    list(formula = spec$formula, variance_formula = spec$args$variance),
    class = c(spec$type, "endogenmodel")
  )
}

#' Fit a single spec for the system
#'
#' Dispatches a single model spec to [fit_model()] with the arguments each
#' type expects, reading the shared training/forecast data and contexts from
#' the setup object. Extracted so it can be called once for the shared
#' baseline and once per refit draw.
#'
#' @param spec An `endogenr_spec` from [build_model()].
#' @param sys An `endogenr_system_setup` (or trimmed copy) carrying
#'   `fit_ctx`, `train_data`, `full_data`, `test_start`, and `inner_sims`.
#' @param subset Optional list with `start`/`end` for a training window,
#'   applied to the `linear`/`glm`/`heterolm`/`glmmTMB`/`gamlss` families.
#' @return A fitted endogenmodel object.
#' @keywords internal
.fit_spec <- function(spec, sys, subset = NULL) {
  type <- spec$type
  model <- switch(type,
    "deterministic" =, "cross_section" = fit_model(spec, ctx = sys$fit_ctx),
    "linear" =, "glm" =, "heterolm" =, "glmmTMB" =, "gamlss" =
      fit_model(spec, data = sys$train_data, ctx = sys$fit_ctx, subset = subset),
    "exogen" = fit_model(spec, newdata = sys$full_data, ctx = sys$fit_ctx,
                         test_start = sys$test_start, inner_sims = sys$inner_sims),
    "parametric_distribution" =, "univariate_fable" =
      fit_model(spec, data = sys$train_data, ctx = sys$fit_ctx),
    "spatial_lag" = fit_model(spec, ctx = sys$fit_ctx),
    stop("Unknown spec type: ", type)
  )
  model$bounds <- spec$bounds
  model
}

#' Drop the cached training frame and fitting-only payloads from a fitted model
#'
#' Regression model objects (`linear`/`glm`/`heterolm`) cache the full
#' materialized training frame in `$data` for fitting only; `predict.*` never
#' reads it. Additionally strips large fitting-only fields from the inner
#' `$fitted` object:
#' - `lm`: removes `$model`, `$effects`, `$fitted.values`.
#' - `glm`: additionally removes `$linear.predictors` and `$y`.
#' - `hetero_fit`: removes `$frame$X`, `$frame$Z`, `$frame$y`; retains the
#'   normalization vectors (`X_center`/`X_scale`/`Z_center`/`Z_scale`) and
#'   `$frame$parsed` needed by `predict.hetero_fit(newdata = ...)`.
#'
#' @param model A fitted endogenmodel.
#' @return The model with fitting-only payloads removed.
#' @keywords internal
.strip_fit_data <- function(model) {
  model$data <- NULL
  fit <- model$fitted
  if (!is.null(fit)) {
    if (inherits(fit, "glm")) {
      # glm inherits lm; strip lm bulk then glm-specific bulk.
      fit$model             <- NULL
      fit$effects           <- NULL
      fit$fitted.values     <- NULL
      fit$linear.predictors <- NULL
      fit$y                 <- NULL
    } else if (inherits(fit, "lm")) {
      fit$model         <- NULL
      fit$effects       <- NULL
      fit$fitted.values <- NULL
    } else if (inherits(fit, "hetero_fit")) {
      if (!is.null(fit$frame)) {
        fit$frame$X <- NULL
        fit$frame$Z <- NULL
        fit$frame$y <- NULL
      }
    }
    model$fitted <- fit
  }
  model
}

#' Fit the refit specs on a deterministic window-end grid
#'
#' For the sliding-window mode of [fit_system()]: refits each `linear`/`glm`/
#' `heterolm` spec on every window anchor in `taus`. Each window is fit `nsim`
#' times when the spec carries a `boot` resampler (distinct draws) and once
#' (shared across draws) otherwise. Parallelised over windows via the `future`
#' package.
#'
#' @param sys A trimmed `endogenr_system_setup` (no simulation grid) carrying
#'   the fit inputs (`train_data`, `full_data`, `fit_ctx`, `train_start`, ...).
#' @param specs The list of model specs.
#' @param refit_idx Integer positions of the refit specs within `specs`.
#' @param taus Integer window-end anchors from `.cf_anchor_grid()`.
#' @param window `"rolling"` or `"expanding"`.
#' @param width Integer rolling-window length.
#' @param nsim Integer number of draws.
#' @param globals Optional named list of user functions for parallel workers.
#'
#' @return A list aligned with `specs`: `NULL` at non-refit positions, and at
#'   each refit position a list over windows, each a length-`nsim` list of
#'   fitted models.
#' @keywords internal
.fit_window_grid <- function(sys, specs, refit_idx, taus, window, width, nsim, globals = NULL) {
  train_start <- sys$train_start

  future_globals <- list(sys = sys, specs = specs, refit_idx = refit_idx,
                         taus = taus, window = window, width = width,
                         nsim = nsim, train_start = train_start)
  if (!is.null(globals)) {
    for (fn_name in names(globals)) future_globals[[fn_name]] <- globals[[fn_name]]
  }

  p <- if (requireNamespace("progressr", quietly = TRUE)) {
    progressr::progressor(steps = length(taus))
  } else {
    function(...) invisible(NULL)
  }

  per_window <- future.apply::future_lapply(
    seq_along(taus),
    function(w) {
      tau <- taus[w]
      sub <- if (window == "rolling") list(start = tau - width + 1L, end = tau)
             else list(start = train_start, end = tau)
      fits <- vector("list", length(specs))
      for (j in refit_idx) {
        spec <- specs[[j]]
        if (!is.null(spec$args$boot)) {
          fits[[j]] <- lapply(seq_len(nsim), function(i)
            .strip_fit_data(.fit_spec(spec, sys, subset = sub)))
        } else {
          one <- .strip_fit_data(.fit_spec(spec, sys, subset = sub))
          fits[[j]] <- rep(list(one), nsim)
        }
      }
      p()
      fits
    },
    future.seed = TRUE,
    future.globals = future_globals,
    future.packages = c("endogenr", "data.table"),
    future.chunk.size = max(1L, ceiling(length(taus) / future::nbrOfWorkers()))
  )

  # Transpose: per_window[[w]][[j]] -> window_fits[[j]][[w]]
  window_fits <- vector("list", length(specs))
  for (j in refit_idx) {
    window_fits[[j]] <- lapply(seq_along(taus), function(w) per_window[[w]][[j]])
  }
  window_fits
}

#' Fit and store the coefficient draws of an endogenr system
#'
#' Fits the model system set up by [setup_system()] and stores the resulting
#' model objects so the coefficients actually used in the simulation can be
#' inspected (see [get_coefficients()]) and plotted (see
#' [plot_coefficients()]). Produces `nsim` independent coefficient draws that
#' map one-to-one to the outer simulations later run by [simulate_system()].
#'
#' @details
#' Two fitting modes are available via `window`:
#'
#' \strong{Random windows} (`window = "random"`, the default) reproduce the
#' historical behaviour. A spec is a *refit* spec when its type is one of
#' `"linear"`, `"glm"`, `"heterolm"`, or `"glmmTMB"` \strong{and} `min_window` was set
#' on the setup. Refit specs are fit `nsim` times, each on a fresh random training
#' window from [get_train_window()] combined with the spec's `boot` resampling,
#' so the draws differ. Non-refit specs (and all specs when `min_window` is
#' `NULL`) are fit once and shared across draws.
#'
#' \strong{Sliding windows} (`window = "rolling"` or `"expanding"`) refit each
#' `linear`/`glm`/`heterolm`/`glmmTMB` spec on a deterministic grid of training windows
#' anchored at the window \emph{end} (the same grid used by
#' [forecast_coefficients()]), giving one fit per window-end so the coefficient
#' series is a clean function of time rather than of a random window. The grid
#' runs from the first valid anchor to the forecast origin (`test_start - 1`) in
#' steps of `step`; `"rolling"` uses a fixed `width`-length window
#' `[tau - width + 1, tau]`, `"expanding"` uses `[train_start, tau]`. Each window
#' is fit `nsim` times when the spec has a `boot` resampler (distinct draws) or
#' once and shared otherwise. The per-window fits are stored in `window_fits`;
#' [simulate_system()] then mixes them per its `window_policy`. Unlike
#' [forecast_coefficients()], `heterolm` and `glmmTMB` are included (no tidy
#' coefficients are required to simulate). The grid uses `min_window` as the
#' minimum training length / default rolling `width` (falling back to `10` when unset).
#'
#' The fitted regression objects have their cached training frame dropped via
#' an internal helper — `predict()`/`model.matrix()` keep working because they
#' rely on the model's `terms`/`qr`/`xlevels`/`coefficients`, not on the cached
#' frame.
#'
#' Parallel execution is controlled by the user via the `future` package; set a
#' plan before calling. `future.seed = TRUE` is used so the random windows and
#' bootstrap resamples are reproducible. The window/bootstrap randomness is
#' consumed here, while the predictive draws are consumed in [simulate_system()];
#' results are therefore not bit-identical to the previous single-call
#' simulator, by construction.
#'
#' @param system_setup An `endogenr_system_setup` from [setup_system()].
#' @param nsim Integer. Number of coefficient draws (outer simulations).
#' @param window One of `"random"` (default; random training windows gated by
#'   `min_window`), `"rolling"` (deterministic fixed-width windows), or
#'   `"expanding"` (deterministic windows growing from `train_start`). The two
#'   sliding modes refit `linear`/`glm`/`heterolm`/`glmmTMB` specs on a window-end grid.
#' @param width Integer or `NULL`. Rolling-window length (ignored for
#'   `"random"`/`"expanding"`). Defaults to `min_window` (or `10`).
#' @param step Integer. Spacing (in time units) between window-end anchors for
#'   the sliding modes. Default `1`.
#'
#' @return An `endogenr_fitted_system` object: the input setup augmented with
#'   `fitted_draws` (a length-`nsim` list of model lists), `fitted_models` (a
#'   representative draw, for [plot_estimates()]), `nsim`, and `fit_mode`. In a
#'   sliding mode it additionally carries `window`, `window_taus` (the
#'   window-end anchors), `window_width`, `window_step`, `window_fits` (per
#'   refit spec, a list over windows of length-`nsim` model lists), and
#'   `baseline` (the shared non-refit fits).
#' @seealso [setup_system()], [simulate_system()], [get_coefficients()],
#'   [plot_coefficients()], [forecast_coefficients()]
#' @family simulation
#' @export
fit_system <- function(system_setup, nsim = 1L,
                       window = c("random", "rolling", "expanding"),
                       width = NULL, step = 1L) {
  if (!inherits(system_setup, "endogenr_system_setup")) {
    stop("`system_setup` must be the output of setup_system().", call. = FALSE)
  }
  window <- match.arg(window)
  nsim <- as.integer(nsim)
  if (length(nsim) != 1L || is.na(nsim) || nsim < 1L) {
    stop("`nsim` must be a single positive integer.", call. = FALSE)
  }

  specs <- system_setup$specs
  refit_types <- c("linear", "glm", "heterolm", "glmmTMB", "gamlss")

  # Fitting never needs the (large) simulation grid; drop it from the payload.
  fit_inputs <- system_setup
  fit_inputs$simulation_data <- NULL

  out <- system_setup

  if (window != "random") {
    # ── Sliding-window mode ─────────────────────────────────────────────────
    is_refit <- vapply(specs, function(spec) spec$type %in% refit_types, logical(1))
    if (!any(is_refit)) {
      stop("Sliding-window fitting (window = \"", window, "\") needs at least one ",
           "linear/glm/heterolm/glmmTMB/gamlss spec; none found.", call. = FALSE)
    }
    refit_idx <- which(is_refit)

    min_train <- if (!is.null(system_setup$min_window)) as.integer(system_setup$min_window) else 10L
    width <- if (is.null(width)) min_train else as.integer(width)
    step  <- as.integer(step)
    if (is.na(step) || step < 1L)   stop("`step` must be a positive integer.", call. = FALSE)
    if (is.na(width) || width < 1L) stop("`width` must be a positive integer.", call. = FALSE)

    taus <- .cf_anchor_grid(system_setup$train_start, system_setup$test_start,
                            window, min_train, width, step)

    # Baseline: non-refit specs once; refit slots filled from window_fits below.
    baseline <- lapply(seq_along(specs), function(j) {
      if (is_refit[j]) return(NULL)
      .strip_fit_data(.fit_spec(specs[[j]], fit_inputs))
    })

    window_fits <- .fit_window_grid(fit_inputs, specs, refit_idx, taus, window,
                                    width, nsim, system_setup$globals)

    # gamlss per-trajectory coefficient draws: one set per (window, draw), drawn
    # here with the caller's RNG so simulate_system() reuses them.
    for (j in refit_idx) {
      window_fits[[j]] <- lapply(window_fits[[j]], function(win)
        lapply(win, .gamlss_attach_param_draws, n = system_setup$inner_sims))
    }

    # Compatibility draws use the most-recent window (the forecast origin) so
    # plot_estimates()/fitted_models keep working.
    last_w <- length(taus)
    fitted_draws <- lapply(seq_len(nsim), function(i) {
      draw <- baseline
      for (j in refit_idx) draw[[j]] <- window_fits[[j]][[last_w]][[i]]
      draw
    })

    out$fit_mode     <- "sliding"
    out$window       <- window
    out$window_width <- width
    out$window_step  <- step
    out$window_taus  <- taus
    out$window_fits  <- window_fits
    out$baseline     <- baseline
    out$fitted_draws <- fitted_draws
    out$fitted_models <- fitted_draws[[1L]]
    out$nsim <- nsim
    class(out) <- c("endogenr_fitted_system", class(system_setup))
    return(out)
  }

  # ── Random-window mode (historical behaviour) ─────────────────────────────
  min_window <- system_setup$min_window
  is_refit <- vapply(specs, function(spec)
    spec$type %in% refit_types && (!is.null(min_window) || !is.null(spec$args$boot)),
    logical(1))

  # Shared baseline: fit every non-refit spec once. Refit slots are filled per
  # draw below, so leave them empty here.
  baseline <- lapply(seq_along(specs), function(j) {
    if (is_refit[j]) return(NULL)
    .strip_fit_data(.fit_spec(specs[[j]], fit_inputs))
  })

  if (any(is_refit)) {
    refit_idx <- which(is_refit)

    future_globals <- list(fit_inputs = fit_inputs, baseline = baseline,
                           refit_idx = refit_idx)
    if (!is.null(system_setup$globals)) {
      for (fn_name in names(system_setup$globals)) {
        future_globals[[fn_name]] <- system_setup$globals[[fn_name]]
      }
    }

    p <- if (requireNamespace("progressr", quietly = TRUE)) {
      progressr::progressor(steps = nsim)
    } else {
      function(...) invisible(NULL)
    }

    fitted_draws <- future.apply::future_lapply(
      seq_len(nsim),
      function(i) {
        draw <- baseline
        for (j in refit_idx) {
          subset <- get_train_window(fit_inputs$train_start, fit_inputs$test_start,
                                     fit_inputs$min_window)
          draw[[j]] <- .strip_fit_data(.fit_spec(fit_inputs$specs[[j]], fit_inputs, subset = subset))
        }
        p()
        draw
      },
      future.seed = TRUE,
      future.globals = future_globals,
      future.packages = c("endogenr", "data.table"),
      future.chunk.size = max(1L, ceiling(nsim / future::nbrOfWorkers()))
    )
  } else {
    # No refits: every draw is the same shared baseline (shared references).
    fitted_draws <- rep(list(baseline), nsim)
  }

  # gamlss per-trajectory coefficient draws: one set per outer draw (also for a
  # shared baseline fit), drawn here with the caller's RNG.
  fitted_draws <- lapply(fitted_draws, function(draw)
    lapply(draw, .gamlss_attach_param_draws, n = system_setup$inner_sims))
  out$fit_mode <- "random"
  out$fitted_draws <- fitted_draws
  out$fitted_models <- fitted_draws[[1L]]
  out$nsim <- nsim
  class(out) <- c("endogenr_fitted_system", class(system_setup))
  out
}

#' Build the per-step window-selection weight matrix
#'
#' Produces a `horizon x n_window` matrix of selection probabilities used by the
#' sliding-window [simulate_system()]: row `h` gives the probability of choosing
#' each window at forecast step `h`. Windows are ordered as in `taus`
#' (ascending; the last is the most recent). `age` is `0` for the most recent
#' window and increases into the past.
#'
#' @param policy One of `"latest"`, `"equal"`, `"decay"`.
#' @param horizon Integer number of forecast steps.
#' @param taus Integer window-end anchors (ascending).
#' @param decay Numeric in `(0, 1]`. Per-step retention at horizon 1 for the
#'   `"decay"` policy.
#' @param weights Optional override: a `function(h, age)` returning unnormalised
#'   weights, or a `horizon x n_window` numeric matrix.
#'
#' @return A row-normalised `horizon x n_window` numeric matrix.
#' @keywords internal
.window_weight_matrix <- function(policy, horizon, taus, decay = 0.5, weights = NULL) {
  nwin <- length(taus)
  age <- nwin - seq_len(nwin)              # 0 for most recent (last), older = larger

  normalize_rows <- function(W) {
    rs <- rowSums(W)
    if (any(!is.finite(rs)) || any(rs <= 0)) {
      stop("Window weights must be non-negative with a positive row sum.", call. = FALSE)
    }
    W / rs
  }

  if (!is.null(weights)) {
    if (is.function(weights)) {
      W <- matrix(0, horizon, nwin)
      for (h in seq_len(horizon)) {
        v <- as.numeric(weights(h, age))
        if (length(v) != nwin) {
          stop("`weights(h, age)` must return a length-", nwin, " vector.", call. = FALSE)
        }
        W[h, ] <- v
      }
    } else if (is.matrix(weights)) {
      if (!all(dim(weights) == c(horizon, nwin))) {
        stop("`weights` matrix must be ", horizon, " x ", nwin,
             " (horizon x n_window).", call. = FALSE)
      }
      W <- weights
    } else {
      stop("`weights` must be a function(h, age) or a horizon x n_window matrix.",
           call. = FALSE)
    }
    if (any(W < 0)) stop("Window weights must be non-negative.", call. = FALSE)
    return(normalize_rows(W))
  }

  switch(policy,
    "latest" = {
      m <- matrix(0, horizon, nwin)
      m[, nwin] <- 1
      m
    },
    "equal" = matrix(1 / nwin, horizon, nwin),
    "decay" = {
      if (!is.numeric(decay) || length(decay) != 1L || is.na(decay) ||
          decay <= 0 || decay > 1) {
        stop("`decay` must be a single number in (0, 1].", call. = FALSE)
      }
      m <- matrix(0, horizon, nwin)
      for (h in seq_len(horizon)) {
        r <- decay^(1 / h)
        v <- r^age
        m[h, ] <- v / sum(v)
      }
      m
    },
    stop("Unknown window_policy: ", policy, call. = FALSE)
  )
}

#' Run the dynamic simulation of a fitted endogenr system
#'
#' Takes the stored coefficient draws from [fit_system()] and simulates
#' outcomes for all units across the forecast horizon. No fitting happens here:
#' each outer simulation predicts using its pre-fitted draw, sequenced
#' according to the dependency graph computed in [setup_system()]. Returns one
#' long `data.table` with a `.sim` column identifying each draw.
#'
#' @details
#' The number of outer simulations is taken from
#' `length(fitted_system$fitted_draws)` (i.e. the `nsim` passed to
#' [fit_system()]). Predictive randomness (residual draws, distribution
#' samples) is consumed here with `future.seed = TRUE`.
#'
#' Parallel execution is controlled by the user via the `future` package.
#' Set a plan before calling `simulate_system()`:
#'
#' ```r
#' future::plan(future::multisession, workers = 6)
#' progressr::with_progress({
#'   res <- simulate_system(fit)
#' })
#' future::plan(future::sequential)
#' ```
#'
#' Progress reporting uses [progressr::progressor()] when the `progressr`
#' package is installed; wrap the call in [progressr::with_progress()] to
#' see a bar.
#'
#' The output carries `panel_unit` / `panel_time` attributes (the
#' `paneltools::as_panel()` convention) so downstream helpers like
#' [get_accuracy()], [plotsim()], and [sim_to_dist()] infer the panel
#' context automatically.
#'
#' `parallel` and `ncores` are deprecated and retained only for backward
#' compatibility; they emit a deprecation message and, when `parallel =
#' TRUE`, register a temporary `future::multisession` plan that is restored
#' on exit. Prefer setting the plan yourself.
#'
#' @section Sliding-window policies:
#' When `fitted_system` came from a sliding-window [fit_system()]
#' (`window = "rolling"`/`"expanding"`), `window_policy` decides how the
#' per-window fits drive each forecast step. The window applied at step `h` of
#' each simulated trajectory is drawn from row `h` of a weight matrix
#' `W[h, window]` (per-step stochastic mixture, so the marginal at each
#' `(unit, time)` is the policy-weighted mixture of the window fits):
#' \itemize{
#'   \item `"latest"`: always the most recent window (the forecast origin).
#'   \item `"equal"`: every window with equal probability.
#'   \item `"decay"`: horizon-flattening geometric decay — proximate horizons
#'     strongly favour recent windows; weights flatten toward uniform as the
#'     horizon grows. Tuned by `decay` (per-step recency retention at `h = 1`).
#' }
#' Pass `weights` for full control: either a `function(h, age)` returning
#' unnormalised weights (`age` is `0` for the most recent window, increasing into
#' the past) or a precomputed `horizon x n_window` matrix; rows are normalised to
#' sum to one. `window_policy`/`decay`/`weights` are ignored (with a warning when
#' explicitly set) for random/fixed-window fits.
#'
#' @param fitted_system An `endogenr_fitted_system` from [fit_system()].
#' @param window_policy One of `"latest"` (default), `"equal"`, or `"decay"`.
#'   Only used for sliding-window fits; see the Sliding-window policies section.
#' @param decay Numeric in `(0, 1]`. Per-step recency retention for
#'   `window_policy = "decay"` at horizon 1 (smaller = steeper recency
#'   preference). Default `0.5`.
#' @param weights Optional custom window weights overriding `window_policy`: a
#'   `function(h, age)` or a `horizon x n_window` matrix.
#' @param parallel Logical. Deprecated. Use [future::plan()] before calling.
#' @param ncores Integer. Deprecated. Use [future::plan()] before calling.
#'
#' @return A `data.table` with all simulation columns plus `.sim` (integer
#'   `1..nsim * inner_sims`). Carries `panel_unit` and `panel_time`
#'   attributes.
#' @seealso [setup_system()], [fit_system()], [get_accuracy()], [plotsim()],
#'   [sim_to_dist()]
#' @family simulation
#' @export
simulate_system <- function(fitted_system,
                            window_policy = c("latest", "equal", "decay"),
                            decay = 0.5, weights = NULL,
                            scenario_params = NULL,
                            parallel = FALSE, ncores = 6) {
  if (!inherits(fitted_system, "endogenr_fitted_system")) {
    stop("`fitted_system` must be the output of fit_system().", call. = FALSE)
  }
  policy_set <- !missing(window_policy) || !missing(weights)
  window_policy <- match.arg(window_policy)

  if (!missing(parallel) || !missing(ncores)) {
    .Deprecated(
      msg = paste0(
        "The `parallel` and `ncores` arguments are deprecated.\n",
        "Set your own plan before calling simulate_system(), e.g.:\n",
        "  future::plan(future::multisession, workers = 6)\n",
        "  result <- simulate_system(fit)\n",
        "  future::plan(future::sequential)"
      )
    )
    if (parallel) {
      old_plan <- future::plan()
      on.exit(future::plan(old_plan), add = TRUE)
      future::plan(future::multisession, workers = ncores, gc = TRUE)
    }
  }

  is_sliding <- !is.null(fitted_system$window_fits)
  if (!is_sliding && policy_set) {
    warning("`window_policy`/`weights` are ignored unless `fitted_system` was fit ",
            "with a sliding window (window = \"rolling\"/\"expanding\").",
            call. = FALSE)
  }

  # --- Validate scenario_params --------------------------------------------
  if (!is.null(scenario_params) &&
      !inherits(scenario_params, "endogenr_scenario_params")) {
    stop("`scenario_params` must be the output of setup_param() or NULL.",
         call. = FALSE)
  }

  if (!is.null(scenario_params)) {
    # Dims compatibility: refuse a params object built for a different fit.
    sp_dims <- attr(scenario_params, "dims")
    if (!is.null(sp_dims)) {
      sp_nsim <- as.integer(sp_dims$nsim)
      sp_is   <- as.integer(sp_dims$inner_sims)
      sp_h    <- as.integer(sp_dims$horizon)
      fs_nsim <- as.integer(if (!is.null(fitted_system$nsim))
                              fitted_system$nsim
                            else length(fitted_system$fitted_draws))
      if (!identical(sp_nsim, fs_nsim) ||
          !identical(sp_is, as.integer(fitted_system$inner_sims)) ||
          !identical(sp_h,  as.integer(fitted_system$horizon))) {
        stop("scenario_params was built for a different fit; rebuild with setup_param().",
             call. = FALSE)
      }
    }

    # linear+gamlss guard: any coef override on an unsupported model type errors.
    for (oc in names(scenario_params)) {
      entry <- scenario_params[[oc]]
      if (!is.null(entry$coef) && length(entry$coef$effective) > 0L) {
        if (!isTRUE(entry$coef$overridable)) {
          mdl  <- Filter(function(m) !is.null(m$outcome) && m$outcome == oc,
                         fitted_system$fitted_models)
          type <- if (length(mdl) > 0L) class(mdl[[1L]])[1L] else "unknown"
          stop("coefficient overrides are supported only for `linear` and `gamlss` models; ",
               "outcome '", oc, "' is ", type, ".", call. = FALSE)
        }
      }
    }
  }

  nsim <- fitted_system$nsim
  if (is.null(nsim)) nsim <- length(fitted_system$fitted_draws)

  # --- Default scenario: bake under caller's current RNG state --------------
  # When scenario_params is NULL, build defaults (time-FE AR(1), unit-FE
  # persist with active = FALSE) here.  An explicit object uses its pre-baked
  # draws.  set.seed(); simulate_system(fit) therefore produces varied time-FE
  # offsets deterministically, matching historical behaviour.
  if (is.null(scenario_params)) scenario_params <- setup_param(fitted_system)

  # Pre-slice scenario once per outer draw in the main process.  Workers
  # receive the already-sliced per-draw scenario via the paired payload,
  # avoiding broadcast of the full (nsim x ...) arrays to every worker.
  scenario_slices <- lapply(seq_len(nsim), function(i)
    .slice_scenario(scenario_params, i))

  # The (large) simulation grid and the predict-time context ride as globals so
  # they ship once per worker; the per-iteration payload is one draw's models
  # plus its pre-sliced scenario.
  simulation_data <- fitted_system$simulation_data
  ctx <- fitted_system$ctx
  test_start <- fitted_system$test_start
  horizon <- fitted_system$horizon
  execution_order <- fitted_system$execution_order
  inner_sims <- fitted_system$inner_sims

  # progressr support: users opt in via progressr::with_progress()
  p <- if (requireNamespace("progressr", quietly = TRUE)) {
    progressr::progressor(steps = nsim)
  } else {
    function(...) invisible(NULL)
  }

  if (is_sliding) {
    window_fits <- fitted_system$window_fits
    baseline    <- fitted_system$baseline
    taus        <- fitted_system$window_taus
    nwin        <- length(taus)
    refit_idx   <- which(!vapply(window_fits, is.null, logical(1)))

    # Outcome names for each refit spec (worker only needs the name, not the
    # position index into window_fits).
    refit_oc <- vapply(refit_idx, function(j) window_fits[[j]][[1L]][[1L]]$outcome,
                       character(1))

    # Precompute the shared non-refit models once (avoids Filter() per draw).
    models <- Filter(Negate(is.null), baseline)

    W <- .window_weight_matrix(window_policy, horizon, taus, decay, weights)

    # Pre-slice window_fits by draw: draw_fits[[i]][[k]][[w]] is the fit for
    # draw i, refit spec k (in refit_idx order), window w. Building this list
    # in the main process is cheap (only references are copied, not the model
    # objects themselves). Crucially, the paired payload is passed as the
    # iterated X so future.apply partitions it across workers rather than
    # broadcasting the entire nsim store to every worker.
    # window_fits and baseline are deliberately excluded from future.globals.
    # Scenario FE/coef parameters are baked once per draw from that draw's
    # forecast-origin fit and applied at every step; the per-step window refits
    # still drive the neutralised base prediction.
    draw_fits <- lapply(seq_len(nsim), function(i)
      lapply(seq_along(refit_idx), function(k) {
        j <- refit_idx[k]
        lapply(seq_len(nwin), function(w) window_fits[[j]][[w]][[i]])
      }))

    X_sliding <- lapply(seq_len(nsim), function(i)
      list(dwf = draw_fits[[i]], scen = scenario_slices[[i]]))

    future_globals <- list(
      simulation_data = simulation_data, ctx = ctx, test_start = test_start,
      horizon = horizon, execution_order = execution_order, inner_sims = inner_sims,
      models = models, refit_oc = refit_oc, W = W, nwin = nwin
    )
    if (!is.null(fitted_system$globals)) {
      for (fn_name in names(fitted_system$globals)) {
        future_globals[[fn_name]] <- fitted_system$globals[[fn_name]]
      }
    }

    simulation_results <- future.apply::future_lapply(
      X_sliding,
      function(payload) {
        dwf  <- payload$dwf
        scen <- payload$scen
        sim <- data.table::copy(simulation_data)
        sim <- process_independent_models(sim, models, ctx, test_start, horizon, inner_sims)
        schedules <- list()
        for (k in seq_along(refit_oc)) {
          wsel <- vapply(seq_len(horizon),
                         function(h) sample.int(nwin, 1L, prob = W[h, ]), integer(1))
          schedules[[refit_oc[k]]] <- lapply(seq_len(horizon), function(h) dwf[[k]][[wsel[h]]])
        }
        sim <- process_dependent_models(sim, models, ctx, test_start, horizon,
                                        execution_order, schedules = schedules,
                                        scenario = scen)
        .tc <- ctx_time(ctx); sim <- .dt_rows(sim, sim[[.tc]] >= test_start)
        p()
        sim
      },
      future.seed = TRUE,
      future.globals = future_globals,
      future.packages = c("endogenr", "data.table"),
      future.chunk.size = max(1L, ceiling(nsim / future::nbrOfWorkers()))
    )
  } else {
    fitted_draws <- fitted_system$fitted_draws

    X_standard <- lapply(seq_len(nsim), function(i)
      list(models = fitted_draws[[i]], scen = scenario_slices[[i]]))

    future_globals <- list(
      simulation_data = simulation_data, ctx = ctx, test_start = test_start,
      horizon = horizon, execution_order = execution_order, inner_sims = inner_sims
    )
    if (!is.null(fitted_system$globals)) {
      for (fn_name in names(fitted_system$globals)) {
        future_globals[[fn_name]] <- fitted_system$globals[[fn_name]]
      }
    }

    simulation_results <- future.apply::future_lapply(
      X_standard,
      function(payload) {
        models <- payload$models
        scen   <- payload$scen
        sim <- data.table::copy(simulation_data)
        sim <- process_independent_models(sim, models, ctx, test_start, horizon, inner_sims)
        sim <- process_dependent_models(sim, models, ctx, test_start, horizon,
                                        execution_order, scenario = scen)
        .tc <- ctx_time(ctx); sim <- .dt_rows(sim, sim[[.tc]] >= test_start)
        p()
        sim
      },
      future.seed = TRUE,
      future.globals = future_globals,
      future.packages = c("endogenr", "data.table"),
      future.chunk.size = max(1L, ceiling(nsim / future::nbrOfWorkers()))
    )
  }

  # Bind results and create .sim ID
  results <- data.table::rbindlist(simulation_results, idcol = ".id")

  # Unique .sim across (outer_id, inner_sim) pairs, computed arithmetically:
  # the grid always carries sim = 1..inner_sims per outer draw, so this
  # reproduces the old first-appearance numbering (unique() + merge) without
  # a full-table merge — O(n) in place, and it keeps the (unit, sim, time)
  # row order instead of re-sorting by (.id, sim).
  results[, .sim := (.id - 1L) * inner_sims + sim]
  results[, c(".id", "sim") := NULL]

  # Stamp panel attributes (paneltools::as_panel convention) so downstream
  # helpers can infer the panel context without the user passing it.
  data.table::setattr(results, "panel_unit", ctx_unit(fitted_system$ctx))
  data.table::setattr(results, "panel_time", ctx_time(fitted_system$ctx))
  results[]

  return(results)
}

#' Nest simulation draws into list-columns
#'
#' Groups simulation results by (unit, time) and collapses each output variable
#' into a list of draws per cell.
#'
#' @param simulation_results A data.table from [simulate_system()].
#' @param outputs Character vector of column names to nest.
#' @param ctx A `panel_context` object. Optional; inferred from
#'   `simulation_results` if it carries `panel_unit` / `panel_time` attributes
#'   (e.g. produced by [simulate_system()] or `paneltools::as_panel()`).
#' @param sim_var Character. Name of the simulation ID column (default ".sim").
#'
#' @return A data.table with one row per (unit, time), output columns as list-columns.
#' @family postprocess
#' @export
sim_to_dist <- function(simulation_results, outputs, ctx = NULL, sim_var = ".sim") {
  if (is.null(ctx)) {
    ctx <- .infer_ctx(simulation_results)
    if (is.null(ctx)) {
      stop(
        "Could not infer panel context. Pass `ctx = panel_context(unit, time)` ",
        "or supply a `paneltools::as_panel()` data object.",
        call. = FALSE
      )
    }
  }
  keys <- c(ctx_unit(ctx), ctx_time(ctx))
  dt <- data.table::as.data.table(simulation_results)
  dt[, lapply(.SD, list), by = keys, .SDcols = outputs]
}

# Internal NA-safe scoring kernel shared by get_accuracy() and
# get_lh_accuracy(). Scores a list of draw vectors against a truth vector,
# returning CRPS, MAE, Winkler, log scores (scoringRules::logs_sample,
# KDE-based) and Dawid-Sebastiani scores (scoringRules::dss_sample). NA truth
# or an empty (all-NA) draw vector yields NA for that row; the log score and
# DSS are also NA when fewer than 2 non-NA draws remain. Non-finite log scores
# (point-mass draws, truth far outside the draws) are kept as-is, as is the NaN
# DSS of zero-variance draws.
.score_draws <- function(draws, y, level = 50) {
  alpha <- 1 - level / 100
  n <- length(draws)
  crps <- rep(NA_real_, n)
  mae  <- rep(NA_real_, n)
  winkler <- rep(NA_real_, n)
  logs <- rep(NA_real_, n)
  dss  <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    d <- draws[[i]]
    d <- d[!is.na(d)]
    yi <- y[i]
    if (length(d) == 0L || is.na(yi)) next
    crps[i] <- scoringRules::crps_sample(y = yi, dat = d)
    mae[i]  <- abs(stats::median(d) - yi)
    qs <- unname(stats::quantile(d, c(alpha / 2, 1 - alpha / 2)))
    lo <- qs[1L]; hi <- qs[2L]
    penalty <- if (yi < lo) (2 / alpha) * (lo - yi)
               else if (yi > hi) (2 / alpha) * (yi - hi)
               else 0
    winkler[i] <- (hi - lo) + penalty
    if (length(d) >= 2L) {
      logs[i] <- scoringRules::logs_sample(y = yi, dat = d)
      dss[i]  <- scoringRules::dss_sample(y = yi, dat = d)
    }
  }
  list(crps = crps, mae = mae, winkler = winkler, logs = logs, dss = dss)
}

# Validate the per-cell cap used by logs_capped.
.check_logs_cap <- function(logs_cap) {
  if (!is.numeric(logs_cap) || length(logs_cap) != 1L || is.na(logs_cap)) {
    stop("`logs_cap` must be a single non-missing number.", call. = FALSE)
  }
  invisible(logs_cap)
}

# Group-level summaries of per-cell scores (columns crps, mae, winkler, logs,
# dss on `scored`). logs_capped / logs_median / logs_n_inf stay informative
# when individual log scores are Inf (point-mass draws, KDE underflow).
.aggregate_scores <- function(scored, by, logs_cap) {
  scored[, .(crps        = mean(crps, na.rm = TRUE),
             mae         = mean(mae, na.rm = TRUE),
             winkler     = mean(winkler, na.rm = TRUE),
             logs        = mean(logs, na.rm = TRUE),
             logs_capped = mean(pmin(logs, logs_cap), na.rm = TRUE),
             logs_median = stats::median(logs, na.rm = TRUE),
             logs_n_inf  = sum(is.infinite(logs)),
             dss         = mean(dss, na.rm = TRUE)),
         by = by]
}

#' Calculate probabilistic accuracy scores for simulations
#'
#' Computes CRPS, MAE, Winkler, log and Dawid-Sebastiani scores by comparing
#' simulation draws against observed truth. Uses [scoringRules::crps_sample()]
#' for CRPS, [scoringRules::logs_sample()] (kernel density estimate of the
#' draws) for the log score, and [scoringRules::dss_sample()] (mean and
#' variance of the draws) for the Dawid-Sebastiani score.
#'
#' By default scores are aggregated per unit. Pass `test_start` to add a
#' `horizon` column (`time - test_start + 1`) and `by` to control the grouping
#' (e.g. `by = c(groupvar, "horizon")` for a per-(unit, horizon) breakdown that
#' lines up with [get_lh_accuracy()] and [compare_approaches()]). `transform`
#' applies a function to both draws and truth before scoring.
#'
#' The log score is `NA` for cells with fewer than 2 non-missing draws, and is
#' infinite for degenerate (point-mass) or far-off forecasts, so the group mean
#' `logs` can be `Inf`/`NaN`. Robust companions: `logs_capped` averages
#' per-cell log scores after capping them from above at `logs_cap` (an `Inf`
#' cell costs exactly `logs_cap`; the cap is upper only, so a `-Inf` cell from
#' a point mass hitting the truth stays `-Inf`), `logs_median` is the median
#' per-cell log score, and `logs_n_inf` counts infinite (`+Inf` or `-Inf`)
#' cells (integer, 0 when none). `dss` is finite for any non-degenerate draws;
#' point-mass cells give `NaN`. `NA`/`NaN` cells are dropped from every
#' summary.
#'
#' @param simulation_results A data.table from [simulate_system()], filtered to
#'   the forecast period.
#' @param outcome Character. Name of the outcome variable to score.
#' @param truth A data.frame/data.table with observed values. Must contain the
#'   groupvar, timevar, and outcome columns.
#' @param ctx A `panel_context` object. Optional; inferred from
#'   `simulation_results` first, then `truth`, if either carries
#'   `panel_unit` / `panel_time` attributes (e.g. produced by
#'   [simulate_system()] or `paneltools::as_panel()`).
#' @param sim_var Character. Name of the simulation ID column (default ".sim").
#' @param level Numeric. Coverage level for the Winkler score (default 50).
#' @param test_start Numeric or NULL. When supplied, a `horizon` column is added
#'   as `time - test_start + 1` before aggregation.
#' @param by Character vector of grouping columns for aggregation. Defaults to
#'   the unit column. Including `"horizon"` requires `test_start`.
#' @param transform Function or NULL. Applied to both draws and truth before
#'   scoring (score on a transformed scale).
#' @param logs_cap Numeric. Upper cap applied to each per-cell log score before
#'   averaging into `logs_capped` (default 10); an infinite cell then costs
#'   exactly `logs_cap`.
#'
#' @return A data.table of scores, one row per group in `by`, with columns
#'   `crps`, `mae`, `winkler`, `logs`, `logs_capped`, `logs_median`,
#'   `logs_n_inf`, `dss`.
#' @family postprocess
#' @export
get_accuracy <- function(simulation_results, outcome, truth, ctx = NULL,
                         sim_var = ".sim", level = 50, test_start = NULL,
                         by = NULL, transform = NULL, logs_cap = 10) {
  .check_logs_cap(logs_cap)
  if (is.null(ctx)) {
    ctx <- .infer_ctx(simulation_results, truth)
    if (is.null(ctx)) {
      stop(
        "Could not infer panel context. Pass `ctx = panel_context(unit, time)` ",
        "or supply a `paneltools::as_panel()` data object.",
        call. = FALSE
      )
    }
  }
  unit_col <- ctx_unit(ctx)
  time_col <- ctx_time(ctx)

  if (!data.table::is.data.table(simulation_results)) {
    simulation_results <- data.table::as.data.table(simulation_results)
  }
  if (!data.table::is.data.table(truth)) {
    truth <- data.table::as.data.table(as.data.frame(truth))
  }

  group_by <- if (is.null(by)) unit_col else by
  if ("horizon" %in% group_by && is.null(test_start)) {
    stop("`by` includes 'horizon' but `test_start` was not supplied.",
         call. = FALSE)
  }

  # Nest draws per (unit, time)
  draws_dt <- simulation_results[, .(draws = list(get(outcome))), by = c(unit_col, time_col)]

  # Merge with truth
  truth_cols <- c(unit_col, time_col, outcome)
  truth_sub <- truth[, ..truth_cols]
  data.table::setnames(truth_sub, outcome, ".truth")
  scored <- merge(draws_dt, truth_sub, by = c(unit_col, time_col))

  # Optional scoring-scale transform applied to both draws and truth
  if (!is.null(transform)) {
    scored[, draws := lapply(draws, transform)]
    scored[, .truth := transform(.truth)]
  }

  # Score per (unit, time) with the shared NA-safe kernel
  sc <- .score_draws(scored$draws, scored$.truth, level)
  scored[, `:=`(crps = sc$crps, mae = sc$mae, winkler = sc$winkler,
                logs = sc$logs, dss = sc$dss)]

  # Optional horizon dimension
  if (!is.null(test_start)) {
    scored[, horizon := get(time_col) - test_start + 1L]
  }

  # Aggregate
  .aggregate_scores(scored, group_by, logs_cap)
}

#' Plot simulations for selected outcome and units
#'
#' Computes quantile ribbons from simulation draws and plots them alongside
#' observed truth data.
#'
#' @param simulation_results A data.table from [simulate_system()], filtered to
#'   the forecast period.
#' @param outcome Character. Name of the outcome variable to plot.
#' @param units Vector of unit IDs to include.
#' @param true_data A data.frame/data.table with observed historical data.
#' @param ctx A `panel_context` object. Optional; inferred from
#'   `simulation_results` first, then `true_data`, if either carries
#'   `panel_unit` / `panel_time` attributes (e.g. produced by
#'   [simulate_system()] or `paneltools::as_panel()`).
#' @param sim_var Character. Name of the simulation ID column (default ".sim").
#'
#' @return A ggplot object.
#' @family postprocess
#' @export
plotsim <- function(simulation_results, outcome, units, true_data, ctx = NULL, sim_var = ".sim") {
  if (is.null(ctx)) {
    ctx <- .infer_ctx(simulation_results, true_data)
    if (is.null(ctx)) {
      stop(
        "Could not infer panel context. Pass `ctx = panel_context(unit, time)` ",
        "or supply a `paneltools::as_panel()` data object.",
        call. = FALSE
      )
    }
  }
  unit_col <- ctx_unit(ctx)
  time_col <- ctx_time(ctx)

  if (!data.table::is.data.table(simulation_results)) {
    simulation_results <- data.table::as.data.table(simulation_results)
  }
  if (!data.table::is.data.table(true_data)) {
    true_data <- data.table::as.data.table(as.data.frame(true_data))
  }

  # Filter to selected units
  sim_sub <- .dt_rows(simulation_results,
                      simulation_results[[unit_col]] %in% units)
  truth_sub <- .dt_rows(true_data, true_data[[unit_col]] %in% units)

  # Compute quantile ribbons
  probs <- c(0.025, 0.10, 0.25, 0.50, 0.75, 0.90, 0.975)
  ribbons <- sim_sub[, {
    vals <- get(outcome)
    qs <- as.list(stats::quantile(vals, probs = probs, na.rm = TRUE))
    names(qs) <- paste0("q", gsub("\\.", "", sprintf("%.3f", probs)))
    qs
  }, by = c(unit_col, time_col)]

  p <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = ribbons,
      ggplot2::aes(x = .data[[time_col]], ymin = q0025, ymax = q0975,
                   group = .data[[unit_col]]),
      fill = "steelblue", alpha = 0.15) +
    ggplot2::geom_ribbon(data = ribbons,
      ggplot2::aes(x = .data[[time_col]], ymin = q0100, ymax = q0900,
                   group = .data[[unit_col]]),
      fill = "steelblue", alpha = 0.2) +
    ggplot2::geom_ribbon(data = ribbons,
      ggplot2::aes(x = .data[[time_col]], ymin = q0250, ymax = q0750,
                   group = .data[[unit_col]]),
      fill = "steelblue", alpha = 0.3) +
    ggplot2::geom_line(data = ribbons,
      ggplot2::aes(x = .data[[time_col]], y = q0500, group = .data[[unit_col]]),
      color = "steelblue", linewidth = 0.8) +
    ggplot2::geom_line(data = truth_sub,
      ggplot2::aes(x = .data[[time_col]], y = .data[[outcome]],
                   group = .data[[unit_col]])) +
    ggplot2::facet_wrap(stats::as.formula(paste("~", unit_col))) +
    ggplot2::labs(y = outcome) +
    ggplot2::theme_minimal()

  return(p)
}
