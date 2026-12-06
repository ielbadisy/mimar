#' @describeIn impute Impute a data frame.
#' @param m Number of completed data sets to generate.
#' @param imputer Imputer name, a `mimar_imputer` specification, or a
#'   per-variable specification (as the `method` argument of `mice::mice()`): a
#'   named character vector or list mapping variables to imputer names or
#'   `mimar_imputer` objects, or an unnamed vector with one entry per column.
#'   `""` leaves a variable unimputed. Incomplete variables not named get the
#'   default (`"pmm"` for numeric, `"logreg"` for binary, `"polyreg"` for other
#'   categorical variables). Any name returned by `imputerregistry()` can be
#'   used, including user-defined imputers added with [registerimputer()].
#'   In a per-variable specification, hyperparameters in `...` reach the
#'   learner-backed imputers only; give `imputer(name, ...)` objects in a list
#'   for per-variable hyperparameters.
#' @param maxit Number of chained-equation iterations.
#' @param seed Optional random seed.
#' @param donors Number of donor candidates used by donor-based imputers.
#' @param ncore Number of CPU cores used to run completed datasets in
#'   parallel. The default, `1`, runs sequentially. Values greater than one are
#'   passed to `functionals::fmap()` as `ncores`.
#' @param verbose Logical; if `TRUE`, print an informative progress log for the
#'   chained-imputation workflow. The default, `FALSE`, runs silently.
#' @param progress Logical; if `TRUE`, display a progress bar (elapsed/ETA)
#'   over completed datasets via `functionals::fmap()`. The default runs
#'   silently unless the session is interactive and `verbose = FALSE`. Has no
#'   effect when `imputer = "missknn"`.
#' @param predictors Which variables enter the imputation model of each
#'   variable, as the `predictorMatrix` of `mice::mice()`: a square 0/1 matrix
#'   with one row (target) and one column (predictor) per column of `x`, or a
#'   named list mapping a target to its predictor names. The default, `NULL`,
#'   uses all other columns. The diagonal is ignored. Incomplete variables that
#'   are not imputed (`""` in `imputer`) are never used as predictors, since
#'   their cells stay missing.
#' @param visit Visit sequence: the order in which the imputed variables are
#'   updated within each iteration, as names or column indices (repeats
#'   allowed). The default, `NULL` (or `"roman"`), visits the incomplete
#'   variables in column order; `"monotone"` visits them by increasing number
#'   of missing values. As in mice, an imputed variable left out of `visit`
#'   keeps its starting values.
#' @param passive Passive imputation: a named list of one-sided formulas
#'   defining a variable as a function of others, e.g.
#'   `list(bmi = ~ I(wt / (ht / 100)^2))` (as `"~I(...)"` methods in mice).
#'   The missing cells of a passive variable are computed at the start of each
#'   chain and recomputed each time one of the variables in its formula is
#'   updated; it has no imputation model. To avoid circularity, a passive
#'   variable is removed from the predictors of the variables it is computed
#'   from (`bmi` does not predict `wt` or `ht`) but predicts the others.
#' @param where Logical matrix (or data frame) with the dimensions of `x`,
#'   `TRUE` for the cells to impute, as in `mice::mice()`. The default,
#'   `NULL`, is `is.na(x)`. Observed cells set to `TRUE` are overimputed: as in
#'   mice, their observed values still train the imputation models and are
#'   replaced in the completed data. Missing cells set to `FALSE` stay
#'   missing, and their variable is then not used as a predictor.
#' @param init Starting values of the cells to impute. `"random"` (default)
#'   starts each chain from random draws of the observed values of each
#'   variable, as mice, so chains start apart and R-hat ([rhat()]) can detect
#'   non-convergence; `"meanmode"` starts every chain from the median (numeric)
#'   or mode (categorical), the behaviour of mimar before 1.6.
#' @export
impute.data.frame <- function(x, m = 5, imputer = "pmm", maxit = 5, seed = NULL,
                              donors = 5, ncore = 1, verbose = FALSE,
                              progress = interactive() && !verbose,
                              predictors = NULL, visit = NULL, passive = NULL, where = NULL,
                              init = c("random", "meanmode"), ...) {
  .check_data_frame(x)
  x <- as.data.frame(x)
  if (!is.numeric(m) || length(m) != 1 || m < 1) .mimar_stop("`m` must be a positive integer.")
  m <- as.integer(m)
  init <- match.arg(init)
  fit_args <- list(...)
  if (inherits(imputer, "mimar_imputer") && identical(imputer$method, "missknn") ||
      identical(imputer, "missknn")) {
    spec <- .as_spec(imputer, fit_args)
    plan <- list(spec = spec, specs = stats::setNames(rep(list(spec), ncol(x)), names(x)))
    res <- .impute_missknn(x, m = m, seed = seed, donors = donors, imputer_spec = spec, verbose = verbose)
  } else {
    plan <- .chained_plan(x, imputer, fit_args, predictors, visit, passive, where)
    res <- .impute_chained(x, m = m, maxit = maxit, seed = seed, plan = plan, donors = donors,
                           ncore = ncore, verbose = verbose, progress = progress, init = init)
  }
  imputations <- lapply(res$imputations, .as_dt)
  first <- imputations[[1]]
  out <- list(imputations = imputations, data = first,
              call = match.call(), data_original = .as_dt(x),
              m = m, imputer = res$diagnostics$imputer,
              imputer_spec = plan$spec %||% if (length(plan$specs)) plan$specs[[1]],
              imputer_specs = plan$specs, predictors = plan$pred,
              predictor_matrix = .pred_matrix(names(x), plan$pred), visit = plan$visit,
              passive = plan$passive, where = if (!is.null(where)) as.matrix(where),
              maxit = res$maxit %||% maxit, seed = seed, init = init,
              donors = as.integer(donors),
              ncore = as.integer(ncore),
              variable_methods = res$variable_methods,
              imputed_cells = .imputed_cells_summary(x, first),
              diagnostics = res$diagnostics, stochastic = res$stochastic)
  class(out) <- c("mimar_imputation", "list")
  out
}

#' @describeIn impute Impute a `mimar_amputation` object and retain truth masks
#'   for later evaluation.
#' @param donors Number of donor candidates used by donor-based imputers.
#' @export
impute.mimar_amputation <- function(x, m = 5, imputer = "pmm", maxit = 5, seed = NULL,
                                    donors = 5, ncore = 1, verbose = FALSE,
                                    progress = interactive() && !verbose,
                                    predictors = NULL, visit = NULL, passive = NULL, where = NULL,
                                    init = c("random", "meanmode"), ...) {
  out <- impute.data.frame(x$data, m = m, imputer = imputer, maxit = maxit,
                           seed = seed, donors = donors, ncore = ncore,
                           verbose = verbose, progress = progress,
                           predictors = predictors, visit = visit, passive = passive,
                           where = where, init = init, ...)
  out$truth <- x$data_original
  out$amputation <- x
  out$mask_added <- x$mask_added
  out$mechanism <- x$mechanism
  out
}
