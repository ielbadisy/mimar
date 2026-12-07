# Resolve the `imputer`, `predictors` and `visit` arguments of impute() into a
# per-variable plan: `specs` (user-level mimar_imputer per imputed variable),
# `methods` (the method actually run, after type compatibility), `pred`
# (predictor names per variable), `visit` (visit sequence), `passive`
# (formulas) and `sources` (variables each passive formula reads).
.chained_plan <- function(x, imputer = "pmm", fit_args = list(), predictors = NULL, visit = NULL,
                          passive = NULL, where = NULL) {
  vars <- names(x)
  passive <- .check_passive(passive, vars)
  pv <- names(passive)
  wh <- .check_where(where, x)
  incomplete <- setdiff(vars[vapply(wh, any, logical(1))], pv)
  single <- inherits(imputer, "mimar_imputer") || (length(imputer) == 1 && is.null(names(imputer)))
  specs <- list(); spec <- NULL
  if (single) {
    spec <- .as_spec(imputer, fit_args)
    specs[incomplete] <- list(spec)
  } else {
    if (is.null(names(imputer))) {
      if (length(imputer) != length(vars)) {
        .mimar_stop("An unnamed `imputer` vector must have one entry per column of `x`.")
      }
      names(imputer) <- vars
    }
    bad <- setdiff(names(imputer), vars)
    if (length(bad)) .mimar_stop("`imputer` names not in the data: ", paste(bad, collapse = ", "), ".")
    for (nm in incomplete) {
      s <- if (nm %in% names(imputer)) imputer[[nm]] else .chained_method_for(x[[nm]])
      if (identical(s, "")) next
      s <- .as_spec(s, if (is.character(s)) fit_args[.tunable(s)])
      if (identical(s$method, "missknn")) {
        .mimar_stop("'missknn' imputes the whole table; use it as the single `imputer`.")
      }
      specs[[nm]] <- s
    }
  }
  methods <- stats::setNames(rep("none", length(vars)), vars)
  methods[incomplete] <- ""
  for (nm in names(specs)) methods[[nm]] <- .compatible_imputer_method(specs[[nm]]$method, x[[nm]])
  methods[pv] <- vapply(passive, function(f) paste(deparse(f), collapse = ""), character(1))
  targets <- names(specs)
  sources <- lapply(passive, function(f) intersect(all.vars(f), vars))
  # Variables keeping NA cells (not imputed, or NA outside `where`) cannot be
  # predictors (mice keeps them and leaves the affected rows unimputed).
  usable <- vars[vapply(vars, function(v) {
    !any(is.na(x[[v]]) & !(wh[[v]] & v %in% c(targets, pv)))
  }, logical(1))]
  pred <- lapply(stats::setNames(nm = targets), function(nm) {
    setdiff(intersect(.predictor_set(predictors, nm, vars), usable), c(nm, .circular(nm, sources)))
  })
  list(specs = specs, spec = spec, methods = methods, pred = pred,
       visit = .visit_sequence(visit, x, targets), passive = passive, sources = sources, where = wh)
}

.check_where <- function(where, x) {
  if (is.null(where)) return(lapply(x, is.na))
  w <- as.matrix(where)
  if (!is.logical(w) || !identical(dim(w), dim(x)) || anyNA(w) ||
      !is.null(colnames(w)) && !identical(colnames(w), names(x))) {
    .mimar_stop("`where` must be a logical matrix without NA, with the dimensions and column names of `x`.")
  }
  stats::setNames(lapply(seq_len(ncol(w)), function(j) unname(w[, j])), names(x))
}

.check_passive <- function(passive, vars) {
  if (is.null(passive) || !length(passive)) return(list())
  ok <- is.list(passive) && !is.null(names(passive)) &&
    all(vapply(passive, function(f) inherits(f, "formula") && length(f) == 2, logical(1)))
  if (!ok) {
    .mimar_stop("`passive` must be a named list of one-sided formulas, e.g. list(bmi = ~ I(wt / ht^2)).")
  }
  bad <- setdiff(names(passive), vars)
  if (length(bad)) .mimar_stop("`passive` names not in the data: ", paste(bad, collapse = ", "), ".")
  passive
}

# Passive variables computed from `nm` would feed `nm` back into its own model.
.circular <- function(nm, sources) names(sources)[vapply(sources, function(s) nm %in% s, logical(1))]

# Recompute the passive variables that read `changed` (all when NULL) in
# their cells to impute `wh` (a named list of logical vectors).
.passive_update <- function(completed, passive, sources, wh, changed = NULL) {
  for (p in names(passive)) {
    if (!any(wh[[p]]) || !is.null(changed) && !changed %in% sources[[p]]) next
    v <- eval(passive[[p]][[2]], completed, environment(passive[[p]]))
    completed[[p]][wh[[p]]] <- rep_len(as.vector(v), nrow(completed))[wh[[p]]]
  }
  completed
}

# mice-style 0/1 matrix (row = target, column = predictor) of a predictor list
.pred_matrix <- function(vars, pred) {
  pm <- matrix(0L, length(vars), length(vars), dimnames = list(vars, vars))
  for (nm in names(pred)) pm[nm, pred[[nm]]] <- 1L
  pm
}

.as_spec <- function(s, args = list()) {
  if (inherits(s, "mimar_imputer")) {
    if (length(args)) s$args <- utils::modifyList(s$args %||% list(), args)
    return(s)
  }
  do.call(imputer, c(list(as.character(s)[1]), args))
}

.tunable <- function(method) {
  exists(method, envir = .custom_imputers, inherits = FALSE) ||
    method %in% c("rf", "ranger", "cart", "rpart", "nbayes", "svm", "bart", "glmnet", "fastgbm",
                  "xgboost", "famd", "superlearner", "sl", "densemlp")
}

.predictor_set <- function(predictors, nm, vars) {
  if (is.null(predictors)) return(vars)
  if (is.matrix(predictors) || is.data.frame(predictors)) {
    p <- as.matrix(predictors)
    if (!identical(dim(p), rep(length(vars), 2))) {
      .mimar_stop("`predictors` must be a square matrix with one row and column per column of `x`.")
    }
    dimnames(p) <- list(rownames(p) %||% vars, colnames(p) %||% vars)
    if (!setequal(rownames(p), vars) || !setequal(colnames(p), vars)) {
      .mimar_stop("`predictors` row and column names must be the column names of `x`.")
    }
    return(colnames(p)[p[nm, ] != 0])
  }
  if (!is.list(predictors) || is.null(names(predictors))) {
    .mimar_stop("`predictors` must be a 0/1 matrix or a named list of predictor names.")
  }
  bad <- setdiff(c(names(predictors), unlist(predictors)), vars)
  if (length(bad)) {
    .mimar_stop("`predictors` refers to unknown variable(s): ", paste(bad, collapse = ", "), ".")
  }
  if (nm %in% names(predictors)) as.character(predictors[[nm]]) else vars
}

.visit_sequence <- function(visit, x, targets) {
  if (is.null(visit) || identical(visit, "roman")) return(targets)
  if (identical(visit, "monotone")) {
    return(targets[order(colSums(is.na(x[targets])))])
  }
  if (is.numeric(visit)) visit <- names(x)[visit]
  bad <- setdiff(visit, names(x))
  if (length(bad) || anyNA(visit)) {
    .mimar_stop("`visit` refers to unknown variable(s): ", paste(bad, collapse = ", "), ".")
  }
  visit[visit %in% targets]
}

.impute_chained <- function(x, m = 5, maxit = 5, seed = NULL, plan, donors = 5, ncore = 1,
                            verbose = FALSE, progress = FALSE, init = "random") {
  if (!is.numeric(maxit) || length(maxit) != 1 || maxit < 0) {
    .mimar_stop("`maxit` must be a non-negative integer.")
  }
  maxit <- as.integer(maxit)
  # spmm is one sweep by definition: further iterations would repeat it
  if (length(plan$specs) && all(plan$methods[names(plan$specs)] == "spmm")) maxit <- min(maxit, 1L)
  if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose)) {
    .mimar_stop("`verbose` must be `TRUE` or `FALSE`.")
  }
  if (!is.logical(progress) || length(progress) != 1 || is.na(progress)) {
    .mimar_stop("`progress` must be `TRUE` or `FALSE`.")
  }
  if (!is.numeric(ncore) || length(ncore) != 1 || is.na(ncore) || ncore < 1) {
    .mimar_stop("`ncore` must be a positive integer.")
  }
  ncore <- as.integer(ncore)
  if (!is.numeric(donors) || length(donors) != 1 || is.na(donors) || donors < 1) {
    .mimar_stop("`donors` must be a positive integer.")
  }
  donors <- as.integer(donors)
  init <- match.arg(init, c("random", "meanmode"))
  missing_vars <- names(x)[colSums(is.na(x)) > 0]
  variable_methods <- plan$methods
  label <- .plan_label(plan)
  missing_cells <- sum(is.na(x))
  if (verbose) {
    .mimar_progress("Starting chained imputation.")
    .mimar_progress(sprintf(
      "Data: %s rows x %s columns; %s missing cell%s in %s variable%s.",
      nrow(x), ncol(x), missing_cells, .plural_s(missing_cells),
      length(missing_vars), .plural_s(length(missing_vars))
    ))
    .mimar_progress(sprintf(
      "Plan: m = %s completed dataset%s, maxit = %s iteration%s, imputer = %s, ncore = %s.",
      m, .plural_s(m), maxit, .plural_s(maxit), label, ncore
    ))
    if (length(missing_vars)) {
      .mimar_progress(sprintf(
        "Variable methods: %s.",
        paste(sprintf("%s=%s", missing_vars, variable_methods[missing_vars]), collapse = ", ")
      ))
    } else {
      .mimar_progress("No missing variables detected; returning initialized completed datasets.")
    }
    if (ncore > 1) {
      .mimar_progress("Parallel execution is active; chain messages may arrive out of order.")
    }
  }

  chains <- functionals::fmap(
    seq_len(m),
    .impute_chained_one,
    ncores = if (ncore > 1) ncore else NULL,
    pb = progress,
    x = x,
    init = init,
    plan = plan,
    maxit = maxit,
    seed = seed,
    donors = donors,
    verbose = verbose,
    m_total = m
  )
  imputations <- lapply(chains, `[[`, "data")
  trace <- .rbind_or_empty(lapply(chains, `[[`, "trace"))
  .step_warnings(.rbind_or_empty(lapply(chains, `[[`, "warnings")), trace)
  if (verbose) {
    .mimar_progress(sprintf(
      "Finished chained imputation; generated %s completed dataset%s with %s trace row%s.",
      length(imputations), .plural_s(length(imputations)),
      nrow(trace), .plural_s(nrow(trace))
    ))
  }

  list(imputations = imputations, variable_methods = variable_methods,
       diagnostics = list(strategy = "chained_equations",
                          imputer = label,
                          engine = "internal_fit_predict",
                          donor_count = donors,
                          ncore = ncore,
                          trace = trace, rhat = rhat(trace)),
       stochastic = !all(plan$methods[names(plan$specs)] %in% .CONSTANT), maxit = maxit)
}

.plan_label <- function(plan) {
  if (!is.null(plan$spec)) return(plan$spec$method)
  u <- unique(vapply(plan$specs, `[[`, character(1), "method"))
  if (length(u) == 1) u else if (!length(u)) "none" else "mixed"
}

.impute_missknn <- function(x, m, seed, donors, imputer_spec, verbose = FALSE) {
  .require_backend("missknn", "missknn")
  args <- imputer_spec$args %||% list()
  k <- args$k %||% donors
  args$k <- NULL
  if (verbose) {
    .mimar_progress("Starting missknn imputation (whole-table masked KNN, single-shot strategy).")
    .mimar_progress(sprintf(
      "Data: %s rows x %s columns; k = %s, m = %s completed dataset%s.",
      nrow(x), ncol(x), k, m, .plural_s(m)
    ))
  }
  fitted <- do.call(missknn::missknn, c(list(data = x, k = k, m = m, seed = seed), args))
  # missknn >= 1.2.0 returns the completed data (a data.frame, or a list of
  # them when m > 1); earlier versions return a `missknn` object.
  imputations <- if (inherits(fitted, "missknn")) {
    if (m == 1L) list(fitted$completed) else fitted$imputations
  } else if (is.data.frame(fitted)) {
    list(fitted)
  } else {
    unclass(fitted)
  }
  imputations <- lapply(imputations, as.data.frame)
  if (verbose) {
    .mimar_progress(sprintf(
      "Finished missknn imputation; generated %s completed dataset%s.",
      length(imputations), .plural_s(length(imputations))
    ))
  }
  list(imputations = imputations,
       variable_methods = stats::setNames(rep("missknn", ncol(x)), names(x)),
       diagnostics = list(strategy = "missknn", imputer = "missknn",
                          engine = "missknn::missknn", donor_count = k,
                          ncore = 1L, trace = .rbind_or_empty(list())),
       stochastic = TRUE)
}

.impute_chained_one <- function(mi, x, init, plan, maxit, seed, donors,
                                verbose = FALSE, m_total = NULL) {
  if (!is.null(seed)) set.seed(seed + mi - 1)
  wh <- plan$where %||% lapply(x, is.na)
  completed <- .start_values(x, wh[names(plan$specs)], init)
  completed <- .passive_update(completed, plan$passive, plan$sources, wh)
  trace <- list(); warns <- list()
  keep <- function(w) {
    warns[[length(warns) + 1L]] <<- data.frame(variable = nm, msg = w$msg, n = w$n)
    invokeRestart("muffleWarning")
  }
  if (verbose) {
    seed_note <- if (is.null(seed)) "no fixed seed" else sprintf("seed %s", seed + mi - 1)
    .mimar_progress(sprintf("Imputation %s/%s started (%s).", mi, m_total %||% mi, seed_note))
  }
  for (iter in seq_len(maxit)) {
    if (verbose) .mimar_progress(sprintf("  Iteration %s/%s.", iter, maxit))
    for (nm in plan$visit) {
      obs <- !is.na(x[[nm]])
      mis <- wh[[nm]]
      method_nm <- plan$methods[[nm]]
      if (identical(method_nm, "spmm") && iter > 1) next
      if (any(obs)) {
        completed[[nm]][mis] <- withCallingHandlers(
          .step_impute(plan$specs[[nm]], method_nm, completed, x[[nm]], which(obs), plan$pred[[nm]], nm, donors,
                       completed[mis, , drop = FALSE]),
          mimar_stepwarning = keep)
        completed <- .passive_update(completed, plan$passive, plan$sources, wh, nm)
      }
      trace[[length(trace) + 1L]] <- .imputation_trace_row(mi, iter, nm, method_nm, x[[nm]],
                                                           completed[[nm]][mis])
      if (verbose) .mimar_progress(.format_imputation_progress(trace[[length(trace)]]))
    }
    for (p in names(plan$passive)[vapply(wh[names(plan$passive)], any, logical(1))]) {
      trace[[length(trace) + 1L]] <- .imputation_trace_row(mi, iter, p, "passive", x[[p]],
                                                           completed[[p]][wh[[p]]])
    }
  }
  if (verbose) .mimar_progress(sprintf("Imputation %s/%s finished.", mi, m_total %||% mi))
  list(data = completed, trace = .rbind_or_empty(trace), warnings = .rbind_or_empty(warns))
}

# One warning per message and variable over all chains: fits affected out of the
# variable's fits, and the range of rows concerned per fit.
.step_warnings <- function(w, trace) {
  if (!NROW(w)) return(invisible())
  for (g in split(w, list(w$variable, w$msg), drop = TRUE)) {
    fits <- sum(trace$variable == g$variable[1])
    n <- range(g$n)
    warning(g$msg[1], " (variable '", g$variable[1], "': ", nrow(g), " of ", fits, " fits",
            if (all(is.finite(n))) paste0(", ", paste(unique(n), collapse = "-"), " row(s) per fit"), ").",
            call. = FALSE)
  }
}

# Fit the imputer of `nm` on the observed rows `obs` of the completed data `xc`
# and impute the rows of `newdata`.
.step_impute <- function(spec, method, xc, y, obs, predictors, nm, donors, newdata) {
  fitted <- .step_fit(spec, method, xc, y, obs, predictors, nm, donors)
  pred <- stats::predict(fitted, newdata[, predictors, drop = FALSE])
  .restore_imputed_values(y, pred, n = nrow(newdata))
}

# Constant imputers use all observed values (no bootstrap), so they are
# deterministic and identical across imputations, as in mice.
.CONSTANT <- c("mean", "median", "mode", "naive")

.step_fit <- function(spec, method, xc, y, obs, predictors, nm, donors) {
  if (method %in% .CONSTANT || isFALSE(spec$bootstrap)) {
    return(fitimputer(.clone_imputer_spec(spec, method), xc[obs, predictors, drop = FALSE], y[obs],
                      target = y, variable = nm, donors = donors))
  }
  .fit_step(.clone_imputer_spec(spec, method), method, xc, y, obs, predictors, y, nm, donors)
}

.clone_imputer_spec <- function(template, method) {
  if (is.null(template)) return(do.call(imputer, list(method)))
  if (identical(template$method, method)) return(template)
  args <- template$args %||% list()
  do.call(imputer, c(list(method, spec = template$spec), args))
}

.imputation_trace_row <- function(imputation, iteration, variable, method, target, values) {
  numeric_var <- is.numeric(target) || is.integer(target) || inherits(target, "Date")
  values <- values[!is.na(values)]
  data.frame(
    imputation = imputation,
    iteration = iteration,
    variable = variable,
    method = method,
    type = .variable_type(target),
    n_imputed = length(values),
    mean = if (numeric_var && length(values)) mean(as.numeric(values), na.rm = TRUE) else NA_real_,
    sd = if (numeric_var && length(values) > 1) stats::sd(as.numeric(values), na.rm = TRUE) else NA_real_,
    unique = length(unique(values)),
    row.names = NULL
  )
}

.chained_method_for <- function(x, method = NULL, variable = NULL) {
  if (!is.null(method)) {
    if (length(method) == 1 && is.null(names(method))) {
      return(.compatible_imputer_method(as.character(method), x))
    }
    if (!is.null(names(method)) && variable %in% names(method)) {
      return(.compatible_imputer_method(as.character(method[[variable]]), x))
    }
  }
  if (is.numeric(x) || is.integer(x) || inherits(x, "Date")) return("pmm")
  if (is.logical(x)) return("logreg")
  nlev <- length(unique(x[!is.na(x)]))
  if (nlev <= 2) "logreg" else "polyreg"
}

.compatible_imputer_method <- function(method, x) {
  imputer(method)
  task <- .target_task(x)
  if (method %in% c("rf", "ranger", "cart", "rpart", "nbayes", "svm", "bart", "glmnet",
                    "fastgbm", "xgboost", "knn", "hotdeck", "famd", "naive",
                    "superlearner", "sl", "densemlp")) {
    return(method)
  }
  if (method %in% c("mean", "median", "norm", "pmm", "spmm")) {
    if (task == "numeric") return(method)
    return(if (task == "binary") "logreg" else "polyreg")
  }
  if (method == "mode") {
    if (task == "numeric") return("median")
    return("mode")
  }
  if (method == "logreg") {
    if (task == "numeric") return("pmm")
    if (task == "multiclass") return("polyreg")
    return("logreg")
  }
  if (method == "polyreg") {
    if (task == "numeric") return("pmm")
    if (task == "binary") return("logreg")
    return("polyreg")
  }
  method
}
