#' Impute new rows with a fitted imputation
#'
#' `predict()` on a `mimar_imputation` imputes the missing cells of new data
#' (for example a test set) using the training imputation only. For each
#' completed training data set \eqn{k = 1,\ldots,m} and each variable
#' \eqn{X_j} missing in `newdata`, the imputer of \eqn{X_j} is fitted once on
#' the training rows where \eqn{X_j} was observed, with predictors taken from
#' the \eqn{k}-th completed training data:
#' \deqn{\hat f_j^{(k)}: X_{-j}^{(k),obs} \rightarrow X_j^{obs}.}
#' The missing cells of `newdata` are then filled by chained updates over
#' `maxit` iterations, using \eqn{\hat f_j^{(k)}} only. The training data and
#' the fitted models are never updated with the new rows, so no information
#' flows from the test set into the imputation models (as with the `ignore`
#' argument of `mice::mice()`).
#'
#' The per-variable imputers, predictor sets and visit sequence of the
#' training imputation are reused. A variable complete in training but
#' missing in `newdata` gets the imputer of the training call (the default
#' for its type under a per-variable specification) and all usable
#' predictors. Variables left unimputed in training (`""`) stay missing;
#' passive variables are recomputed from their formulas.
#'
#' Not available for `imputer = "missknn"`: missknn imputes the whole table in
#' one shot and keeps no per-variable model, so new rows cannot be imputed
#' from the fixed training data; stack the new rows with the training data
#' and impute them together instead.
#'
#' @param object A `mimar_imputation` from [impute()] on the training data.
#' @param newdata A data frame with the same columns as the training data.
#' @param maxit Number of chained iterations over the new rows. Default: the
#'   `maxit` of the training imputation.
#' @param seed Optional random seed.
#' @param ... Unused.
#' @return A `mimar_imputation` holding `m` completed copies of `newdata`,
#'   usable with [complete()], [with()][with.mimar_imputation()] and the pooling functions. The
#'   \eqn{k}-th copy is imputed from the \eqn{k}-th training imputation.
#' @examples
#' train <- airquality[1:120, ]
#' test <- airquality[121:153, ]
#' imp <- impute(train, m = 3, seed = 1, progress = FALSE)
#' imp_test <- predict(imp, test, seed = 2)
#' anyNA(complete(imp_test, 1))
#' @export
predict.mimar_imputation <- function(object, newdata, maxit = NULL, seed = NULL, ...) {
  .check_data_frame(newdata)
  newdata <- as.data.frame(newdata)
  train <- as.data.frame(object$data_original)
  missing_cols <- setdiff(names(train), names(newdata))
  if (length(missing_cols)) {
    .mimar_stop("`newdata` lacks training column(s): ", paste(missing_cols, collapse = ", "), ".")
  }
  newdata <- newdata[, names(train), drop = FALSE]
  if (identical(object$imputer, "missknn")) {
    .mimar_stop("predict() is not available for imputer = 'missknn'; use missknn directly.")
  }
  for (nm in names(train)) {
    if (is.factor(train[[nm]])) {
      extra <- setdiff(unique(as.character(newdata[[nm]][!is.na(newdata[[nm]])])), levels(train[[nm]]))
      if (length(extra)) {
        .mimar_stop("`newdata$", nm, "` has level(s) not seen in training: ", paste(extra, collapse = ", "), ".")
      }
      newdata[[nm]] <- factor(as.character(newdata[[nm]]), levels = levels(train[[nm]]),
                              ordered = is.ordered(train[[nm]]))
    }
  }
  maxit <- as.integer(maxit %||% object$maxit %||% 5L)
  if (!is.null(seed)) set.seed(seed)
  vars <- names(newdata)[colSums(is.na(newdata)) > 0]
  tm <- object$variable_methods
  specs <- object$imputer_specs %||% list()
  pred <- object$predictors %||% list()
  usable <- setdiff(names(train), names(tm)[tm %in% ""])
  passive <- object$passive %||% list()
  sources <- lapply(passive, function(f) intersect(all.vars(f), names(train)))
  wh <- lapply(newdata, is.na)
  vars <- setdiff(vars, c(names(tm)[tm %in% ""], names(passive)))
  for (nm in setdiff(vars, names(specs))) {
    specs[[nm]] <- if (identical(object$imputer, "mixed") || is.null(object$imputer_spec)) {
      .as_spec(.chained_method_for(train[[nm]]))
    } else object$imputer_spec
  }
  methods <- stats::setNames(vapply(vars, function(nm) {
    m_nm <- tm[[nm]]
    if (is.null(m_nm) || m_nm %in% c("none", "")) {
      m_nm <- .compatible_imputer_method(specs[[nm]]$method, train[[nm]])
    }
    m_nm
  }, character(1)), vars)
  for (nm in setdiff(vars, names(pred))) pred[[nm]] <- setdiff(usable, c(nm, .circular(nm, sources)))
  visit <- c(object$visit[object$visit %in% vars], setdiff(vars, object$visit))
  donors <- object$donors %||% 5L

  imputations <- lapply(object$imputations, function(tk) {
    tk <- as.data.frame(tk)
    fits <- lapply(stats::setNames(nm = vars), function(nm) {
      obs <- which(!is.na(train[[nm]]))
      if (!length(obs)) .mimar_stop("Variable `", nm, "` is never observed in the training data.")
      .step_fit(specs[[nm]], methods[[nm]], tk, train[[nm]], obs, pred[[nm]], nm, donors)
    })
    completed <- newdata
    for (nm in vars) completed[[nm]] <- .fill_missing_vector(completed[[nm]], .simple_fill_value(tk[[nm]]))
    completed <- .passive_update(completed, passive, sources, wh)
    for (iter in seq_len(max(1L, maxit))) {
      for (nm in visit) {
        mis <- is.na(newdata[[nm]])
        p <- stats::predict(fits[[nm]], completed[mis, pred[[nm]], drop = FALSE])
        completed[[nm]][mis] <- .restore_imputed_values(train[[nm]], p, n = sum(mis))
        completed <- .passive_update(completed, passive, sources, wh, nm)
      }
    }
    .as_dt(completed)
  })
  spec <- object$imputer_spec

  out <- list(imputations = imputations, data = imputations[[1]],
              call = match.call(), data_original = .as_dt(newdata),
              m = length(imputations), imputer = object$imputer,
              imputer_spec = spec, imputer_specs = specs[vars], predictors = pred[vars],
              predictor_matrix = .pred_matrix(names(newdata), pred[vars]),
              visit = visit, passive = passive, maxit = maxit, seed = seed,
              donors = as.integer(donors), ncore = 1L,
              variable_methods = replace(stats::setNames(rep("none", ncol(newdata)), names(newdata)),
                                         c(vars, names(passive)), c(methods, tm[names(passive)])),
              imputed_cells = .imputed_cells_summary(newdata, imputations[[1]]),
              diagnostics = list(strategy = "predict_from_training",
                                 imputer = object$imputer,
                                 engine = "internal_fit_predict",
                                 trace = .rbind_or_empty(list())),
              stochastic = TRUE, training_rows = nrow(train))
  class(out) <- c("mimar_imputation", "list")
  out
}
