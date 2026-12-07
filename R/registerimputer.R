.custom_imputers <- new.env(parent = emptyenv())

#' Register a user-defined imputer
#'
#' `registerimputer()` adds an imputer to the catalog, so that its name works
#' wherever a built-in name does: [impute()] (alone or in a per-variable
#' specification), [fitimputer()], `predict()` on fitted imputers and on
#' imputations ([predict.mimar_imputation()]), the convergence trace,
#' [rhat()] and [imputerregistry()]. The returned `mimar_imputer` can also be
#' passed to `impute()` directly.
#'
#' In each step of the chained equations, `fit(x, y, ...)` receives the
#' predictor data frame `x` and the observed target `y` (numeric, or a factor
#' or character vector for categorical targets) and returns any model object;
#' `predict(model, newdata)` must return one imputed value per row of
#' `newdata`. The values should be draws (a prediction plus noise, a donor, a
#' class sampled from probabilities), not conditional means or modal
#' classes, or the imputations will understate the variability. With
#' `bootstrap = TRUE`, `impute()` fits the learner on a bootstrap sample of the
#' observed rows, which adds parameter uncertainty between imputations (as for
#' the built-in learners); set it to `FALSE` when `fit()` draws its own
#' parameters (as `"norm"` does). Hyperparameters given to `imputer(name, ...)`
#' or through `...` of `impute()` are passed to `fit()`.
#'
#' With `bootstrap = TRUE`, `fit()` sees only the bootstrap rows. A learner
#' that imputes by predictive mean matching should, like the built-in
#' learners, score all observed rows with the bootstrap fit and use them as
#' donors (type-2 matching): out-of-bag donors bias the imputations towards
#' the observed mean under MAR. For this, give `fit()` an argument
#' `observed`: `impute()` then passes `observed = list(x, y)`, the predictors
#' and target of all observed rows, while `x` and `y` hold the bootstrap
#' sample. Outside `impute()` (e.g. in [fitimputer()]) `observed` is not
#' supplied, so give it the default `NULL`. Alternatively, set
#' `bootstrap = FALSE` and resample inside `fit()`.
#'
#' @param name Name of the imputer; cannot be a built-in name.
#' @param fit Function `(x, y, ...)` returning a model. `NULL` removes the
#'   registered imputer `name`.
#' @param predict Function `(model, newdata)` returning imputed values.
#' @param types Target types supported: any of `"numeric"`, `"binary"`,
#'   `"multiclass"`.
#' @param stochastic Logical; whether `predict()` returns random draws.
#' @param bootstrap Logical; fit on a bootstrap sample of the observed rows
#'   inside `impute()`.
#' @param description Short description shown by [imputerregistry()].
#' @return The `mimar_imputer`, invisibly.
#' @examples
#' registerimputer("lmnoise",
#'   fit = function(x, y, ...) {
#'     f <- lm(y ~ ., data.frame(y = y, x))
#'     list(f = f, s = sigma(f))
#'   },
#'   predict = function(model, newdata) {
#'     predict(model$f, newdata) + rnorm(nrow(newdata), 0, model$s)
#'   },
#'   types = "numeric", description = "Linear regression plus residual noise")
#' imp <- impute(airquality, m = 2, imputer = c(Ozone = "lmnoise"), seed = 1, progress = FALSE)
#' imp$variable_methods
#' registerimputer("lmnoise", fit = NULL)
#'
#' # learner PMM with type-2 matching: all observed rows are donors
#' registerimputer("lmpmm",
#'   fit = function(x, y, observed = NULL, ...) {
#'     f <- lm(y ~ ., data.frame(y = y, x))
#'     o <- if (is.null(observed)) list(x = x, y = y) else observed
#'     list(f = f, yhat = predict(f, o$x), y = o$y)
#'   },
#'   predict = function(model, newdata) {
#'     p <- predict(model$f, newdata)
#'     vapply(p, function(v) model$y[sample(order(abs(model$yhat - v))[1:5], 1)], numeric(1))
#'   },
#'   types = "numeric")
#' imp <- impute(airquality, m = 2, imputer = c(Ozone = "lmpmm"), seed = 1, progress = FALSE)
#' registerimputer("lmpmm", fit = NULL)
#' @export
registerimputer <- function(name, fit, predict = NULL, types = c("numeric", "binary", "multiclass"),
                            stochastic = TRUE, bootstrap = TRUE, description = "User-defined imputer") {
  name <- as.character(name)[1]
  if (name %in% .imputer_catalog()$imputer) .mimar_stop("'", name, "' is a built-in imputer.")
  if (is.null(fit)) {
    if (exists(name, envir = .custom_imputers, inherits = FALSE)) rm(list = name, envir = .custom_imputers)
    return(invisible(NULL))
  }
  if (!is.function(fit) || !is.function(predict)) .mimar_stop("`fit` and `predict` must be functions.")
  types <- match.arg(types, several.ok = TRUE)
  obj <- structure(list(method = name, implementation = "custom", package = NA_character_,
                        supports_numeric = "numeric" %in% types, supports_binary = "binary" %in% types,
                        supports_multiclass = "multiclass" %in% types, stochastic = isTRUE(stochastic),
                        spec = NULL, args = list(), fit = fit, predict = predict,
                        bootstrap = isTRUE(bootstrap), description = description),
                   class = c("mimar_imputer", "list"))
  assign(name, obj, envir = .custom_imputers)
  invisible(obj)
}

.custom_spec <- function(method, spec = NULL, ...) {
  if (!exists(method, envir = .custom_imputers, inherits = FALSE)) return(NULL)
  s <- get(method, envir = .custom_imputers)
  s$spec <- spec; s$args <- list(...)
  s
}

.fit_custom <- function(object, x, y, target, variable, ...) {
  obs <- !is.na(y)
  if (!any(obs)) .mimar_stop("Variable '", variable, "' has no observed values.")
  args <- utils::modifyList(object$args %||% list(), list(...))
  model <- do.call(object$fit, c(list(x[obs, , drop = FALSE], y[obs]), args))
  structure(list(imputer = object, model = model, target = target, variable = variable),
            class = c("mimar_imputer_fit", "list"))
}

.predict_custom <- function(object, newdata) {
  out <- object$imputer$predict(object$model, newdata)
  if (length(out) != nrow(newdata)) {
    .mimar_stop("predict() of imputer '", object$imputer$method, "' must return one value per row.")
  }
  out
}

# Built-in catalog plus the registered imputers.
.with_custom <- function(catalog) {
  cc <- .custom_catalog()
  if (nrow(cc)) rbind(catalog, as.data.frame(cc)) else catalog
}

.custom_catalog <- function() {
  objs <- mget(sort(ls(.custom_imputers)), envir = .custom_imputers)
  .rbind_or_empty(lapply(objs, function(o) {
    data.frame(imputer = o$method, implementation = "custom", package = NA_character_,
               supports_numeric = o$supports_numeric, supports_binary = o$supports_binary,
               supports_multiclass = o$supports_multiclass, stochastic = o$stochastic,
               description = o$description, stringsAsFactors = FALSE)
  }))
}
