.imputer_catalog <- function() {
  data.frame(
    imputer = c("mean", "median", "mode", "naive", "norm", "pmm", "spmm",
                "logreg", "polyreg", "rf", "ranger", "cart", "rpart", "nbayes",
                "svm", "bart", "glmnet", "fastgbm", "xgboost", "knn", "hotdeck",
                "famd", "superlearner", "sl", "densemlp", "missknn"),
    implementation = c(rep("mimar", 9), rep("wrapped", 10), "mimar", "mimar", "wrapped",
                       "mimar", "mimar", "wrapped", "wrapped"),
    package = c(rep(NA_character_, 9), "ranger", "ranger", "rpart", "rpart", "naivebayes",
                "e1071", "BART", "glmnet", "fastgbm", "xgboost", NA, NA, "missMDA",
                NA, NA, "densemlp", "missknn"),
    supports_numeric = rep(TRUE, 26),
    supports_binary = rep(TRUE, 26),
    supports_multiclass = rep(TRUE, 26),
    stochastic = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE,
                   TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,
                   TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,
                   TRUE, TRUE, TRUE),
    description = c(
      "Observed mean, same value in every imputation",
      "Observed median, same value in every imputation",
      "Observed mode, same value in every imputation",
      "Observed median (numeric) or mode, same value in every imputation",
      "Bayesian linear regression; posterior parameter draw plus normal noise",
      "Predictive mean matching; posterior parameter draw, type-1 matching",
      "Predictive mean matching in one sweep (maxit ignored)",
      "Logistic regression; coefficient draw, class drawn from probabilities",
      "One-vs-rest logistic regressions; coefficient draws, class drawn from normalised probabilities",
      "Random forest leaf donors (Doove et al. 2014, as mice rf); bootstrap",
      "Random forest through ranger; bootstrap, predictive mean matching on all observed rows",
      "CART leaf donors or leaf class proportions (as mice cart); bootstrap",
      "CART through rpart; bootstrap, predictive mean matching, class drawn from leaf proportions",
      "Naive Bayes; bootstrap, class (or quantile bin, then donor) drawn from posterior probabilities",
      "Support vector machine; bootstrap, predictive mean matching, class drawn from Platt probabilities",
      "BART; posterior predictive draw (no bootstrap)",
      "Penalized regression through glmnet; bootstrap, predictive mean matching, class drawn",
      "Gradient boosting through fastgbm; bootstrap, predictive mean matching, class drawn",
      "Gradient boosted trees through xgboost; bootstrap, predictive mean matching, class drawn",
      "Nearest-neighbour donor on standardised predictors; bootstrap",
      "Hot deck within categorical-predictor cells, nearest on numeric predictors; bootstrap",
      "Nearest-neighbour donor in FAMD component space (not missMDA MIFAMD); bootstrap",
      "Super Learner (NNLS stack of point predictions); bootstrap, predictive mean matching, class drawn",
      "Short alias for superlearner",
      "Dense multilayer perceptron through densemlp; bootstrap, predictive mean matching, class drawn",
      "Whole-table masked kNN through missknn (single shot, maxit ignored, no predict() on new data)"
    ),
    stringsAsFactors = FALSE
  )
}

#' List available mimar imputers
#'
#' `imputerregistry()` returns the imputer names accepted by `impute()` and
#' metadata describing target-type support and backend packages. Native
#' `mimar` methods display `package = "internal"`. The result is returned as a
#' basetable.
#'
#' `stochastic` is `TRUE` when the imputations of an imputer are random draws
#' that differ between imputations; it is `FALSE` for the constant imputers
#' (`"mean"`, `"median"`, `"mode"`, `"naive"`), which impute the same value in
#' every imputation. The description names where the parameter uncertainty
#' comes from inside [impute()]: a posterior draw (`"norm"`, `"pmm"`,
#' `"spmm"`, `"logreg"`, `"polyreg"`, `"bart"`) or a bootstrap of the observed
#' rows (all other learners). `"missknn"` hands the whole table to
#' `missknn::missknn()` once (with `parallel_cores = 1` unless given): `maxit`
#' is ignored and [predict.mimar_imputation()] cannot impute new rows from it.
#'
#' @return A basetable.
#' @export
imputerregistry <- function() {
  out <- .with_custom(.imputer_catalog())
  out$available <- vapply(out$package, function(pkg) {
    is.na(pkg) || requireNamespace(pkg, quietly = TRUE)
  }, logical(1))
  out$status <- ifelse(out$available, "available", paste0("requires ", out$package))
  out$package[is.na(out$package)] <- "internal"
  .as_dt(out)
}

#' @describeIn imputer Construct a `mimar_imputer`.
#' @param spec Optional learner specification retained for future extensions.
#' @param ... Hyperparameters retained for later use by `impute()` or `fitimputer()`.
#' @export
imputer.default <- function(method, spec = NULL, ...) {
  method <- as.character(method)[1]
  custom <- .custom_spec(method, spec, ...)
  if (!is.null(custom)) return(custom)
  catalog <- .imputer_catalog()
  if (!method %in% catalog$imputer) .mimar_stop("Unknown imputer '", method, "'.")
  row <- catalog[catalog$imputer == method, , drop = FALSE]
  structure(list(method = method, implementation = row$implementation[[1]], package = row$package[[1]],
                 supports_numeric = row$supports_numeric[[1]],
                 supports_binary = row$supports_binary[[1]],
                 supports_multiclass = row$supports_multiclass[[1]],
                 stochastic = row$stochastic[[1]],
                 # missknn defaults to all cores but one, which oversubscribes forked runs
                 spec = spec, args = if (method == "missknn") utils::modifyList(list(parallel_cores = 1L), list(...))
                                     else list(...)),
            class = c("mimar_imputer", "list"))
}

#' @export
print.mimar_imputer <- function(x, ...) {
  pkg <- if (is.na(x$package %||% NA)) "" else paste0(", ", x$package)
  cat("mimar imputer '", x$method, "' (", x$implementation, pkg, "), stochastic: ", x$stochastic, "\n", sep = "")
  if (length(x$args)) {
    val <- vapply(x$args, function(v) paste(deparse(v, width.cutoff = 60L), collapse = " "), character(1))
    cat("  arguments: ", paste(names(x$args), val, sep = " = ", collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}

#' @export
imputer.mimar_imputer <- function(method, ...) {
  method
}

#' Fit an imputer learner
#'
#' `fitimputer()` trains a `mimar_imputer` on complete observed rows for one
#' target variable. [impute()] calls it for each variable and iteration; call it
#' directly to run one imputation step by hand. In the imputation loop, `x` is the predictor block
#' \eqn{X_{-j}^{obs}} and `y` is the observed target vector \eqn{X_j^{obs}}.
#'
#' The fitted object stores the original imputer descriptor and the model needed
#' by `predict()`. Native imputers are implemented directly in `mimar`; wrapped
#' imputers call their original learner packages directly:
#'
#' \itemize{
#'   \item `"norm"` fits a linear model, draws
#'     \eqn{\dot\sigma^2 = RSS / \chi^2_{n-p}} and
#'     \eqn{\dot\beta \sim N(\hat\beta, \dot\sigma^2 (X'X)^{-1})}
#'     (the posterior under a flat prior), then imputes
#'     \eqn{\tilde y = x\dot\beta + \epsilon}, with
#'     \eqn{\epsilon \sim N(0, \dot\sigma^2)}.
#'   \item `"pmm"` fits the same linear model and makes the same parameter
#'     draw, then imputes by predictive mean matching with type-1 matching:
#'     observed rows are scored with \eqn{\hat\beta}, missing rows with
#'     \eqn{\dot\beta}, and one donor is sampled at random from the
#'     `donors` closest observed rows.
#'   \item `"logreg"` fits a binomial GLM, draws its coefficients from
#'     \eqn{N(\hat\beta, \hat V)} (as `mice.impute.logreg()`) and draws classes
#'     from the resulting Bernoulli probabilities, so that `predict()` is a
#'     proper draw, as for `"norm"` and `"pmm"`.
#'   \item `"polyreg"` fits one-vs-rest binomial GLMs (not a multinomial
#'     model), draws the coefficients of each in the same way and samples
#'     classes from the normalized class probabilities. Ordered factors are
#'     imputed as unordered.
#'   \item Both augment the data with weighted pseudo-observations, as
#'     `mice` (White, Daniel and Royston, 2010; van Buuren, 2018, sec. 3.6.2):
#'     each class at \eqn{\bar x_j \pm s_j/2} of each numeric predictor and at
#'     each level of each factor, the other predictors at their mean or mode,
#'     with total weight \eqn{p + 1}. Under (quasi-)separation, e.g. a class
#'     absent from one level of a predictor, the coefficients stay finite and
#'     the draw no longer imputes that class at random probabilities.
#'   \item `"cart"` grows one `rpart` tree (`minbucket = 5`, `cp = 1e-4`) and,
#'     for a numeric target, draws one observed value among the rows in the
#'     terminal node of the incomplete row; for a categorical target it draws a
#'     class from the node's class probabilities (as `mice.impute.cart()`).
#'     `"rpart"` fits the same learner but imputes by predictive mean matching.
#'   \item `"rf"` grows a small forest (`num.trees = 10`) and draws one observed
#'     value among the rows sharing a terminal node with the incomplete row,
#'     pooled over trees (Doove, van Buuren and Dusseldorp, 2014). As in
#'     `mice.impute.rf()`, the pool holds every fitting row in the leaf, including
#'     rows out-of-bag for that tree, and a row in the leaves of several trees
#'     counts once per tree.
#'   \item `"knn"` draws one of the `donors` nearest observed rows by Euclidean
#'     distance, numeric predictors standardised by their observed mean and
#'     standard deviation and factors coded by one 0/1 indicator per level (a
#'     different level adds 2 to the squared distance, as a difference of
#'     about 1.4 standard deviations).
#'   \item `"hotdeck"` draws within the cell formed by the categorical
#'     predictors, among the `donors` rows of the cell nearest on the
#'     standardised numeric predictors (a random row of the cell when there are
#'     no numeric predictors). A row whose cell has no donor is drawn from all
#'     observed rows, with a warning.
#'   \item `"famd"` draws one of the `donors` nearest observed rows in the space
#'     of the first `ncp` components of a factor analysis of mixed data of the
#'     predictors (standardised numeric columns and level indicators divided by
#'     the square root of the level proportion). It is a donor method, not the
#'     iterative regularised FAMD imputation or MIFAMD of missMDA (Audigier,
#'     Husson and Josse); `missMDA::imputeFAMD()` is only used to complete
#'     incomplete predictors first.
#'   \item `"glmnet"` runs `cv.glmnet()` with `nfolds = 5` and `nlambda = 50`
#'     (lighter than its defaults, which are slow on wide data) and uses
#'     `lambda.min`; pass `nfolds`, `nlambda` or `alpha` to change them. For a
#'     categorical target the folds are stratified by class, a class with fewer
#'     than 3 cases in the fitting rows is left out of the model and drawn with
#'     its share in those rows, and if the fit still fails `"polyreg"` (or
#'     `"logreg"`) is used instead, with a warning, so the imputation stays a draw.
#'   \item Multithreaded backends run on one thread unless told otherwise
#'     (`num.threads` for `"ranger"`/`"rf"`, `nthread` for `"xgboost"`,
#'     `threads` for `"fastgbm"`, `parallel_cores` for `"missknn"`), so results
#'     do not depend on the machine and forked runs do not oversubscribe.
#'     `"densemlp"` and `"fastgbm"` get a seed drawn from the current random
#'     stream, which densemlp's own `set.seed()` leaves unchanged.
#'   \item `"bart"` imputes a posterior predictive draw for numeric targets
#'     (one random posterior iteration plus its residual noise); for a
#'     categorical target it draws a class from the probabilities of one random
#'     posterior iteration of `pbart()` (one fit per class, renormalised).
#'   \item `"superlearner"` (alias `"sl"`) cross-validates every imputer of
#'     `library` (default `c("pmm", "knn", "rpart")`) on its point predictions,
#'     the conditional mean for a numeric target and the class probabilities for
#'     a categorical one (squared error or Brier score), never on its random
#'     draws. The out-of-fold predictions are combined by non-negative least
#'     squares, normalised to sum to one (`metalearner = "nnls"`, the
#'     SuperLearner default); `"inverse_loss"`, `"best"` and `"equal"` weights
#'     are also available. Folds are assigned by `id` (inside [impute()] the
#'     original row of each bootstrap copy), so copies of a row never fall in
#'     both training and validation folds. A numeric target is imputed from the
#'     weighted conditional mean, a categorical one by a draw from the weighted
#'     class probabilities.
#'   \item For a categorical target, every learner draws the imputed class from
#'     its predicted class probabilities (`rpart` and `cart` leaf proportions,
#'     Platt probabilities for `"svm"`, posterior probabilities for
#'     `"nbayes"`, `"glmnet"`, `"ranger"`, `"fastgbm"`, `"xgboost"`,
#'     `"densemlp"`); none imputes the modal class.
#'   \item `"nbayes"` on a numeric target cuts it into at most five quantile
#'     bins, draws a bin from its posterior probabilities and then an observed
#'     value within the bin, so extreme values are only imputed from the
#'     extreme bins.
#'   \item For numeric targets, `"ranger"`, `"rpart"`, `"svm"`, `"glmnet"`,
#'     `"fastgbm"`, `"xgboost"`, `"densemlp"` and `"superlearner"` predict a
#'     conditional mean. `predict()` on a `fitimputer()` fit returns that mean;
#'     inside [impute()] the learner is fitted on a bootstrap sample of the
#'     observed rows, all observed rows and the incomplete rows are scored by
#'     that fit, and each incomplete row receives the observed value of one of
#'     its `donors` closest observed rows (type-2 predictive mean matching, as
#'     in mixgb), so imputations keep the residual spread and the bootstrap
#'     carries the parameter uncertainty. Matching only to the out-of-bag rows
#'     (mimar 1.5.3 and earlier) was biased under strong MAR: held-out scores
#'     are noisier than the fit at the incomplete rows, so donors with a given
#'     score had values pulled towards the observed-data mean.
#' }
#'
#' @param object A `mimar_imputer` from [imputer()], or an imputer name such as
#'   `"rf"`.
#' @param x Predictor data frame containing observed rows for the current target
#'   variable.
#' @param y Observed target vector for the current variable.
#' @param target Original target vector, used to validate type support and
#'   restore imputed values to the correct storage type.
#' @param variable Variable name used in diagnostics and error messages.
#' @param donors Number of predictive mean matching donors for `"pmm"`.
#' @param seed Optional random seed, set before fitting (the parameter draw,
#'   bootstrap or learner randomness); `predict()` draws use the stream from there.
#' @param ... Unused.
#' @return A fitted imputer, used with `predict()` to impute new rows.
#' @examples
#' d <- airquality[!is.na(airquality$Ozone), ]
#' f <- fitimputer("pmm", x = d[c("Wind", "Temp")], y = d$Ozone)
#' predict(f, airquality[is.na(airquality$Ozone), c("Wind", "Temp")])
#' @export
fitimputer <- function(object, x, y, target = y, variable = "target",
                       donors = 5, seed = NULL, ...) {
  if (!is.null(seed)) set.seed(seed)
  object <- imputer(object)
  .validate_imputer_support(object, target, variable)
  if (identical(object$implementation, "custom")) return(.fit_custom(object, x, y, target, variable, ...))
  observed <- !is.na(y)
  y <- y[observed]
  x <- x[observed, , drop = FALSE]
  if (!length(y)) .mimar_stop("Variable '", variable, "' has no observed values.")
  fit_args <- object$args %||% list()
  extra_args <- list(...)
  if (length(extra_args)) {
    fit_args <- utils::modifyList(fit_args, extra_args)
  }
  tunable_methods <- c("rf", "ranger", "cart", "rpart", "nbayes", "svm", "bart",
                       "glmnet", "fastgbm", "xgboost", "famd", "superlearner", "sl",
                       "densemlp")
  if (length(fit_args) && !(object$method %in% tunable_methods)) {
    .mimar_stop("Imputer '", object$method, "' does not accept additional hyperparameters via `...`. ",
                "Use `donors` for donor-based imputers or choose a learner-backed imputer.")
  }

  fitted <- switch(object$method,
    mean = .fit_constant_imputer(object, mean(.target_to_numeric(y), na.rm = TRUE), target),
    median = .fit_constant_imputer(object, stats::median(.target_to_numeric(y), na.rm = TRUE), target),
    mode = .fit_constant_imputer(object, .mode_value(y), target),
    naive = .fit_constant_imputer(object, .simple_fill_value(target), target),
    norm = .fit_linear_imputer(object, x, y, target, variable, donors),
    pmm = .fit_linear_imputer(object, x, y, target, variable, donors),
    spmm = .fit_linear_imputer(object, x, y, target, variable, donors),
    logreg = .fit_logreg_imputer(object, x, y, target, variable),
    polyreg = .fit_polyreg_imputer(object, x, y, target, variable),
    rf = do.call(.fit_rf_imputer, c(list(object, x, y, target, variable), fit_args)),
    ranger = do.call(.fit_ranger_imputer, c(list(object, x, y, target, variable), fit_args)),
    cart = do.call(.fit_cart_imputer, c(list(object, x, y, target, variable), fit_args)),
    rpart = do.call(.fit_rpart_imputer, c(list(object, x, y, target, variable), fit_args)),
    nbayes = do.call(.fit_naive_bayes_imputer, c(list(object, x, y, target, variable), fit_args)),
    svm = do.call(.fit_svm_imputer, c(list(object, x, y, target, variable), fit_args)),
    bart = do.call(.fit_bart_imputer, c(list(object, x, y, target, variable), fit_args)),
    glmnet = do.call(.fit_glmnet_imputer, c(list(object, x, y, target, variable), fit_args)),
    fastgbm = do.call(.fit_fastgbm_imputer, c(list(object, x, y, target, variable), fit_args)),
    xgboost = do.call(.fit_xgboost_imputer, c(list(object, x, y, target, variable), fit_args)),
    knn = .fit_donor_imputer(object, x, y, target, variable, donors, method = "knn"),
    hotdeck = .fit_donor_imputer(object, x, y, target, variable, donors, method = "hotdeck"),
    famd = do.call(.fit_famd_imputer, c(list(object, x, y, target, variable, donors), fit_args)),
    superlearner = do.call(.fit_superlearner_imputer, c(list(object, x, y, target, variable, donors), fit_args)),
    sl = do.call(.fit_superlearner_imputer, c(list(object, x, y, target, variable, donors), fit_args)),
    densemlp = do.call(.fit_densemlp_imputer, c(list(object, x, y, target, variable), fit_args))
  )
  # factor levels of the fitting predictors, so that new rows are coded alike
  fitted$xlevels <- fitted$xlevels %||% .factor_levels(x)
  fitted
}

#' @export
predict.mimar_imputer_fit <- function(object, newdata, ...) {
  pred <- .predict_raw(object, newdata)
  if (is.null(object$match)) return(pred)
  .match_donors(as.numeric(pred), object$match$yhat, object$match$y, object$donors %||% 5L)
}

.predict_raw <- function(object, newdata) {
  if (identical(object$imputer$implementation, "custom")) return(.predict_custom(object, newdata))
  method <- object$imputer$method
  if (!is.null(object$value)) return(rep(object$value, nrow(newdata)))
  if (.is_donor_fit(object)) return(.donor_values(object$y, vapply(.donor_pools(object, newdata), .pick1, integer(1))))
  if (!identical(object$task, "numeric")) return(.draw_class(.class_prob(object, newdata)))
  switch(method,
    norm = .predict_linear_imputer(object, newdata, stochastic = TRUE),
    pmm = .predict_pmm_imputer(object, newdata),
    spmm = .predict_pmm_imputer(object, newdata),
    nbayes = .predict_nbayes_numeric(object, newdata),
    bart = .predict_bart_imputer(object, newdata),
    superlearner = , sl = .point_pred(object, newdata),
    .predict_mean(object, newdata)
  )
}

# Donor imputers draw one observed row from a pool per incomplete row; cart
# does so only for a numeric target (a categorical one draws from leaf proportions).
.is_donor_fit <- function(object) {
  object$imputer$method %in% c("knn", "hotdeck", "famd", "rf") ||
    (object$imputer$method == "cart" && identical(object$task, "numeric"))
}

.pick1 <- function(p) p[sample.int(length(p), 1)]

# One class per row drawn from a matrix of class probabilities (columns = levels).
.draw_class <- function(p) {
  p[!is.finite(p) | p < 0] <- 0
  p[rowSums(p) <= 0, ] <- 1
  cum <- (p / rowSums(p)) %*% (row(diag(ncol(p))) <= col(diag(ncol(p))))
  colnames(p)[1 + rowSums(cum[, -ncol(p), drop = FALSE] < stats::runif(nrow(p)))]
}

.target_levels <- function(target) {
  if (is.factor(target)) levels(target) else sort(unique(as.character(target[!is.na(target)])))
}

# Columns of a class probability matrix put in the order of `lev`; absent levels get 0.
.align_prob <- function(p, lev) {
  p <- matrix(p, ncol = NCOL(p), dimnames = list(NULL, colnames(p)))
  out <- matrix(0, nrow(p), length(lev), dimnames = list(NULL, lev))
  common <- intersect(colnames(p), lev)
  out[, common] <- p[, common, drop = FALSE]
  out
}

# Conditional mean of a numeric target (no draw): the quantity matched by
# predictive mean matching and combined by the Super Learner.
.predict_mean <- function(object, newdata) {
  if (!is.null(object$value)) return(rep(as.numeric(object$value), nrow(newdata)))
  if (.is_donor_fit(object)) return(vapply(.donor_pools(object, newdata), function(p) mean(object$y[p]), numeric(1)))
  xnew <- .align_xlevels(object, newdata)
  as.numeric(switch(object$imputer$method,
    norm = , pmm = , spmm = suppressWarnings(stats::predict(object$fit, newdata = .align_xlevels(object$fit, newdata))),
    ranger = stats::predict(object$fit, data = xnew)$predictions,
    rpart = stats::predict(object$fit, newdata = xnew),
    svm = suppressWarnings(stats::predict(object$fit, newdata = .align_xlevels(object$fit, newdata))),
    nbayes = .class_prob(object, newdata) %*% object$bin_mean,
    bart = .capture(colMeans(stats::predict(object$fit, newdata = .model_matrix_align(object, newdata)))),
    glmnet = stats::predict(object$fit, newx = .model_matrix_align(object, newdata), s = "lambda.min"),
    fastgbm = stats::predict(object$fit, xnew),
    xgboost = stats::predict(object$fit, newdata = xgboost::xgb.DMatrix(.model_matrix_align(object, newdata))),
    densemlp = stats::predict(object$fit, xnew, type = "response"),
    superlearner = , sl = .point_pred(object, newdata)))
}

# Point prediction: conditional mean (numeric) or class probabilities at the
# fitted parameters (categorical), as used by the Super Learner.
.point_pred <- function(object, newdata, lev = NULL) {
  if (identical(.target_task(object$target), "numeric")) {
    if (object$imputer$method %in% c("superlearner", "sl")) {
      return(drop(vapply(object$fits, .predict_mean, numeric(nrow(newdata)), newdata = newdata) %*% object$weights))
    }
    return(.predict_mean(object, newdata))
  }
  .align_prob(.class_prob(object, newdata, point = TRUE), lev %||% .target_levels(object$target))
}

.capture <- function(expr) {
  utils::capture.output(out <- expr)
  out
}

# Class probabilities for a categorical target; `point = TRUE` uses the fitted
# parameters instead of the parameter draw (logreg, polyreg, bart).
.class_prob <- function(object, newdata, point = FALSE) {
  lev <- if (identical(object$task, "numeric")) object$levels else .target_levels(object$target)
  if (!is.null(object$value)) return(.align_prob(matrix(1, nrow(newdata), 1, dimnames = list(NULL, as.character(object$value))), lev))
  if (.is_donor_fit(object)) {
    pools <- .donor_pools(object, newdata)
    tab <- vapply(pools, function(p) tabulate(match(as.character(object$y[p]), lev), length(lev)) / length(p),
                  numeric(length(lev)))
    return(matrix(tab, ncol = length(lev), byrow = TRUE, dimnames = list(NULL, lev)))
  }
  xnew <- .align_xlevels(object, newdata)
  two <- function(q) unname(cbind(1 - q, q))
  p <- switch(object$imputer$method,
    logreg = two(suppressWarnings(stats::predict(if (point) object$fit else object$fit_draw,
                                                 newdata = .align_xlevels(object$fit, newdata), type = "response"))),
    polyreg = vapply(if (point) object$fits else object$fits_draw, function(mod) {
      suppressWarnings(stats::predict(mod, newdata = .align_xlevels(object$fits[[1]], newdata), type = "response"))
    }, numeric(nrow(newdata))),
    ranger = stats::predict(object$fit, data = xnew)$predictions,
    cart = , rpart = stats::predict(object$fit, newdata = xnew, type = "prob"),
    nbayes = stats::predict(object$fit, newdata = xnew, type = "prob"),
    svm = attr(stats::predict(object$fit, newdata = .align_xlevels(object$fit, newdata), probability = TRUE),
               "probabilities"),
    bart = .bart_prob(object, newdata, point),
    glmnet = .glmnet_prob(object, newdata),
    fastgbm = if (object$task == "binary") two(as.numeric(stats::predict(object$fit, xnew, type = "response")))
              else stats::predict(object$fit, xnew, type = "prob"),
    xgboost = {
      q <- stats::predict(object$fit, newdata = xgboost::xgb.DMatrix(.model_matrix_align(object, newdata)))
      if (object$task == "binary") two(as.numeric(q)) else matrix(q, nrow(newdata))
    },
    densemlp = stats::predict(object$fit, xnew, type = "prob"),
    superlearner = , sl = Reduce(`+`, Map(function(f, w) w * .point_pred(f, newdata, lev), object$fits, object$weights))
  )
  p <- matrix(p, nrow(newdata), dimnames = list(NULL, colnames(p)))
  if (is.null(colnames(p))) colnames(p) <- object$levels
  .align_prob(p, lev)
}

.validate_imputer_support <- function(object, target, variable) {
  task <- .target_task(target)
  ok <- switch(task,
               numeric = object$supports_numeric,
               binary = object$supports_binary,
               multiclass = object$supports_multiclass)
  if (!isTRUE(ok)) {
    .mimar_stop("Imputer '", object$method, "' does not support ", task,
                " target variable '", variable, "'.")
  }
  invisible(TRUE)
}

.target_task <- function(x) {
  if (is.numeric(x) || is.integer(x) || inherits(x, "Date")) return("numeric")
  if (is.logical(x)) return("binary")
  nlev <- length(unique(x[!is.na(x)]))
  if (nlev <= 2) "binary" else "multiclass"
}

# A learner that fails to fit imputes the median or mode, and says so.
.fallback <- function(object, target, variable, err) {
  .stepwarning(paste0("Imputer '", object$method, "' failed for variable '", variable, "' (",
                      if (inherits(err, "try-error")) conditionMessage(attr(err, "condition")) else err,
                      "); imputing the ", if (.target_task(target) == "numeric") "median" else "mode", " instead"))
  .fit_constant_imputer(object, .simple_fill_value(target), target)
}

# A warning raised inside one fit of impute(); impute() collects them and warns once per
# message (fits affected, rows), since one warning per fit repeats m * maxit times.
.stepwarning <- function(msg, n = NA_integer_) {
  warning(structure(class = c("mimar_stepwarning", "warning", "condition"),
                    list(message = paste0(msg, if (!is.na(n)) paste0(" (", n, " row(s))"), "."), call = NULL,
                         msg = msg, n = n)))
}

.fit_constant_imputer <- function(object, value, target) {
  structure(list(imputer = object, value = value, target = target),
            class = c("mimar_imputer_fit", "list"))
}

.fit_linear_imputer <- function(object, x, y, target, variable, donors) {
  dat <- data.frame(.mimar_y = .target_to_numeric(y), .fit_predictors(x), check.names = FALSE)
  fitted <- try(suppressWarnings(stats::lm(.mimar_y ~ ., data = dat)), silent = TRUE)
  if (inherits(fitted, "try-error")) .mimar_stop("Could not fit imputer '", object$method, "' for variable '", variable, "'.")
  draw <- .draw_linear_posterior(fitted)
  structure(list(imputer = object, fit = fitted, y = y, fitted = stats::fitted(fitted),
                 fit_draw = draw$fit, sigma_draw = draw$sigma,
                 resid_sd = draw$sigma, target = target, donors = donors, task = "numeric"),
            class = c("mimar_imputer_fit", "list"))
}

# Draw (beta, sigma) from their posterior under a flat prior, as in
# mice::.norm.draw(): sigma^2 = RSS / chi2_{n - p} and
# beta ~ N(beta_hat, sigma^2 (X'X)^{-1}). Aliased coefficients stay NA.
.draw_linear_posterior <- function(fitted) {
  rss <- sum(stats::residuals(fitted)^2)
  qr_fit <- fitted$qr
  rank <- qr_fit$rank
  df <- max(length(stats::residuals(fitted)) - rank, 1)
  sigma <- sqrt(rss / stats::rchisq(1, df))
  if (!is.finite(sigma)) sigma <- 0
  beta <- stats::coef(fitted)
  if (rank > 0) {
    keep <- qr_fit$pivot[seq_len(rank)]
    r_mat <- qr.R(qr_fit)[seq_len(rank), seq_len(rank), drop = FALSE]
    beta[keep] <- beta[keep] + sigma * backsolve(r_mat, stats::rnorm(rank))
  }
  fit_draw <- fitted
  fit_draw$coefficients <- beta
  list(fit = fit_draw, sigma = sigma)
}

.fit_logreg_imputer <- function(object, x, y, target, variable) {
  y_fac <- factor(y)
  if (nlevels(y_fac) < 2) return(.fit_constant_imputer(object, .mode_value(target), target))
  if (nlevels(y_fac) != 2) .mimar_stop("Imputer 'logreg' requires binary target variable '", variable, "'.")
  dat <- .augment(y_fac, .fit_predictors(x))
  w <- attr(dat, "w")
  fitted <- try(suppressWarnings(stats::glm(.mimar_y ~ ., data = dat, family = stats::binomial(), weights = w)),
                silent = TRUE)
  if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
  structure(list(imputer = object, fit = fitted, fit_draw = .draw_glm(fitted), levels = levels(y_fac), y = y,
                 target = target, task = "binary"),
            class = c("mimar_imputer_fit", "list"))
}

.fit_polyreg_imputer <- function(object, x, y, target, variable) {
  y_fac <- factor(y)
  if (nlevels(y_fac) < 2) return(.fit_constant_imputer(object, .mode_value(target), target))
  if (nlevels(factor(target)) < 3) .mimar_stop("Imputer 'polyreg' requires a multiclass target variable '", variable, "'.")
  dat <- .augment(y_fac, .fit_predictors(x)); w <- attr(dat, "w")
  fits <- lapply(levels(y_fac), function(lvl) {
    dat_lvl <- dat
    dat_lvl$.mimar_y <- as.integer(dat$.mimar_y == lvl)
    try(suppressWarnings(stats::glm(.mimar_y ~ ., data = dat_lvl, family = stats::binomial(), weights = w)),
        silent = TRUE)
  })
  bad <- Find(function(f) inherits(f, "try-error"), fits)
  if (!is.null(bad)) return(.fallback(object, target, variable, bad))
  structure(list(imputer = object, fits = fits, fits_draw = lapply(fits, .draw_glm), levels = levels(y_fac),
                 y = y, target = target, task = "multiclass"),
            class = c("mimar_imputer_fit", "list"))
}

# Pseudo-observations against (quasi-)separation, as mice's augment() (White, Daniel and
# Royston 2010; van Buuren 2018, sec 3.6.2): every class gets rows at mean -/+ sd/2 of each
# numeric predictor (within its range) and at each level of each factor, the other predictors
# at their mean or mode, with total weight p + 1 (p = model columns). Without them a class
# absent from a cell has SEs in the hundreds and the parameter draw imputes it at random.
.augment <- function(y, x) {
  dat <- data.frame(.mimar_y = y, x, check.names = FALSE)
  if (!ncol(x)) return(structure(dat, w = rep(1, nrow(dat))))
  x <- droplevels(x)
  ctr <- lapply(x, function(v) if (is.factor(v)) v[match(as.character(.mode_value(v)), v)] else mean(v))
  vals <- lapply(x, function(v) {
    if (is.factor(v)) return(v[match(levels(v), v)])
    pmin(pmax(mean(v) + c(-0.5, 0.5) * stats::sd(v), min(v)), max(v))
  })
  pseudo <- do.call(rbind, lapply(names(x), function(j) {
    d <- as.data.frame(lapply(ctr, rep, length(vals[[j]])), check.names = FALSE)
    d[[j]] <- vals[[j]]
    d
  }))
  p <- sum(vapply(x, function(v) if (is.factor(v)) nlevels(v) - 1 else 1, numeric(1)))
  k <- nlevels(y)
  aug <- data.frame(.mimar_y = factor(rep(levels(y), each = nrow(pseudo)), levels(y)),
                    pseudo[rep(seq_len(nrow(pseudo)), k), , drop = FALSE], check.names = FALSE)
  structure(rbind(dat, aug), w = rep(c(1, (p + 1) / nrow(aug)), c(nrow(dat), nrow(aug))))
}

# Coefficients drawn from their approximate posterior N(beta_hat, V), as in
# mice.impute.logreg(), so that fitimputer() + predict() is a proper draw.
.draw_glm <- function(fit) {
  b <- stats::coef(fit); ok <- !is.na(b)
  r <- try(chol(stats::vcov(fit)[ok, ok, drop = FALSE]), silent = TRUE)
  if (!inherits(r, "try-error")) b[ok] <- b[ok] + drop(crossprod(r, stats::rnorm(sum(ok))))
  fit$coefficients <- b
  fit
}

.predict_linear_imputer <- function(object, newdata, stochastic) {
  mod <- if (stochastic) object$fit_draw %||% object$fit else object$fit
  pred <- suppressWarnings(stats::predict(mod, newdata = .align_xlevels(object$fit, newdata)))
  if (stochastic) pred <- pred + stats::rnorm(length(pred), sd = object$sigma_draw %||% object$resid_sd)
  pred
}

# Type-1 matching (mice): observed rows use beta_hat, missing rows use the
# posterior draw; one donor is sampled from the `donors` nearest, ties at random.
.predict_pmm_imputer <- function(object, newdata) {
  mod <- object$fit_draw %||% object$fit
  pred_mis <- suppressWarnings(stats::predict(mod, newdata = .align_xlevels(object$fit, newdata)))
  k <- min(object$donors, length(object$fitted))
  idx <- vapply(pred_mis, function(pm) {
    d <- abs(object$fitted - pm)
    take <- order(d, stats::runif(length(d)))[seq_len(k)]
    take[sample.int(k, 1)]
  }, integer(1))
  object$y[idx]
}

.fit_ranger_imputer <- function(object, x, y, target, variable, num.trees = 100, num.threads = 1, ...) {
  .require_backend("ranger", object$method)
  dat <- data.frame(.mimar_y = .model_target(y), .model_predictors(x), check.names = FALSE)
  task <- .target_task(target)
  fitted <- try(suppressWarnings(ranger::ranger(.mimar_y ~ ., data = dat, num.trees = num.trees,
                                                probability = task != "numeric", num.threads = num.threads, ...)),
                silent = TRUE)
  if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
  structure(list(imputer = object, fit = fitted, target = target, task = task, y = y),
            class = c("mimar_imputer_fit", "list"))
}

# Imputation-oriented tree defaults, as cart (and mice): the prediction
# defaults (cp = 0.01, minsplit = 20) give coarse trees that flatten relations.
.fit_rpart_imputer <- function(object, x, y, target, variable, cp = 1e-4, minbucket = 5, ...) {
  .require_backend("rpart", object$method)
  dat <- data.frame(.mimar_y = .model_target(y), .model_predictors(x), check.names = FALSE)
  method <- if (.target_task(target) == "numeric") "anova" else "class"
  fitted <- try(rpart::rpart(.mimar_y ~ ., data = dat, method = method,
                             control = rpart::rpart.control(cp = cp, minbucket = minbucket, ...)), silent = TRUE)
  if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
  structure(list(imputer = object, fit = fitted, target = target, task = .target_task(target)),
            class = c("mimar_imputer_fit", "list"))
}

.fit_naive_bayes_imputer <- function(object, x, y, target, variable, ...) {
  .require_backend("naivebayes", object$method)
  task <- .target_task(target)
  if (task == "numeric") {
    breaks <- unique(stats::quantile(as.numeric(y), probs = seq(0, 1, length.out = min(6, length(unique(y)) + 1)),
                                     na.rm = TRUE, names = FALSE))
    if (length(breaks) < 3) return(.fit_constant_imputer(object, .simple_fill_value(target), target))
    y_bin <- droplevels(cut(as.numeric(y), breaks = breaks, include.lowest = TRUE, ordered_result = TRUE))
    dat <- data.frame(.mimar_y = y_bin, .model_predictors(x), check.names = FALSE)
    fitted <- try(suppressWarnings(naivebayes::naive_bayes(.mimar_y ~ ., data = dat, ...)), silent = TRUE)
    if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
    return(structure(list(imputer = object, fit = fitted, target = target, task = task,
                          y = y, y_bin = y_bin, levels = levels(y_bin), xlevels = .factor_levels(x),
                          bin_mean = as.numeric(tapply(as.numeric(y), y_bin, mean))),
                     class = c("mimar_imputer_fit", "list")))
  }
  dat <- data.frame(.mimar_y = factor(y), .model_predictors(x), check.names = FALSE)
  fitted <- try(suppressWarnings(naivebayes::naive_bayes(.mimar_y ~ ., data = dat, ...)), silent = TRUE)
  if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
  structure(list(imputer = object, fit = fitted, target = target, task = task, levels = levels(factor(y)),
                 xlevels = .factor_levels(x)),
            class = c("mimar_imputer_fit", "list"))
}

.factor_levels <- function(x) Filter(Negate(is.null), .predictor_levels(x))

# Numeric nbayes: a quantile bin is drawn from its predicted probabilities,
# then an observed value is drawn within the bin.
.predict_nbayes_numeric <- function(object, newdata) {
  bins <- .draw_class(.class_prob(object, newdata))
  .donor_values(object$y, vapply(bins, function(b) .pick1(which(as.character(object$y_bin) == b)), integer(1)))
}

.fit_svm_imputer <- function(object, x, y, target, variable, ...) {
  .require_backend("e1071", object$method)
  dat <- data.frame(.mimar_y = .model_target(y), .model_predictors(x), check.names = FALSE)
  fitted <- try(e1071::svm(.mimar_y ~ ., data = dat, probability = .target_task(target) != "numeric", ...), silent = TRUE)
  if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
  structure(list(imputer = object, fit = fitted, target = target, task = .target_task(target)),
            class = c("mimar_imputer_fit", "list"))
}

.fit_bart_imputer <- function(object, x, y, target, variable, rm.const = FALSE, ...) {
  .require_backend("BART", object$method)
  task <- .target_task(target)
  x_mat <- .model_matrix(x)
  if (task == "numeric") {
    fitted <- try({
      utils::capture.output(
        out <- BART::wbart(x.train = x_mat, y.train = as.numeric(y),
                           printevery = 100000L, rm.const = rm.const, ...)
      )
      out
    }, silent = TRUE)
    if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
    return(structure(list(imputer = object, fit = fitted, target = target, task = task,
                          x_cols = colnames(x_mat)),
                     class = c("mimar_imputer_fit", "list")))
  }
  levels <- levels(factor(y))
  if (length(levels) < 2) return(.fit_constant_imputer(object, .mode_value(target), target))
  fits <- lapply(if (length(levels) == 2) levels[2] else levels, function(lvl) {
    y_bin <- as.integer(as.character(y) == lvl)
    fit <- try({
      utils::capture.output(
        out <- BART::pbart(x.train = x_mat, y.train = y_bin, printevery = 1000L,
                           rm.const = rm.const, ...)
      )
      out
    }, silent = TRUE)
    fit
  })
  bad <- Find(function(f) inherits(f, "try-error"), fits)
  if (!is.null(bad)) return(.fallback(object, target, variable, bad))
  structure(list(imputer = object, fit = fits, target = target, task = task, levels = levels,
                 x_cols = colnames(x_mat)),
            class = c("mimar_imputer_fit", "list"))
}

# Lighter cross-validation than cv.glmnet's defaults (10 folds, 100 lambdas),
# which is slow on wide data refitted at every step and bootstrap.
.fit_glmnet_imputer <- function(object, x, y, target, variable, nfolds = 5, nlambda = 50, ...) {
  .require_backend("glmnet", object$method)
  task <- .target_task(target)
  fam <- if (task == "numeric") "gaussian" else if (task == "binary") "binomial" else "multinomial"
  x_mat <- .model_matrix(x)
  if (task == "numeric") {
    fitted <- try(suppressWarnings(glmnet::cv.glmnet(x = x_mat, y = as.numeric(y), family = fam, nfolds = nfolds,
                                                        nlambda = nlambda, ...)), silent = TRUE)
    if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
    return(structure(list(imputer = object, fit = fitted, target = target, task = task, x_cols = colnames(x_mat)),
                     class = c("mimar_imputer_fit", "list")))
  }
  # glmnet refuses a class with fewer than 2 cases in a training fold: classes with fewer
  # than 3 cases are drawn with their share in the fitting rows, the others are modelled
  # with folds stratified by class (each training fold then keeps >= 2 cases of each).
  y <- factor(y); tab <- table(y)
  rare <- names(tab)[tab < 3]
  if (length(rare)) {
    .stepwarning(paste0("glmnet: class(es) ", paste0("'", rare, "'", collapse = ", "), " of variable '", variable,
                        "' with fewer than 3 cases drawn with their observed share"))
  }
  ym <- droplevels(y[!y %in% rare])
  fitted <- NULL
  if (nlevels(ym) >= 2) {
    keep <- !y %in% rare
    dots <- list(...)
    folds <- if (is.null(dots$foldid)) list(foldid = .strata_folds(ym, nfolds))
    fitted <- try(suppressWarnings(do.call(glmnet::cv.glmnet, c(list(x = x_mat[keep, , drop = FALSE], y = ym,
      family = if (nlevels(ym) == 2) "binomial" else "multinomial", nlambda = nlambda), folds, dots))), silent = TRUE)
    if (inherits(fitted, "try-error")) {
      m <- if (nlevels(y) == 2) "logreg" else "polyreg"
      .stepwarning(paste0("Imputer 'glmnet' failed for variable '", variable, "' (",
                          conditionMessage(attr(fitted, "condition")), "); using '", m, "' instead"))
      return(fitimputer(m, x, y, target = target, variable = variable))
    }
  }
  structure(list(imputer = object, fit = fitted, target = target, task = task, levels = levels(ym),
                 rare = c(prop.table(tab))[rare], x_cols = colnames(x_mat)),
            class = c("mimar_imputer_fit", "list"))
}

.strata_folds <- function(y, k) {
  f <- integer(length(y))
  for (i in split(seq_along(y), y)) f[i] <- sample(rep_len(sample.int(k), length(i)))
  f
}

# Modelled classes from the fit, rare classes at their share in the fitting rows.
.glmnet_prob <- function(object, newdata) {
  lev <- object$levels; n <- nrow(newdata)
  q <- if (length(lev) < 2) matrix(1, n, length(lev)) else {
    q <- stats::predict(object$fit, newx = .model_matrix_align(object, newdata), s = "lambda.min", type = "response")
    if (length(lev) == 2) cbind(1 - as.numeric(q), as.numeric(q)) else matrix(q, n)
  }
  r <- object$rare
  q <- cbind(q * (1 - sum(r)), matrix(r, n, length(r), byrow = TRUE))
  colnames(q) <- c(lev, names(r))
  q
}

# Smoother boosting defaults than the prediction defaults: shallow trees and a
# small learning rate attenuated less in the ch 12 pilot.
.fit_fastgbm_imputer <- function(object, x, y, target, variable, ntrees = 100,
                                 learning_rate = 0.05, max_depth = 2, verbose = FALSE, threads = 1L,
                                 seed = sample.int(.Machine$integer.max, 1), ...) {
  .require_backend("fastgbm", object$method)
  task <- .target_task(target)
  y_fit <- if (task == "numeric") .target_to_numeric(y) else factor(y)
  fitted <- try(suppressWarnings(fastgbm::fastgbm(x = .model_predictors(x), y = y_fit,
                                                  ntrees = ntrees, learning_rate = learning_rate,
                                                  max_depth = max_depth, verbose = verbose, threads = threads,
                                                  seed = seed, ...)),
                silent = TRUE)
  if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
  structure(list(imputer = object, fit = fitted, target = target, task = task,
                 levels = if (task == "numeric") NULL else levels(factor(y))),
            class = c("mimar_imputer_fit", "list"))
}

# Booster parameters (given in `params` or by name) are merged into `params`;
# only arguments of xgb.train() itself are passed to it.
.fit_xgboost_imputer <- function(object, x, y, target, variable, nrounds = 100, verbose = 0,
                                 params = list(), ...) {
  .require_backend("xgboost", object$method)
  task <- .target_task(target)
  x_mat <- .model_matrix(x)
  if (task == "numeric") {
    label <- as.numeric(y); objective <- "reg:squarederror"; num_class <- NULL
  } else {
    yf <- factor(y); label <- as.integer(yf) - 1
    objective <- if (nlevels(yf) == 2) "binary:logistic" else "multi:softprob"
    num_class <- nlevels(yf)
  }
  dots <- list(...); train <- names(dots) %in% names(formals(xgboost::xgb.train))
  params <- utils::modifyList(c(list(objective = objective, eta = 0.05, max_depth = 2, nthread = 1),
                                if (!is.null(num_class) && num_class > 2) list(num_class = num_class)),
                              c(params, dots[!train]))
  dtrain <- xgboost::xgb.DMatrix(data = x_mat, label = label)
  fitted <- try(do.call(xgboost::xgb.train, c(list(params = params, data = dtrain, nrounds = nrounds,
                                                   verbose = verbose), dots[train])), silent = TRUE)
  if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
  structure(list(imputer = object, fit = fitted, target = target, task = task,
                 levels = if (task == "numeric") NULL else levels(factor(y)),
                 x_cols = colnames(x_mat)),
            class = c("mimar_imputer_fit", "list"))
}

# densemlp() calls set.seed(seed) (default 1): every fit would reuse one seed and
# reset the caller's stream. The seed is drawn from the stream, which is then restored.
.keep_stream <- function(f) {
  seed <- sample.int(.Machine$integer.max, 1)
  old <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", old, envir = globalenv()))
  f(seed)
}

.fit_densemlp_imputer <- function(object, x, y, target, variable, epochs = 50,
                                  hidden_units = c(32, 16), verbose = FALSE, ...) {
  .require_backend("densemlp", object$method)
  task <- .target_task(target)
  y_fit <- if (task == "numeric") .target_to_numeric(y) else factor(y)
  fitted <- try(.keep_stream(function(seed) {
    densemlp::densemlp(x = .model_predictors(x), y = y_fit,
                       task = switch(task, numeric = "regression", binary = "binary", multiclass = "multiclass"),
                       epochs = epochs, hidden_units = hidden_units, verbose = verbose, seed = seed, ...)
  }), silent = TRUE)
  if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
  structure(list(imputer = object, fit = fitted, target = target, task = task),
            class = c("mimar_imputer_fit", "list"))
}

.fit_donor_imputer <- function(object, x, y, target, variable, donors, method = "knn") {
  xd <- .model_predictors(x)
  num <- names(xd)[!vapply(xd, is.factor, logical(1))]
  scale <- lapply(xd[num], function(v) c(mean(v), if (is.finite(s <- stats::sd(v)) && s > 0) s else 1))
  structure(list(imputer = object, x_df = xd, y = y, target = target, scale = scale,
                 task = .target_task(target), donors = donors, method = method,
                 xlevels = .factor_levels(x)),
            class = c("mimar_imputer_fit", "list"))
}

# Donors are the nearest observed rows in the space of the first `ncp` FAMD
# components: standardized numeric columns and indicator columns divided by
# sqrt(level proportion), centred, then rotated by their principal axes.
.fit_famd_imputer <- function(object, x, y, target, variable, donors, ncp = 5, ...) {
  x <- .model_predictors(x)
  if (anyNA(x)) {
    .require_backend("missMDA", object$method)
    x <- .model_predictors(missMDA::imputeFAMD(x, ncp = min(ncp, max(1, ncol(x))))$completeObs)
  }
  basis <- .famd_basis(x)
  z <- .famd_matrix(x, basis)
  pc <- stats::prcomp(z, center = FALSE, rank. = min(ncp, dim(z)))
  structure(list(imputer = object, basis = basis, rotation = pc$rotation, scores = pc$x, y = y, target = target,
                 task = .target_task(target), donors = donors, method = "famd"),
            class = c("mimar_imputer_fit", "list"))
}

.famd_basis <- function(x) {
  lapply(x, function(v) {
    if (is.factor(v)) {
      p <- prop.table(table(factor(v, levels = levels(v))))
      list(levels = names(p), p = as.numeric(p))
    } else {
      v <- as.numeric(v); s <- stats::sd(v)
      list(mean = mean(v), sd = if (is.finite(s) && s > 0) s else 1)
    }
  })
}

.famd_matrix <- function(x, basis) {
  x <- .model_predictors(x)
  cols <- lapply(names(basis), function(nm) {
    b <- basis[[nm]]
    if (is.null(b$levels)) return(matrix((as.numeric(x[[nm]]) - b$mean) / b$sd))
    ind <- vapply(b$levels, function(l) as.numeric(as.character(x[[nm]]) == l), numeric(nrow(x)))
    ind <- matrix(ind, nrow = nrow(x))
    keep <- b$p > 0
    sweep(sweep(ind[, keep, drop = FALSE], 2, b$p[keep]), 2, sqrt(b$p[keep]), "/")
  })
  z <- do.call(cbind, cols)
  z[is.na(z)] <- 0
  z
}

# Super Learner: each candidate is cross-validated on its point predictions
# (conditional means, or class probabilities), never on its random draws, and
# the out-of-fold predictions are stacked by non-negative least squares.
# Folds are assigned by `id`, so copies of a bootstrap row share a fold.
.fit_superlearner_imputer <- function(object, x, y, target, variable, donors,
                                      library = c("pmm", "knn", "rpart"), folds = 5,
                                      metalearner = c("nnls", "inverse_loss", "best", "equal"),
                                      id = NULL, ...) {
  metalearner <- match.arg(metalearner)
  lib <- setdiff(unique(as.character(library)), c("superlearner", "sl", "missknn"))
  if (!length(lib)) .mimar_stop("`library` must contain at least one non-superlearner imputer.")
  methods <- unique(vapply(lib, .compatible_imputer_method, character(1), x = target))
  num <- .target_task(target) == "numeric"
  lev <- if (!num) .target_levels(target)
  id <- id %||% seq_along(y); u <- unique(id)
  fold <- sample(rep_len(seq_len(min(max(2L, as.integer(folds)), length(u))), length(u)))[match(id, u)]
  truth <- if (num) .target_to_numeric(y) else outer(as.character(y), lev, "==") * 1
  oof <- lapply(methods, function(mt) {
    out <- truth; out[] <- NA_real_
    for (k in unique(fold)) {
      tr <- fold != k
      f <- try(fitimputer(mt, x = x[tr, , drop = FALSE], y = y[tr], target = target, variable = variable,
                          donors = donors), silent = TRUE)
      p <- if (!inherits(f, "try-error")) try(.point_pred(f, x[!tr, , drop = FALSE], lev), silent = TRUE)
      if (is.null(p) || inherits(p, "try-error")) next
      if (num) out[!tr] <- p else out[!tr, ] <- p
    }
    as.numeric(out)
  })
  z <- do.call(cbind, oof); t <- as.numeric(truth)
  fin <- which(colSums(!is.na(z)) > 0)
  if (!length(fin)) return(.fallback(object, target, variable, "no library imputer could be cross-validated"))
  ok <- stats::complete.cases(z[, fin])
  # loss per row: squared error, or Brier score summed over classes
  losses <- rep(Inf, length(methods))
  losses[fin] <- colSums((z[ok, fin, drop = FALSE] - t[ok])^2) / sum(ok) * if (num) 1 else length(lev)
  weights <- if (metalearner == "nnls") .nnls(z[ok, fin, drop = FALSE], t[ok], length(methods), fin) else
    .superlearner_weights(losses, metalearner)
  use <- which(weights > 0)
  fits <- lapply(methods[use], function(mt) {
    fitimputer(mt, x = x, y = y, target = target, variable = variable, donors = donors)
  })
  structure(list(imputer = object, fits = fits, methods = methods[use], weights = weights[use] / sum(weights[use]),
                 losses = stats::setNames(losses, methods), all_weights = stats::setNames(weights, methods),
                 target = target, task = .target_task(target), metalearner = metalearner, library = lib),
            class = c("mimar_imputer_fit", "list"))
}

# Non-negative least squares by enumeration of active sets (the library is
# small), weights normalised to sum to one, as SuperLearner's method.NNLS.
.nnls <- function(z, t, J = ncol(z), cols = seq_len(ncol(z))) {
  out <- numeric(J); best <- Inf
  for (s in seq_len(2^ncol(z) - 1)) {
    k <- which(bitwAnd(s, 2^(seq_len(ncol(z)) - 1)) > 0)
    b <- qr.coef(qr(z[, k, drop = FALSE]), t)
    if (anyNA(b) || any(b < 0)) next
    r <- sum((t - z[, k, drop = FALSE] %*% b)^2)
    if (r < best) { best <- r; out[] <- 0; out[cols[k]] <- b }
  }
  if (sum(out) > 0) out / sum(out) else replace(out, cols, 1 / length(cols))
}

.superlearner_weights <- function(losses, metalearner) {
  if (metalearner == "equal" || !any(is.finite(losses))) return(rep(1 / length(losses), length(losses)))
  if (metalearner == "best") return(as.numeric(seq_along(losses) == which.min(losses)))
  inv <- 1 / pmax(losses, .Machine$double.eps)
  inv / sum(inv)
}

.predict_bart_imputer <- function(object, newdata) {
  # one posterior predictive draw: a random posterior iteration plus its residual noise
  pred <- .capture(stats::predict(object$fit, newdata = .model_matrix_align(object, newdata)))
  d <- sample.int(nrow(pred), 1)
  sigma <- utils::tail(object$fit$sigma, nrow(pred))[d]
  as.numeric(pred[d, ]) + stats::rnorm(ncol(pred), sd = sigma)
}

# Class probabilities from the pbart fits: the posterior mean (point) or one
# random posterior iteration (draw); one-vs-rest fits are renormalised.
.bart_prob <- function(object, newdata, point) {
  x_mat <- .model_matrix_align(object, newdata)
  pr <- lapply(object$fit, function(f) .capture(stats::predict(f, x_mat)))
  d <- sample.int(nrow(pr[[1]]$prob.test), 1)
  q <- vapply(pr, function(o) if (point) o$prob.test.mean else o$prob.test[d, ], numeric(nrow(newdata)))
  q <- matrix(q, nrow(newdata))
  if (ncol(q) == 1) cbind(1 - q, q) else q
}

# Donor pools (indices of observed rows), one per row of `newdata`.
.donor_pools <- function(object, newdata) {
  switch(object$imputer$method,
    knn = {
      mats <- .paired_model_matrices(.standardise(object, object$x_df),
                                     .standardise(object, .align_xlevels(object, newdata)))
      .nearest_pools(mats$observed, mats$new, object$donors)
    },
    famd = .nearest_pools(object$scores, .famd_matrix(newdata, object$basis) %*% object$rotation, object$donors),
    hotdeck = {
      # cells formed by the categorical predictors; within a cell the `donors` rows
      # nearest on the standardised numeric predictors
      nd <- .align_xlevels(object, newdata)
      num <- names(object$scale); fac <- setdiff(names(object$x_df), num)
      cell <- function(d) if (length(fac)) do.call(paste, c(lapply(d[fac], as.character), sep = "\r")) else rep("", nrow(d))
      cobs <- cell(object$x_df); cnew <- cell(nd)
      zobs <- as.matrix(.standardise(object, object$x_df)[num]); znew <- as.matrix(.standardise(object, nd)[num])
      empty <- !cnew %in% cobs
      if (any(empty)) {
        .stepwarning("hotdeck: row(s) with no donor in their cell of the categorical predictors were drawn from all observed rows",
                     sum(empty))
      }
      lapply(seq_len(nrow(nd)), function(i) {
        pool <- if (empty[i]) seq_along(object$y) else which(cobs == cnew[i])
        if (!length(num)) pool else pool[.nearest_pools(zobs[pool, , drop = FALSE], znew[i, , drop = FALSE], object$donors)[[1]]]
      })
    },
    rf = {
      # rows sharing a terminal node with the incomplete row, pooled over trees (with multiplicity)
      nnew <- stats::predict(object$fit, data = .align_xlevels(object, newdata), type = "terminalNodes")$predictions
      nnew <- matrix(nnew, ncol = ncol(object$nodes))
      lapply(seq_len(nrow(nnew)), function(i) {
        which(object$nodes == rep(nnew[i, ], each = nrow(object$nodes)), arr.ind = TRUE)[, 1]
      })
    },
    cart = {
      node <- stats::predict(object$fit, newdata = .align_xlevels(object, newdata))
      lapply(node, function(s) which(object$leaf == s))
    })
}

# Numeric predictors centred and scaled by their mean and sd in the fitting rows.
.standardise <- function(object, d) {
  for (v in names(object$scale)) d[[v]] <- (as.numeric(d[[v]]) - object$scale[[v]][1]) / object$scale[[v]][2]
  d
}

# The `donors` nearest observed rows, ties broken at random.
.nearest_pools <- function(zobs, znew, donors) {
  k <- min(donors, nrow(zobs))
  lapply(seq_len(nrow(znew)), function(i) {
    d <- colSums((t(zobs) - znew[i, ])^2)
    order(d, stats::runif(length(d)))[seq_len(k)]
  })
}

.model_predictors <- function(x) {
  out <- as.data.frame(x, stringsAsFactors = FALSE)
  for (nm in names(out)) {
    if (is.logical(out[[nm]])) out[[nm]] <- factor(out[[nm]], levels = c(FALSE, TRUE))
    if (is.character(out[[nm]])) out[[nm]] <- factor(out[[nm]])
    if (inherits(out[[nm]], "Date")) out[[nm]] <- as.numeric(out[[nm]])
  }
  out
}

# Predictors for a regression fit: factors with fewer than two levels and
# constant columns among the fitting rows carry no information and would make
# lm()/glm() fail, so they are dropped.
.fit_predictors <- function(x) {
  out <- .model_predictors(x)
  keep <- vapply(out, function(v) {
    if (is.factor(v)) return(nlevels(droplevels(v)) >= 2)
    length(unique(v[!is.na(v)])) >= 2
  }, logical(1))
  out[keep]
}

# Factor levels absent from the rows used to fit a regression imputer are
# mapped to the reference level so that prediction does not fail.
.align_xlevels <- function(fit, newdata) {
  nd <- .model_predictors(newdata)
  xl <- fit$xlevels
  for (v in intersect(names(xl), names(nd))) {
    val <- as.character(nd[[v]])
    val[!is.na(val) & !val %in% xl[[v]]] <- xl[[v]][1]
    nd[[v]] <- factor(val, levels = xl[[v]])
  }
  nd
}

# Numeric design matrix with one indicator per factor level, so that the
# columns do not depend on which levels (or which factor first) occur in a subset.
.model_matrix <- function(x) {
  x <- .model_predictors(x)
  x <- x[vapply(x, function(v) !is.factor(v) || nlevels(v) >= 2, logical(1))]
  if (!ncol(x)) return(matrix(0, nrow(x), 1, dimnames = list(NULL, "intercept")))
  fac <- names(x)[vapply(x, is.factor, logical(1))]
  stats::model.matrix(~ . - 1, data = x, contrasts.arg = lapply(x[fac], stats::contrasts, contrasts = FALSE))
}

.model_matrix_align <- function(object, newdata) {
  mat <- .model_matrix(.align_xlevels(object, newdata))
  out <- matrix(0, nrow(newdata), length(object$x_cols), dimnames = list(NULL, object$x_cols))
  common <- intersect(colnames(mat), object$x_cols)
  out[, common] <- mat[, common, drop = FALSE]
  out
}

.paired_model_matrices <- function(observed, newdata) {
  combined <- rbind(observed, newdata)
  mat <- .model_matrix(combined)
  list(
    observed = mat[seq_len(nrow(observed)), , drop = FALSE],
    new = mat[nrow(observed) + seq_len(nrow(newdata)), , drop = FALSE]
  )
}

.predictor_levels <- function(x) {
  lapply(.model_predictors(x), function(v) if (is.factor(v)) levels(v) else NULL)
}

.model_target <- function(y) {
  if (is.character(y) || is.logical(y)) return(factor(y))
  y
}

.target_to_numeric <- function(x) {
  if (inherits(x, "Date")) return(as.numeric(x))
  as.numeric(x)
}

.restore_imputed_values <- function(target, pred, n) {
  pred <- pred[seq_len(n)]
  if (inherits(target, "Date")) return(as.Date(round(as.numeric(pred)), origin = "1970-01-01"))
  if (is.numeric(target)) return(as.numeric(pred))
  if (is.integer(target)) return(as.integer(round(as.numeric(pred))))
  if (is.factor(target)) return(factor(as.character(pred), levels = levels(target), ordered = is.ordered(target)))
  if (is.logical(target)) return(as.logical(as.character(pred)))
  if (is.character(target)) return(as.character(pred))
  pred
}

.require_backend <- function(package, imputer) {
  if (!requireNamespace(package, quietly = TRUE)) {
    .mimar_stop("Package '", package, "' is required for imputer = '", imputer, "'. Install it or choose another imputer.")
  }
  invisible(TRUE)
}

#' Fit an analysis model on every completed data set
#'
#' `with()` evaluates a model call on each completed data set of a
#' `mimar_imputation`, the step between [impute()] and pooling with [pool()],
#' [poollm()], [poolglm()], [poolcoxph()] and the other pooling functions.
#' Variables in `expr` are looked up in the completed data first, then in the
#' calling environment, as in [base::with()]. Write the model formula inside
#' the call: a formula stored in a variable keeps its own environment, so its
#' variables are not found in the completed data (as with `mice`).
#'
#' @param data A `mimar_imputation` from [impute()] or [deltaadjust()].
#' @param expr A model call, for example `lm(y ~ x)` or
#'   `glm(y ~ x, family = binomial)`, written without a `data` argument.
#' @param ... Unused.
#' @return A list of `m` fitted models, one per completed data set.
#' @examples
#' imp <- impute(airquality, m = 3, imputer = "pmm", seed = 1)
#' fits <- with(imp, lm(Ozone ~ Wind + Temp))
#' poollm(fits)
#' fits <- with(imp, glm(I(Ozone > 50) ~ Wind, family = binomial))
#' poolglm(fits)
#' @export
with.mimar_imputation <- function(data, expr, ...) {
  e <- substitute(expr); pf <- parent.frame()
  lapply(complete(data, "all"), function(d) eval(e, d, pf))
}

# one fitted model per completed data set; formula + fun, or a function of one data set
.fitall <- function(object, model, fun = stats::lm, ...) {
  datasets <- complete(object, "all")
  if (inherits(model, "formula")) {
    if (!is.function(fun)) .mimar_stop("`fun` must be a model-fitting function such as `lm` or `glm`.")
    lapply(datasets, function(d) fun(model, data = d, ...))
  } else if (is.function(model)) {
    lapply(datasets, function(d) model(d, ...))
  } else {
    .mimar_stop("`model` must be a formula or a function of one completed data set.")
  }
}

# Random forest imputation of Doove, van Buuren and Dusseldorp (2014), as in
# mice.impute.rf(): donors are the observed rows sharing a terminal node with
# the incomplete row, pooled over trees, and one is drawn at random.
.fit_rf_imputer <- function(object, x, y, target, variable, num.trees = 10, min.node.size = 5,
                            num.threads = 1, ...) {
  .require_backend("ranger", object$method)
  dat <- data.frame(.mimar_y = .model_target(y), .model_predictors(x), check.names = FALSE)
  fitted <- try(suppressWarnings(ranger::ranger(.mimar_y ~ ., data = dat, num.trees = num.trees,
                                                min.node.size = min.node.size, num.threads = num.threads, ...)),
                silent = TRUE)
  if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
  nodes <- stats::predict(fitted, data = dat, type = "terminalNodes")$predictions
  structure(list(imputer = object, fit = fitted, nodes = nodes, y = y, target = target,
                 task = .target_task(target)),
            class = c("mimar_imputer_fit", "list"))
}

# CART imputation as in mice.impute.cart(): one tree; a numeric target is drawn
# from the observed rows in the incomplete row's terminal node, a categorical
# target from the node's class probabilities.
.fit_cart_imputer <- function(object, x, y, target, variable, minbucket = 5, cp = 1e-4, ...) {
  .require_backend("rpart", object$method)
  task <- .target_task(target)
  if (task != "numeric" && length(unique(y)) < 2) return(.fit_constant_imputer(object, .mode_value(y), target))
  dat <- data.frame(.mimar_y = .model_target(y), .model_predictors(x), check.names = FALSE)
  fitted <- try(rpart::rpart(.mimar_y ~ ., data = dat, method = if (task == "numeric") "anova" else "class",
                             control = rpart::rpart.control(minbucket = max(1, minbucket), cp = cp, ...)),
                silent = TRUE)
  if (inherits(fitted, "try-error")) return(.fallback(object, target, variable, fitted))
  # node numbers as fitted values, so predict() returns the terminal node of a new row
  if (task == "numeric") fitted$frame$yval <- as.numeric(row.names(fitted$frame))
  structure(list(imputer = object, fit = fitted, y = y, target = target, task = task,
                 leaf = as.numeric(row.names(fitted$frame))[fitted$where]),
            class = c("mimar_imputer_fit", "list"))
}

# Learners that predict a conditional mean for a numeric target; inside
# impute() their predictions are turned into draws by predictive mean matching.
.MATCH_METHODS <- c("ranger", "rpart", "svm", "glmnet", "fastgbm", "xgboost", "densemlp",
                    "superlearner", "sl")

.match_donors <- function(pred, yhat, y, donors) {
  k <- min(donors, length(yhat))
  y[vapply(pred, function(p) {
    take <- order(abs(yhat - p), stats::runif(length(yhat)))[seq_len(k)]
    take[sample.int(k, 1)]
  }, integer(1))]
}

# One imputation step as run by impute(): norm/pmm/spmm/logreg/polyreg/bart draw
# their parameters from the posterior (a bootstrap on top would count parameter
# uncertainty twice), other learners are fitted on a bootstrap of the observed rows. For the learners in .MATCH_METHODS and a numeric target,
# all observed rows are donors, scored by the bootstrap fit like the recipients
# (type-2 matching, as mixgb). Out-of-bag donors were biased under MAR: their
# held-out scores carry the learner's estimation error, so at a given score they
# regress towards the donor-group mean, away from the recipients (ch 09-12 pilots).
.POSTERIOR_METHODS <- c("norm", "pmm", "spmm", "logreg", "polyreg", "bart")

.fit_step <- function(learner, method, xc, y, obs, predictors, target, variable, donors) {
  if (method %in% .POSTERIOR_METHODS) {
    return(fitimputer(learner, x = xc[obs, predictors, drop = FALSE], y = y[obs], target = target,
                      variable = variable, donors = donors))
  }
  boot <- obs[sample.int(length(obs), replace = TRUE)]
  id <- if (method %in% c("superlearner", "sl")) list(id = boot)
  if (is.function(learner$fit) && "observed" %in% names(formals(learner$fit))) {
    id <- list(observed = list(x = xc[obs, predictors, drop = FALSE], y = y[obs]))
  }
  fitted <- do.call(fitimputer, c(list(learner, x = xc[boot, predictors, drop = FALSE], y = y[boot],
                                       target = target, variable = variable, donors = donors), id))
  if (!method %in% .MATCH_METHODS || .target_task(target) != "numeric" || !is.null(fitted$value)) {
    return(fitted)
  }
  fitted$match <- list(yhat = as.numeric(stats::predict(fitted, xc[obs, predictors, drop = FALSE])),
                       y = .target_to_numeric(y[obs]))
  fitted$donors <- donors
  fitted
}

# Donor values keep full numeric precision; categorical ones are returned as labels.
.donor_values <- function(y, idx) if (is.numeric(y)) y[idx] else as.character(y[idx])
