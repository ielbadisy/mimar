test_that("describe data frames and imputers", {
  dat <- data.frame(a = c(1, NA, 3), b = factor(c("x", "y", NA)))
  d <- describe(dat)
  expect_s3_class(d, "mimar_missing")
  expect_equal(d$n, 3)
  expect_equal(d$p, 2)
  expect_s3_class(d$variable_summary, "basetable")
  expect_s3_class(d$row_summary, "basetable")
  expect_s3_class(d$pattern, "basetable")
  expect_equal(d$variable_summary$n_missing, c(1, 1))
  expect_equal(nrow(d$row_summary), 3)
  expect_true(nrow(d$pattern) >= 1)
  expect_s3_class(describe("imputers"), "mimar_imputers")
})

test_that("ampute mechanisms work", {
  set.seed(1)
  dat <- data.frame(a = rnorm(100), b = rnorm(100), g = factor(sample(letters[1:3], 100, TRUE)))
  dat$a[1] <- NA
  mcar <- ampute(dat, prop = .2, mechanism = "MCAR", target = "b", seed = 1)
  expect_s3_class(mcar, "mimar_amputation")
  expect_s3_class(mcar$data, "basetable")
  expect_s3_class(mcar$mask_added, "basetable")
  expect_s3_class(summary(mcar), "basetable")
  expect_true(sum(mcar$mask_added$b) > 5)
  expect_true(is.na(mcar$data$a[1]))
  expect_false(mcar$mask_added$a[1])
  expect_error(ampute(dat, mechanism = "MAR", target = "b"), "`by`")
  expect_error(ampute(dat, mechanism = "MAR", target = "b", by = "b"), "must not include")
  expect_s3_class(ampute(dat, prop = .2, mechanism = "MAR", target = "b", by = c("a", "g"), seed = 2), "mimar_amputation")
  expect_s3_class(ampute(dat, prop = .2, mechanism = "MNAR", target = "b", direction = "right", seed = 3), "mimar_amputation")
})

test_that("naive imputation works", {
  dat <- data.frame(a = c(1, NA, 3), b = factor(c("x", "y", NA)), c = c(TRUE, NA, FALSE))
  i1 <- impute(dat, m = 1, imputer = "naive", seed = 1)
  i3 <- impute(dat, m = 3, imputer = "naive", seed = 1)
  expect_s3_class(i1, "mimar_imputation")
  expect_s3_class(i1$data, "basetable")
  expect_s3_class(i1$imputations[[1]], "basetable")
  expect_s3_class(i1$imputed_cells, "basetable")
  expect_length(i1$imputations, 1)
  expect_length(i3$imputations, 3)
  expect_equal(names(i1)[1:2], c("imputations", "data"))
  expect_s3_class(complete(i1), "data.frame")
  expect_s3_class(complete(i1), "basetable")
  expect_s3_class(complete(i3, "long"), "basetable")
  expect_true(all(vapply(complete(i3, "all"), inherits, logical(1), what = "basetable")))
  expect_length(complete(i3, "all"), 3)
  expect_equal(nrow(complete(i3, "long")), nrow(dat) * 3)
  expect_false(anyNA(i1$imputations[[1]]))
  expect_false(i1$stochastic)
  expect_error(impute(dat, imputer = "not_real"), "Unknown imputer")
  expect_error(impute(dat, imputer = "meanmode"), "Unknown imputer")
})

test_that("internal chained equation imputation uses fit/predict steps", {
  dat <- data.frame(
    a = c(1, 2, NA, 4, 5, NA, 7, 8),
    b = factor(c("x", "x", "y", NA, "y", "x", NA, "y")),
    c = c(TRUE, FALSE, TRUE, TRUE, NA, FALSE, TRUE, NA)
  )
  imp <- impute(dat, m = 2, imputer = "naive", maxit = 2, seed = 10)
  expect_s3_class(imp, "mimar_imputation")
  s <- summary(imp)
  expect_s3_class(s$overview, "basetable")
  expect_s3_class(s$variables, "basetable")
  expect_length(imp$imputations, 2)
  expect_false(anyNA(imp$imputations[[1]]))
  expect_equal(imp$diagnostics$strategy, "chained_equations")
  expect_s3_class(imp$diagnostics$trace, "basetable")
  expect_true(all(c("imputation", "iteration", "variable", "mean", "sd") %in% names(imp$diagnostics$trace)))
  expect_equal(imp$diagnostics$ncore, 1)
  expect_true(all(imp$variable_methods[c("a", "b", "c")] %in% "naive"))
  expect_silent(impute(dat, m = 1, imputer = "naive", maxit = 1, seed = 10))
  verbose_messages <- capture.output(
    verbose_imp <- impute(dat, m = 1, imputer = "naive", maxit = 1,
                          seed = 10, verbose = TRUE),
    type = "message"
  )
  expect_s3_class(verbose_imp, "mimar_imputation")
  expect_true(any(grepl("Starting chained imputation", verbose_messages)))
  expect_true(any(grepl("Iteration 1/1", verbose_messages)))
  expect_true(any(grepl("a: naive imputed 2 numeric cells", verbose_messages)))
  expect_true(any(grepl("Finished chained imputation", verbose_messages)))
  expect_error(impute(dat, m = 1, imputer = "naive", verbose = NA), "`verbose`")
})

test_that("parallel imputations expose ncore and remain reproducible", {
  skip_on_cran()
  dat <- data.frame(
    a = c(1, 2, NA, 4, 5, NA, 7, 8),
    b = c(2, NA, 4, 5, NA, 7, 8, 9),
    c = factor(c("x", "x", "y", NA, "y", "x", NA, "y"))
  )
  serial <- impute(dat, m = 2, imputer = "naive", maxit = 2, seed = 20, ncore = 1)
  parallel <- impute(dat, m = 2, imputer = "naive", maxit = 2, seed = 20, ncore = 2)
  expect_equal(parallel$ncore, 2)
  expect_equal(parallel$diagnostics$ncore, 2)
  expect_length(parallel$imputations, 2)
  expect_equal(parallel$imputations, serial$imputations)
  expect_equal(parallel$diagnostics$trace, serial$diagnostics$trace)
  expect_error(impute(dat, ncore = 0), "`ncore`")
})

test_that("imputer learners expose a standard fit/predict contract", {
  dat <- data.frame(x = c(1, 2, 3, 4), z = factor(c("a", "b", "a", "b")))
  learner <- imputer("pmm")
  fitted <- fitimputer(learner, x = dat["z"], y = dat$x, variable = "x")
  pred <- predict(fitted, dat["z"])
  expect_s3_class(learner, "mimar_imputer")
  expect_s3_class(fitted, "mimar_imputer_fit")
  expect_length(pred, 4)
  expect_equal(imputer("knn")$implementation, "mimar")
  expect_equal(imputer("rpart")$package, "rpart")
  expect_equal(imputer("glmnet")$package, "glmnet")
  expect_equal(imputer("superlearner")$implementation, "mimar")
  expect_equal(imputer("sl")$implementation, "mimar")
  expect_error(imputer("missforest"), "Unknown imputer")
  expect_error(imputer("mixgb"), "Unknown imputer")
  expect_error(imputer("naive_bayes"), "Unknown imputer")
  expect_equal(imputer("nbayes")$package, "naivebayes")
  expect_s3_class(imputerregistry(), "basetable")
  expect_equal(imputerregistry()$package[imputerregistry()$imputer == "knn"], "internal")
  expect_error(imputer("mice"), "Unknown imputer")
})

test_that("superlearner imputer learns ensemble weights and imputes data", {
  dat <- data.frame(
    a = c(1, 2, 3, 4, 5, 6, 7, 8),
    b = c(1, 1, 2, 3, 5, 8, 13, 21),
    c = factor(c("x", "x", "y", "y", "x", "y", "x", "y"))
  )
  learner <- imputer("superlearner", library = c("pmm", "knn"), folds = 2)
  fitted <- fitimputer(learner, x = dat[c("b", "c")], y = dat$a, target = dat$a,
                     variable = "a")
  pred <- predict(fitted, dat[c("b", "c")])
  expect_s3_class(fitted, "mimar_imputer_fit")
  expect_equal(sum(fitted$weights), 1, tolerance = 1e-8)
  expect_length(pred, nrow(dat))

  incomplete <- dat
  incomplete$a[c(2, 6)] <- NA
  incomplete$c[4] <- NA
  imp <- impute(incomplete, m = 1, imputer = learner, maxit = 1, seed = 1)
  expect_s3_class(imp, "mimar_imputation")
  expect_false(anyNA(complete(imp)))
  expect_true(all(imp$variable_methods[c("a", "c")] == "superlearner"))
})

test_that("imputation accepts explicit hyperparameters and donor tuning", {
  dat <- data.frame(
    a = c(1, 2, NA, 4, 5, NA, 7, 8),
    b = c(2, NA, 4, 5, NA, 7, 8, 9),
    c = factor(c("x", "x", "y", NA, "y", "x", NA, "y"))
  )

  spec <- imputer("rf", num.trees = 5)
  i_spec <- impute(dat, m = 1, imputer = spec, maxit = 1, seed = 1)
  expect_s3_class(i_spec$imputer_spec, "mimar_imputer")
  expect_equal(i_spec$imputer, "rf")
  expect_equal(i_spec$imputer_spec$args$num.trees, 5)

  i_dots <- impute(dat, m = 1, imputer = "xgboost", maxit = 1, seed = 1,
                   nrounds = 1)
  expect_s3_class(i_dots$imputer_spec, "mimar_imputer")
  expect_equal(i_dots$imputer_spec$args$nrounds, 1)

  i_donors <- impute(dat, m = 1, imputer = "knn", maxit = 1, seed = 1, donors = 3)
  expect_equal(i_donors$donors, 3)
  expect_error(impute(dat, imputer = "pmm", maxit = 1, seed = 1, nrounds = 1),
               "does not accept additional hyperparameters")
})

test_that("densemlp imputer fits/predicts through the standard chained loop", {
  skip_if_not_installed("densemlp")
  dat <- data.frame(
    a = c(1, 2, NA, 4, 5, 6, NA, 8, 9, 10),
    b = c(2, 1, 3, 4, 5, 6, 7, 8, 9, 10),
    c = factor(c("x", "x", "y", NA, "y", "x", "y", "x", NA, "y"))
  )
  imp <- impute(dat, m = 1, imputer = "densemlp", maxit = 1, seed = 1,
               epochs = 5, verbose = FALSE)
  expect_s3_class(imp, "mimar_imputation")
  expect_false(anyNA(complete(imp)))
  expect_true(all(imp$variable_methods[c("a", "c")] == "densemlp"))
  expect_equal(imputer("densemlp")$package, "densemlp")
})

test_that("missknn imputer returns completed data for m = 1 and m > 1", {
  skip_if_not_installed("missknn")
  set.seed(4)
  dat <- data.frame(a = rnorm(40), b = rnorm(40), g = factor(sample(c("u", "v"), 40, TRUE)))
  dat$a[1:5] <- NA; dat$g[6:9] <- NA
  for (m in c(1L, 3L)) {
    imp <- impute(dat, m = m, imputer = "missknn", k = 3, seed = 1)
    expect_length(imp$imputations, m)
    for (d in imp$imputations) {
      expect_s3_class(d, "data.frame")
      expect_false(anyNA(d))
    }
  }
})

test_that("missknn imputer bypasses the chained loop as a whole-table strategy", {
  skip_if_not_installed("missknn")
  dat <- data.frame(
    a = c(1, 2, NA, 4, 5, 6, 7, NA, 9, 10),
    b = c(2, NA, 3, 4, 6, NA, 8, 9, 10, 11),
    g = factor(c("x", "x", "y", NA, "y", "x", "y", "x", NA, "y"))
  )
  imp <- impute(dat, m = 2, imputer = "missknn", k = 3, seed = 1)
  expect_s3_class(imp, "mimar_imputation")
  expect_length(imp$imputations, 2)
  expect_false(anyNA(complete(imp)))
  expect_equal(imp$diagnostics$strategy, "missknn")
  expect_true(all(imp$variable_methods == "missknn"))
  expect_equal(imputer("missknn")$package, "missknn")
})

test_that("progress argument is validated and threaded through fmap", {
  dat <- data.frame(
    a = c(1, 2, NA, 4, 5, NA, 7, 8),
    b = c(2, NA, 4, 5, NA, 7, 8, 9)
  )
  expect_s3_class(impute(dat, m = 1, imputer = "naive", maxit = 1, progress = TRUE), "mimar_imputation")
  expect_s3_class(impute(dat, m = 1, imputer = "naive", maxit = 1, progress = FALSE), "mimar_imputation")
  expect_error(impute(dat, imputer = "naive", progress = NA), "`progress`")
})

test_that("all registered imputers run on numeric, categorical, and mixed data frames", {
  skip_on_cran()

  numeric_dat <- data.frame(
    x1 = c(1, 2, NA, 4, 5, 6, NA, 8, 9, 10, 11, 12),
    x2 = c(2, 1, 3, NA, 5, 4, 7, 8, NA, 10, 12, 11),
    x3 = c(10, 9, 8, 7, NA, 5, 4, 3, 2, NA, 1, 0)
  )
  categorical_dat <- data.frame(
    c1 = factor(c("a", "b", NA, "a", "b", "a", NA, "b", "a", "b", "a", "b")),
    c2 = factor(c("u", "v", "w", NA, "u", "v", "w", "u", NA, "v", "w", "u")),
    c3 = c(TRUE, FALSE, TRUE, NA, FALSE, TRUE, FALSE, TRUE, NA, FALSE, TRUE, FALSE)
  )
  mixed_dat <- data.frame(
    x1 = numeric_dat$x1,
    x2 = numeric_dat$x2,
    c1 = categorical_dat$c1,
    c2 = categorical_dat$c2,
    c3 = categorical_dat$c3
  )

  run_imputer <- function(method, dat) {
    args <- list(x = dat, m = 1, imputer = method, maxit = 1, seed = 1)
    if (identical(method, "bart")) args <- c(args, list(ntree = 5, ndpost = 5, nskip = 5))
    if (identical(method, "xgboost")) args <- c(args, list(nrounds = 5))
    if (identical(method, "fastgbm")) args <- c(args, list(ntrees = 10))
    # tiny data: some learners fall back to a constant (or hotdeck to all rows), with a warning
    suppressWarnings(do.call(impute, args))
  }

  available <- imputerregistry()
  methods <- available$imputer[available$available]
  learner_methods <- c("rf", "ranger", "rpart", "nbayes", "svm", "bart", "glmnet", "fastgbm", "xgboost", "famd")
  for (method in methods) {
    for (dat in list(numeric_dat, categorical_dat, mixed_dat)) {
      imp <- run_imputer(method, dat)
      expect_s3_class(imp, "mimar_imputation")
      expect_false(anyNA(complete(imp)))
      if (method %in% learner_methods) {
        missing_vars <- names(dat)[colSums(is.na(dat)) > 0]
        expect_true(all(imp$variable_methods[missing_vars] == method))
      }
    }
  }
})

test_that("polyreg imputes a multiclass factor with a single missing value", {
  set.seed(1)
  d <- data.frame(a = rnorm(60), b = rnorm(60),
                  f = factor(sample(c("x", "y", "z"), 60, TRUE)))
  d$f[5] <- NA
  out <- impute(d, m = 1, imputer = "polyreg", seed = 1)
  done <- complete(out, 1)
  expect_false(anyNA(done$f))
  expect_true(as.character(done$f[5]) %in% levels(d$f))
})

test_that("evaluate uses amputation truth", {
  dat <- data.frame(a = rnorm(50), b = factor(sample(c("x", "y"), 50, TRUE)))
  a <- ampute(dat, prop = .2, mechanism = "MCAR", seed = 1)
  i <- impute(a, m = 2, imputer = "naive")
  e <- assess(i)
  expect_s3_class(e, "mimar_evaluation")
  expect_s3_class(e$summary, "basetable")
  expect_s3_class(e$distribution, "basetable")
  expect_s3_class(e$recovery, "basetable")
  expect_s3_class(e$recovery_by_imputation, "basetable")
  expect_s3_class(e$variability, "basetable")
  expect_true(all(c("summary", "distribution", "recovery", "recovery_by_imputation", "variability") %in% names(e)))
  expect_true(e$summary$evaluated_cells > 0)
  expect_true(all(e$recovery_by_imputation$imputation %in% 1:2))
})

test_that("pool estimates and metrics", {
  ps <- pool(c(.10, .11, .09), std.error = c(.04, .05, .04), name = "age")
  expect_s3_class(ps, "mimar_pool")
  expect_equal(ps$type, "scalar")
  expect_equal(ps$estimate, .10)
  expect_s3_class(ps$pooled, "basetable")

  betas <- list(c(age = .10, bmi = .30), c(age = .11, bmi = .32), c(age = .09, bmi = .29))
  covs <- list(diag(c(.04, .08)^2), diag(c(.05, .09)^2), diag(c(.04, .08)^2))
  pv <- pool(betas, covariance = covs)
  expect_equal(pv$type, "vector")
  expect_equal(names(pv$estimate), c("age", "bmi"))
  expect_equal(dim(pv$variance), c(2L, 2L))

  surv <- list(matrix(c(.90, .80, .70, .60), 2, 2),
               matrix(c(.91, .79, .72, .61), 2, 2),
               matrix(c(.89, .81, .71, .59), 2, 2))
  psurv <- pool(surv)
  expect_equal(psurv$type, "array_elementwise")
  expect_equal(dim(psurv$estimate), c(2L, 2L))
  expect_true(all(psurv$pooled$rule == "robust"))

  psurv2 <- poolsurvmat(surv)
  zsurv <- lapply(surv, function(S) log(-log(S)))
  zmat <- do.call(rbind, lapply(zsurv, as.numeric))
  zmed <- apply(zmat, 2, stats::median)
  expected <- matrix(exp(-exp(zmed)), 2, 2)
  expect_equal(psurv2$type, "survival_matrix")
  expect_equal(psurv2$estimate, expected)
  expect_true(all(psurv2$pooled$min <= psurv2$pooled$max & psurv2$pooled$q25 <= psurv2$pooled$q75))
  expect_true(all(psurv2$estimate > 0 & psurv2$estimate < 1))

  res <- data.frame(term = rep(c("a", "b"), each = 3), estimate = 1:6 / 10,
                    std.error = .1, imputation = rep(1:3, 2))
  p <- pool(res)
  expect_s3_class(p, "mimar_pool")
  expect_s3_class(p$pooled, "basetable")
  expect_s3_class(p$data, "basetable")
  expect_equal(nrow(p$pooled), 2)
  expect_true(all(c("df", "p.value", "relative_increase_variance") %in% names(p$pooled)))
  met <- data.frame(metric = rep("rmse", 3), value = c(1, 1.2, .9), imputation = 1:3)
  pm <- pool(met)
  expect_equal(pm$type, "tidy_metric")
  expect_s3_class(pm$pooled, "basetable")
  expect_true(all(pm$pooled$rule == "robust"))
  expect_error(pool(data.frame(x = 1)), "Tabular pooling requires")
})

test_that("pool rule = 'mean' honours conf.level", {
  q <- c(1.0, 1.2, 0.9, 1.1, 1.3)
  se <- sqrt(stats::var(q) / 5)
  p90 <- pool(q, rule = "mean", conf.level = 0.90)$pooled
  expect_equal(p90$conf.low, mean(q) - stats::qnorm(0.95) * se)
  expect_equal(p90$conf.high, mean(q) + stats::qnorm(0.95) * se)
  p95 <- pool(q, rule = "mean")$pooled
  expect_lt(p90$conf.high - p90$conf.low, p95$conf.high - p95$conf.low)
})

test_that("pool dfcom applies the Barnard-Rubin small-sample df", {
  q <- c(3.1, 2.4, 3.9, 2.8, 3.5)
  se <- c(1.9, 2.1, 2.0, 1.8, 2.2)
  m <- 5
  ubar <- mean(se^2)
  b <- stats::var(q)
  t <- ubar + (1 + 1 / m) * b
  lambda <- (1 + 1 / m) * b / t
  df_old <- (m - 1) / lambda^2
  df_obs <- (24 / 26) * 23 * (1 - lambda)
  expected <- df_old * df_obs / (df_old + df_obs)

  classic <- pool(q, std.error = se)$pooled
  small <- pool(q, std.error = se, dfcom = 23)$pooled
  expect_equal(classic$df, df_old)
  expect_equal(small$df, expected)
  expect_lt(small$df, 23)
  expect_equal(small$estimate, classic$estimate)
  expect_equal(small$std.error, classic$std.error)
  expect_gt(small$conf.high - small$conf.low, classic$conf.high - classic$conf.low)
  expect_equal(pool(q, std.error = se, dfcom = Inf)$pooled$df, classic$df)

  lst <- pool(list(c(a = 1, b = 2), c(a = 1.2, b = 2.3), c(a = 0.9, b = 2.1)),
              std.error = list(c(.3, .4), c(.3, .4), c(.3, .4)), dfcom = 10)
  expect_true(all(lst$pooled$df < 10))
  tidy <- data.frame(term = "x", estimate = q, std.error = se, imputation = 1:5)
  expect_equal(pool(tidy, dfcom = 23)$pooled$df, expected)
  expect_error(pool(q, std.error = se, dfcom = -1), "dfcom")
  expect_error(pool(q, std.error = se, dfcom = c(1, 2)), "dfcom")
})

test_that("pool named scales pool on the transformed scale", {
  cidx <- c(0.71, 0.74, 0.69, 0.72)
  se <- c(0.020, 0.021, 0.019, 0.020)
  res <- pool(cidx, std.error = se, transform = "logit")$pooled
  z <- stats::qlogis(cidx)
  uz <- (se / (cidx * (1 - cidx)))^2
  tz <- mean(uz) + (1 + 1 / 4) * stats::var(z)
  expect_equal(res$estimate, stats::plogis(mean(z)))
  expect_equal(res$total_variance, tz)
  crit <- stats::qt(0.975, res$df)
  expect_equal(res$conf.low, stats::plogis(mean(z) - crit * sqrt(tz)))
  expect_equal(res$std.error, sqrt(tz) * res$estimate * (1 - res$estimate))
  expect_true(res$conf.low > 0 && res$conf.high < 1)

  # the logit interval stays in (0, 1) where the identity one does not
  near1 <- c(0.97, 0.99, 0.98)
  expect_gt(pool(near1, std.error = c(.02, .02, .02))$pooled$conf.high, 1)
  expect_lt(pool(near1, std.error = c(.02, .02, .02), transform = "logit")$pooled$conf.high, 1)

  # hazard ratios on the log scale match pooling log(HR) directly
  hr <- c(1.4, 1.6, 1.5)
  se_log <- c(0.10, 0.11, 0.10)
  a <- pool(hr, std.error = se_log * hr, transform = "log")$pooled
  b <- pool(log(hr), std.error = se_log)$pooled
  expect_equal(a$estimate, exp(b$estimate))
  expect_equal(a$conf.low, exp(b$conf.low))
  expect_equal(a$p.value, b$p.value)

  # decreasing inverse keeps conf.low <= conf.high
  s <- pool(c(0.80, 0.82, 0.78), std.error = c(.02, .02, .02), transform = "cloglog")$pooled
  expect_lt(s$conf.low, s$conf.high)
  sfun <- pool(c(0.80, 0.82, 0.78), transform = function(p) log(-log(p)),
               inverse = function(z) exp(-exp(z)))$pooled
  expect_lte(sfun$min, sfun$max)
  expect_lte(sfun$q25, sfun$q75)

  expect_equal(pool(c(0.3, 0.5), std.error = c(.1, .1), transform = "fisherz")$pooled$estimate,
               tanh(mean(atanh(c(0.3, 0.5)))))
  expect_error(pool(cidx, transform = "probit"), "named scale|one of")
  expect_error(pool(cidx, transform = "logit", inverse = plogis), "set automatically")

  met <- data.frame(metric = "cindex", value = cidx, std.error = se, imputation = 1:4)
  pm <- pool(met, transform = "logit")$pooled
  expect_equal(pm$rule, "rubin")
  expect_equal(pm$estimate, res$estimate)
})

test_that("poolglm reproduces classic Rubin-rules estimates and Barnard-Rubin df", {
  set.seed(1)
  d <- mtcars
  d$mpg[sample(32, 5)] <- NA
  fits <- lapply(1:5, function(i) {
    dd <- d
    dd$mpg[is.na(dd$mpg)] <- mean(dd$mpg, na.rm = TRUE) + stats::rnorm(sum(is.na(dd$mpg)), 0, 0.3)
    stats::glm(vs ~ mpg + wt, data = dd, family = stats::binomial())
  })

  res <- poolglm(fits)
  expect_s3_class(res, "mimar_pool_glm")

  qbar <- mean(vapply(fits, function(f) stats::coef(f)[["mpg"]], numeric(1)))
  expect_equal(res$coefficients$Estimate[res$coefficients$term == "mpg"], qbar)
  expect_true(all(res$coefficients$df > 0))
  expect_true(all(res$coefficients$df <= stats::df.residual(fits[[1]])))
  expect_true(all(c("Estimate", "Std. Error", "df", "z value", "Pr(>|z|)") %in% names(res$coefficients)))
  expect_output(print(res), "Pooled generalized linear model")

  expect_error(poolglm(list(fits[[1]])), "at least two")
  bad <- fits
  bad[[1]] <- stats::glm(vs ~ mpg, data = d[!is.na(d$mpg), ], family = stats::binomial())
  expect_error(poolglm(bad), "same coefficient names")
})

test_that("poolcoxph reproduces classic Rubin-rules estimates with events-based df", {
  skip_if_not_installed("survival")
  set.seed(2)
  d <- survival::lung[, c("time", "status", "age", "sex", "ph.ecog")]
  d <- stats::na.omit(d)
  age_obs <- d$age
  na_idx <- sample(nrow(d), 15)
  d$age[na_idx] <- NA

  fits <- lapply(1:5, function(i) {
    dd <- d
    dd$age[is.na(dd$age)] <- mean(age_obs) + stats::rnorm(15, 0, 3)
    survival::coxph(survival::Surv(time, status) ~ age + sex + ph.ecog, data = dd)
  })

  res <- poolcoxph(fits)
  expect_s3_class(res, "mimar_pool_coxph")

  qbar <- mean(vapply(fits, function(f) stats::coef(f)[["sex"]], numeric(1)))
  expect_equal(res$coefficients$coef[res$coefficients$term == "sex"], qbar)
  expect_equal(res$coefficients$`exp(coef)`, exp(res$coefficients$coef))
  expect_equal(res$conf_int$`exp(coef)`, exp(res$coefficients$coef))
  expect_true(all(res$coefficients$df <= fits[[1]]$nevent - 3))
  expect_output(print(res), "Pooled Cox proportional hazards model")
})

test_that("poolpanglm reproduces classic Rubin-rules estimates on panglm pooled-OLS fits", {
  skip_if_not_installed("panglm")
  set.seed(3)
  d <- panglm::copd
  crp_obs <- d$crp
  na_idx <- sample(nrow(d), 20)
  d$crp[na_idx] <- NA

  fits <- lapply(1:5, function(i) {
    dd <- d
    dd$crp[is.na(dd$crp)] <- mean(crp_obs, na.rm = TRUE) + stats::rnorm(length(na_idx), 0, 0.5)
    panglm::panglm(fev1 ~ treatment + age + crp, data = dd,
                    index = c("id", "visit"), model = "pooling", family = "gaussian")
  })

  res <- poolpanglm(fits)
  expect_s3_class(res, "mimar_pool_panglm")

  qbar <- mean(vapply(fits, function(f) stats::coef(f)[["age"]], numeric(1)))
  expect_equal(res$coefficients$Estimate[res$coefficients$term == "age"], qbar)
  expect_true(all(res$coefficients$df > 0))
  expect_true(all(res$coefficients$df <= stats::df.residual(fits[[1]])))
  expect_true(all(c("Estimate", "Std. Error", "df", "t value", "Pr(>|t|)") %in% names(res$coefficients)))
  expect_output(print(res), "Pooled panel model \\(panglm")

  expect_error(poolpanglm(list(fits[[1]])), "at least two")
  bad <- fits
  bad[[1]] <- panglm::panglm(fev1 ~ treatment + age, data = d[!is.na(d$crp), ],
                              index = c("id", "visit"), model = "pooling", family = "gaussian")
  expect_error(poolpanglm(bad), "same coefficient names")
})

test_that("poollm reproduces classic Rubin-rules estimates and Barnard-Rubin df", {
  set.seed(3)
  d <- mtcars
  d$hp[sample(32, 4)] <- NA
  fits <- lapply(1:5, function(i) {
    dd <- d
    dd$hp[is.na(dd$hp)] <- mean(dd$hp, na.rm = TRUE) + stats::rnorm(sum(is.na(dd$hp)), 0, 20)
    stats::lm(mpg ~ wt + hp, data = dd)
  })

  res <- poollm(fits)
  expect_s3_class(res, "mimar_pool_lm")
  qbar <- mean(vapply(fits, function(f) stats::coef(f)[["wt"]], numeric(1)))
  expect_equal(res$coefficients$Estimate[res$coefficients$term == "wt"], qbar)
  expect_true(all(res$coefficients$df <= stats::df.residual(fits[[1]])))
  expect_output(print(res), "Pooled linear model")
})

test_that("poolsurvreg reproduces classic Rubin-rules estimates and excludes the scale parameter", {
  skip_if_not_installed("survival")
  set.seed(3)
  dl <- stats::na.omit(survival::lung[, c("time", "status", "age", "sex")])
  age_obs <- dl$age
  idx <- sample(nrow(dl), 15)
  dl$age[idx] <- NA
  fits <- lapply(1:5, function(i) {
    dd <- dl
    dd$age[is.na(dd$age)] <- mean(age_obs) + stats::rnorm(15, 0, 3)
    survival::survreg(survival::Surv(time, status) ~ age + sex, data = dd, dist = "weibull")
  })

  res <- poolsurvreg(fits)
  expect_s3_class(res, "mimar_pool_survreg")
  expect_equal(sort(res$coefficients$term), c("(Intercept)", "age", "sex"))
  expect_false("Log(scale)" %in% res$coefficients$term)
  qbar <- mean(vapply(fits, function(f) stats::coef(f)[["sex"]], numeric(1)))
  expect_equal(res$coefficients$Value[res$coefficients$term == "sex"], qbar)
  expect_output(print(res), "Pooled parametric survival regression model")
})

test_that("poolclogit matches poolcoxph formatting on a clogit fit", {
  skip_if_not_installed("survival")
  # clogit() builds and evaluates a coxph() call in the caller's environment
  # rather than its own namespace, so `coxph` must be on the search path.
  requireNamespace("survival", quietly = TRUE)
  library(survival)
  set.seed(4)
  dc <- data.frame(status = rep(c(1, 0), 50), age = rnorm(100), id = rep(1:50, each = 2))
  dc$age[sample(100, 10)] <- NA
  fits <- lapply(1:5, function(i) {
    dd <- dc
    dd$age[is.na(dd$age)] <- mean(dd$age, na.rm = TRUE) + stats::rnorm(sum(is.na(dd$age)), 0, 1)
    clogit(status ~ age + strata(id), data = dd)
  })

  res <- poolclogit(fits)
  expect_s3_class(res, "mimar_pool_clogit")
  expect_s3_class(res, "mimar_pool_coxlike")
  qbar <- mean(vapply(fits, function(f) stats::coef(f)[["age"]], numeric(1)))
  expect_equal(res$coefficients$coef[res$coefficients$term == "age"], qbar)
  expect_output(print(res), "Pooled conditional logistic regression model")

  expect_error(poolclogit(list(fits[[1]])), "at least two")
})

test_that("plot methods run", {
  dat <- data.frame(
    a = c(1, NA, 3, 4, NA, 6, 7, 8, 9, 10),
    b = c(2, 3, NA, 5, 6, NA, 8, 9, 10, 11),
    c = factor(c("x", "y", NA, "x", "y", "x", NA, "y", "x", "y"))
  )
  d <- describe(dat)
  a <- ampute(data.frame(a = 1:20, b = rnorm(20)), prop = .1, seed = 1)
  i <- impute(dat, m = 2, imputer = "naive", maxit = 2, seed = 1)
  e <- assess(i)
  p <- pool(data.frame(term = rep("a", 2), estimate = c(1, 2), std.error = c(.1, .1), imputation = 1:2))
  expect_silent(plot(d))
  expect_silent(plot(a))
  expect_silent(plot(i))
  expect_silent(plot(i, type = "missing"))
  expect_silent(plot(i, type = "density"))
  expect_silent(plot(i, type = "strip"))
  expect_silent(plot(i, type = "boxplot"))
  expect_silent(plot(i, type = "xy", formula = a ~ b | c))
  expect_silent(plot(i, type = "proportion"))
  expect_silent(plot(i, type = "proportion", formula = c ~ a))
  expect_silent(plot(i, type = "trace"))
  expect_silent(plot(i, type = "methods"))
  expect_silent(plot(i, type = "variability"))
  expect_silent(plot(e))
  expect_silent(plot(p))
  expect_silent(plot(describe("imputers")))
})

test_that("formula diagnostics parse and generate ggplots", {
  dat <- data.frame(
    a = c(1, NA, 3, 4, NA, 6, 7, 8, 9, 10),
    b = c(2, 3, NA, 5, 6, NA, 8, 9, 10, 11),
    c = factor(c("x", "y", NA, "x", "y", "x", NA, "y", "x", "y"))
  )
  i <- impute(dat, m = 2, imputer = "knn", maxit = 2, seed = 1)

  p_xy <- plot(i, type = "xy", formula = a ~ b | c)
  p_prop <- plot(i, type = "proportion", formula = c ~ a)
  p_density <- plot(i, type = "density", variable = c("a", "b"))

  expect_s3_class(p_xy, "ggplot")
  expect_s3_class(p_prop, "ggplot")
  expect_s3_class(p_density, "ggplot")
  expect_equal(p_xy$labels$x, "b")
  expect_equal(p_xy$labels$y, "a")
  expect_error(plot(i, type = "xy"), "`formula` is required")
  expect_error(plot(i, type = "xy", formula = a ~ b + c), "one y variable, one x variable")
  expect_error(plot(i, type = "proportion", formula = c), "variable ~ strata")
})

test_that("describe() on an imputation reports visit, passive and where", {
  d <- mice::nhanes2
  w <- is.na(d); w[1:3, "chl"] <- TRUE
  x <- suppressWarnings(impute(d, m = 2, maxit = 2, seed = 1, visit = c("chl", "bmi", "hyp"), where = w))
  ds <- describe(x)
  expect_identical(ds$visit, x$visit)
  expect_equal(ds$n_where, sum(!is.na(d$chl[1:3])))
  expect_output(print(ds), "Visit sequence: chl -> bmi -> hyp")
})
