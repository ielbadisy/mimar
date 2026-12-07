set.seed(5)
n <- 200
sd5 <- data.frame(a = rnorm(n), g = factor(sample(c("u", "v"), n, TRUE)))
sd5$y <- sd5$a + rnorm(n, sd = 0.3)
o5 <- 1:150; n5 <- 151:200

test_that("bart is fitted on all observed rows, not a bootstrap sample", {
  f <- mimar:::.fit_step(imputer("bart", ntree = 10, ndpost = 20, nskip = 10), "bart", sd5, sd5$y, o5,
                         c("a", "g"), sd5$y, "y", 5)
  # fitted on a bootstrap sample, the training fits would not line up with the observed rows
  expect_gt(cor(f$fit$yhat.train.mean, sd5$y[o5]), 0.9)
})

test_that("densemlp draws its seed from the stream and leaves the stream alone", {
  fit <- function() fitimputer("densemlp", x = sd5[o5, "a", drop = FALSE], y = sd5$y[o5], epochs = 3)
  set.seed(1); f1 <- fit(); after <- runif(1)
  set.seed(1); invisible(sample.int(.Machine$integer.max, 1)); expect_equal(runif(1), after)
  f2 <- fit()
  expect_false(isTRUE(all.equal(predict(f1, sd5[n5, "a", drop = FALSE]), predict(f2, sd5[n5, "a", drop = FALSE]))))
})

test_that("a learner that fails to fit warns before imputing a constant", {
  expect_warning(f <- fitimputer("xgboost", x = sd5[o5, "a", drop = FALSE], y = sd5$y[o5],
                                 params = list(objective = "no:such")), "failed for variable")
  expect_false(is.null(f$value))
})

test_that("multithreaded backends default to one thread", {
  expect_equal(formals(mimar:::.fit_ranger_imputer)$num.threads, 1)
  expect_equal(formals(mimar:::.fit_rf_imputer)$num.threads, 1)
  expect_equal(formals(mimar:::.fit_fastgbm_imputer)$threads, 1L)
  x <- fitimputer("xgboost", x = sd5[o5, "a", drop = FALSE], y = sd5$y[o5])
  expect_equal(as.numeric(xgboost::xgb.config(x$fit)$learner$generic_param$nthread), 1)
  expect_equal(imputer("missknn")$args$parallel_cores, 1L)
  expect_equal(imputer("missknn", parallel_cores = 3L)$args$parallel_cores, 3L)
})

test_that("glmnet uses lighter cross-validation by default", {
  f <- fitimputer("glmnet", x = sd5[o5, c("a", "g")], y = sd5$y[o5])
  expect_lte(length(f$fit$lambda), 50)
})

test_that("knn standardises numeric predictors", {
  set.seed(6)
  d <- data.frame(a = rnorm(300), b = rnorm(300, sd = 1000)); d$y <- d$a + rnorm(300, sd = 0.2)
  f <- fitimputer("knn", x = d[1:200, c("a", "b")], y = d$y[1:200])
  # unscaled, b dominates the distance and the imputations ignore a
  expect_gt(cor(predict(f, d[201:300, c("a", "b")]), d$a[201:300]), 0.5)
})

test_that("hotdeck matches on numeric predictors within cells and warns on empty cells", {
  f <- fitimputer("hotdeck", x = sd5[o5, c("a", "g")], y = sd5$y[o5])
  expect_gt(cor(predict(f, sd5[n5, c("a", "g")]), sd5$a[n5]), 0.8)
  v <- predict(f, sd5[n5, c("a", "g")])
  expect_true(all(v %in% sd5$y[o5]))
  nd <- sd5[n5, c("a", "g")]; nd$g <- factor("w", levels = c("u", "v", "w"))
  g <- fitimputer("hotdeck", x = data.frame(a = sd5$a[o5], g = factor(sd5$g[o5], levels = c("u", "v", "w"))),
                  y = sd5$y[o5])
  expect_warning(predict(g, nd), "no donor in their cell")
})

test_that("fitimputer() uses its seed", {
  f <- function() predict(fitimputer("ranger", x = sd5[o5, "a", drop = FALSE], y = sd5$y[o5], seed = 3),
                          sd5[n5, "a", drop = FALSE])
  expect_equal(f(), f())
})

test_that("mimar_imputer objects print compactly", {
  expect_output(print(imputer("ranger", num.trees = 50)), "mimar imputer 'ranger' \\(wrapped, ranger\\)")
  expect_output(print(imputer("ranger", num.trees = 50)), "num.trees = 50")
})
