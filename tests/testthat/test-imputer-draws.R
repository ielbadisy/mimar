set.seed(1)
n <- 300
d <- data.frame(a = rnorm(n), b = rnorm(n), f = factor(sample(c("u", "v"), n, TRUE)))
d$y <- d$a + 0.5 * d$b + rnorm(n)
d$y[sample(n, 90)] <- NA
mis <- is.na(d$y)

test_that("knn, hotdeck and famd give different imputations", {
  v <- lapply(c(knn = "knn", hotdeck = "hotdeck", famd = "famd"),
              function(m) complete(impute(d, m = 1, imputer = m, seed = 1))$y[mis])
  expect_false(identical(v$knn, v$hotdeck))
  expect_false(identical(v$knn, v$famd))
})

test_that("rf draws observed values and differs from ranger", {
  rf <- complete(impute(d, m = 1, imputer = "rf", seed = 1))$y[mis]
  expect_true(all(rf %in% d$y[!mis]))
  expect_false(identical(rf, complete(impute(d, m = 1, imputer = "ranger", seed = 1))$y[mis]))
})

test_that("learner imputers keep the residual spread in impute()", {
  obs_sd <- sd(d$y, na.rm = TRUE)
  for (m in c("ranger", "rpart", "glmnet")) {
    v <- complete(impute(d, m = 1, imputer = m, seed = 1))$y[mis]
    expect_true(all(v %in% d$y[!mis]))
    expect_gt(sd(v), 0.7 * obs_sd)
  }
})

test_that("fitimputer() on a learner still predicts the conditional mean", {
  o <- !mis
  f <- fitimputer("glmnet", x = d[o, c("a", "b")], y = d$y[o])
  expect_null(f$match)
  expect_lt(sd(predict(f, d[mis, c("a", "b")])), sd(d$y, na.rm = TRUE))
})

test_that("cart draws observed donors from the leaf and differs from rpart", {
  cart <- complete(impute(d, m = 1, imputer = "cart", seed = 1))$y[mis]
  expect_true(all(cart %in% d$y[!mis]))
  expect_false(identical(cart, complete(impute(d, m = 1, imputer = "rpart", seed = 1))$y[mis]))
  f <- fitimputer("cart", x = d[!mis, setdiff(names(d), "y")], y = d$y[!mis])
  expect_true(all(f$leaf %in% as.numeric(row.names(f$fit$frame)[f$fit$frame$var == "<leaf>"])))
})

test_that("cart draws classes for categorical targets", {
  g <- data.frame(a = rnorm(200), b = rnorm(200))
  g$k <- factor(ifelse(g$a + rnorm(200, sd = 0.5) > 0, "hi", "lo"))
  g$k[1:40] <- NA
  out <- complete(impute(g, m = 1, imputer = "cart", seed = 2))$k
  expect_false(anyNA(out))
  expect_true(all(as.character(out) %in% c("hi", "lo")))
})

test_that("learner PMM matches against all observed rows scored by the bootstrap fit", {
  obs <- which(!mis)
  f <- mimar:::.fit_step(imputer("ranger", num.threads = 1), "ranger", d, d$y, obs,
                         c("a", "b", "f"), d$y, "y", 5)
  expect_equal(f$match$y, d$y[obs])
  expect_equal(f$match$yhat, as.numeric(mimar:::.predict_raw(f, d[obs, c("a", "b", "f")])))
})

test_that("learner PMM is not attenuated under strong MAR (book ch 11 design)", {
  set.seed(11)
  n <- 3000
  x2 <- rnorm(n); x1 <- 0.5 * x2 + sqrt(0.75) * rnorm(n)
  y <- 0.5 * x1 + 0.5 * x2 + 0.5 * x1 * x2 + rnorm(n)
  x1[runif(n) < plogis(-1 + y)] <- NA
  imp <- impute(data.frame(y, x1, x2), m = 5, imputer = "ranger", maxit = 1, seed = 1,
                num.trees = 50, num.threads = 1)
  est <- poollm(with(imp, lm(y ~ x1 * x2)))$coefficients$Estimate[c(2, 4)]
  # out-of-bag donors gave about -0.16 for both coefficients (true 0.5)
  expect_true(all(abs(est - 0.5) < 0.07))
})

test_that("rpart and boosters use imputation-oriented defaults", {
  o <- !mis
  f <- fitimputer("rpart", x = d[o, c("a", "b")], y = d$y[o])
  expect_equal(f$fit$control$cp, 1e-4)
  expect_equal(f$fit$control$minbucket, 5)
  g <- fitimputer("xgboost", x = d[o, c("a", "b")], y = d$y[o], nthread = 1)
  expect_equal(as.numeric(xgboost::xgb.config(g$fit)$learner$gradient_booster$tree_train_param$max_depth), 2)
  h <- fitimputer("xgboost", x = d[o, c("a", "b")], y = d$y[o], params = list(max_depth = 4), nthread = 1)
  expect_null(h$value)
  expect_equal(as.numeric(xgboost::xgb.config(h$fit)$learner$gradient_booster$tree_train_param$max_depth), 4)
})
