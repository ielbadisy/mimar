test_that("imputer accepts a per-variable specification", {
  d <- airquality; d$M <- factor(d$Month); d$M[1:10] <- NA
  imp <- impute(d, m = 2, maxit = 2, seed = 1, progress = FALSE,
                imputer = list(Ozone = "norm", Solar.R = imputer("cart"), M = ""))
  expect_equal(unname(imp$variable_methods[c("Ozone", "Solar.R", "M", "Wind")]), c("norm", "cart", "", "none"))
  expect_equal(imp$imputer, "mixed")
  cd <- complete(imp, 1)
  expect_false(anyNA(cd$Ozone)); expect_false(anyNA(cd$Solar.R))
  expect_equal(sum(is.na(cd$M)), 10L)
  # unimputed incomplete variables are never predictors
  expect_false("M" %in% unlist(imp$predictors))
  # unnamed vector, one entry per column (mice style); unnamed incomplete vars get the default
  imp2 <- impute(airquality, m = 1, maxit = 1, seed = 1, progress = FALSE,
                 imputer = c("norm", "", "", "", "", ""))
  expect_equal(unname(imp2$variable_methods[1:2]), c("norm", ""))
  imp3 <- impute(d, m = 1, maxit = 1, seed = 1, progress = FALSE, imputer = c(Ozone = "norm"))
  expect_equal(unname(imp3$variable_methods[c("Solar.R", "M")]), c("pmm", "polyreg"))
  # hyperparameters in ... reach learner-backed imputers only
  imp4 <- impute(d, m = 1, maxit = 1, seed = 1, progress = FALSE,
                 imputer = c(Ozone = "pmm", Solar.R = "cart"), cp = 0.01)
  expect_equal(imp4$imputer_specs$Solar.R$args$cp, 0.01)
  expect_length(imp4$imputer_specs$Ozone$args, 0)
  expect_error(impute(d, imputer = c(foo = "pmm")), "not in the data")
  expect_error(impute(d, imputer = c(Ozone = "missknn")), "whole table")
  expect_error(impute(d, imputer = c("pmm", "norm")), "one entry per column")
})

test_that("predictors follows mice predictorMatrix semantics", {
  skip_if_not_installed("mice")
  d <- mice::nhanes2
  pm <- mice::make.predictorMatrix(d)
  pm["bmi", c("hyp", "chl")] <- 0
  pm["chl", "age"] <- 0
  mi <- mice::mice(d, m = 1, maxit = 1, predictorMatrix = pm, printFlag = FALSE, seed = 1)
  imp <- impute(d, m = 1, maxit = 1, predictors = pm, seed = 1, progress = FALSE)
  for (v in c("bmi", "hyp", "chl")) {
    expect_setequal(imp$predictors[[v]], colnames(mi$predictorMatrix)[mi$predictorMatrix[v, ] == 1])
  }
  # list form gives the same sets; rows of complete variables are ignored
  imp2 <- impute(d, m = 1, maxit = 1, seed = 1, progress = FALSE,
                 predictors = list(bmi = "age", chl = c("bmi", "hyp")))
  expect_equal(imp2$predictors$bmi, "age")
  expect_setequal(imp2$predictors$hyp, c("age", "bmi", "chl"))
  expect_setequal(imp$predictors$bmi, imp2$predictors$bmi)
  # an excluded predictor carries no association into the imputations
  set.seed(2)
  n <- 400; x1 <- rnorm(n); y <- 2 * x1 + rnorm(n, sd = 0.3); z <- rnorm(n)
  dd <- data.frame(y = y, x1 = x1, z = z); dd$y[1:200] <- NA
  sl <- function(p) {
    cd <- complete(impute(dd, m = 1, imputer = "norm", predictors = p, seed = 3, progress = FALSE))
    coef(lm(y ~ x1, cd[1:200, ]))[2]
  }
  expect_gt(sl(NULL), 1.8)
  expect_lt(abs(sl(list(y = "z"))), 0.3)
  expect_error(impute(d, predictors = matrix(1, 2, 2)), "square matrix")
  expect_error(impute(d, predictors = list(bmi = "foo")), "unknown variable")
})

test_that("visit sets the update order within each iteration", {
  d <- airquality
  tr <- function(v) {
    t <- impute(d, m = 1, maxit = 2, visit = v, seed = 1, progress = FALSE)$diagnostics$trace
    t$variable[t$iteration == 1]
  }
  expect_equal(tr(NULL), c("Ozone", "Solar.R"))
  expect_equal(tr(c("Solar.R", "Ozone")), c("Solar.R", "Ozone"))
  expect_equal(tr(c(2, 1, 2)), c("Solar.R", "Ozone", "Solar.R"))
  expect_equal(tr("monotone"), c("Solar.R", "Ozone"))
  expect_error(impute(d, visit = "foo"), "unknown variable")
})

test_that("predict() reuses per-variable imputers, predictors and visit", {
  set.seed(4)
  n <- 300; x1 <- rnorm(n); z <- rnorm(n)
  d <- data.frame(y = 2 * x1 + rnorm(n, sd = 0.3), x1 = x1, z = z, g = factor(sample(c("a", "b"), n, TRUE)))
  d$y[sample(n, 60)] <- NA; d$g[sample(n, 30)] <- NA
  imp <- impute(d[1:200, ], m = 2, seed = 1, progress = FALSE,
                imputer = c(y = "norm", g = ""), predictors = list(y = "z"))
  p <- predict(imp, d[201:300, ], seed = 2)
  expect_equal(unname(p$variable_methods[c("y", "g")]), c("norm", "none"))
  expect_equal(p$predictors$y, "z")
  cd <- complete(p, 1)
  expect_false(anyNA(cd$y))
  expect_true(anyNA(cd$g))
  mis <- is.na(d$y[201:300])
  expect_lt(abs(coef(lm(y ~ x1, cd[mis, ]))[2]), 1.5)
})

test_that("the imputation stores a mice-style predictor matrix", {
  skip_if_not_installed("mice")
  d <- mice::nhanes2
  imp <- impute(d, m = 1, maxit = 1, seed = 1, progress = FALSE, predictors = list(bmi = "age"))
  mi <- mice::mice(d, m = 1, maxit = 0, printFlag = FALSE)
  pm <- mi$predictorMatrix; pm["bmi", ] <- 0; pm["bmi", "age"] <- 1; pm["age", ] <- 0
  expect_equal(imp$predictor_matrix, pm * 1L)
})
