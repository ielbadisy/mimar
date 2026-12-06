nh <- function() {
  set.seed(1)
  n <- 300; ht <- rnorm(n, 170, 10); wt <- 0.9 * ht - 85 + rnorm(n, 0, 8); age <- rnorm(n, 50, 10)
  d <- data.frame(age = age, wt = wt, ht = ht, bmi = wt / (ht / 100)^2,
                  sbp = 100 + 0.5 * age + rnorm(n, 0, 5))
  d$wt[1:60] <- NA; d$ht[50:90] <- NA; d$bmi[is.na(d$wt) | is.na(d$ht)] <- NA; d$sbp[100:130] <- NA
  d
}

test_that("passive variables are recomputed in the chain and kept out of circular models", {
  d <- nh()
  f <- list(bmi = ~ I(wt / (ht / 100)^2))
  imp <- impute(d, m = 2, maxit = 3, passive = f, seed = 1, progress = FALSE)
  for (k in 1:2) {
    cd <- complete(imp, k)
    expect_false(anyNA(cd))
    expect_equal(cd$bmi, cd$wt / (cd$ht / 100)^2)
  }
  expect_equal(imp$variable_methods[["bmi"]], "~I(wt/(ht/100)^2)")
  expect_false("bmi" %in% c(imp$predictors$wt, imp$predictors$ht))
  expect_true("bmi" %in% imp$predictors$sbp)
  expect_false("bmi" %in% names(imp$predictors))
  tr <- imp$diagnostics$trace
  expect_equal(unique(tr$method[tr$variable == "bmi"]), "passive")
  # observed bmi untouched
  expect_equal(complete(imp, 1)$bmi[!is.na(d$bmi)], d$bmi[!is.na(d$bmi)])
  # predict() recomputes the passive variable in new rows
  p <- complete(predict(imp, d[1:80, ], seed = 2), 1)
  expect_equal(p$bmi, p$wt / (p$ht / 100)^2)
  expect_error(impute(d, passive = list(bmi = "wt")), "one-sided formulas")
  expect_error(impute(d, passive = list(foo = ~ wt)), "not in the data")
})

test_that("passive imputation matches the mice set-up", {
  skip_if_not_installed("mice")
  d <- nh()
  meth <- mice::make.method(d); meth["bmi"] <- "~I(wt / (ht / 100)^2)"
  pm <- mice::make.predictorMatrix(d); pm[c("wt", "ht"), "bmi"] <- 0
  mi <- mice::mice(d, m = 1, maxit = 2, method = meth, predictorMatrix = pm, printFlag = FALSE, seed = 1)
  imp <- impute(d, m = 1, maxit = 2, passive = list(bmi = ~ I(wt / (ht / 100)^2)), seed = 1, progress = FALSE)
  for (v in c("wt", "ht", "sbp")) {
    expect_setequal(imp$predictors[[v]], colnames(pm)[mi$predictorMatrix[v, ] == 1])
  }
  cm <- mice::complete(mi); cd <- complete(imp)
  expect_equal(cm$bmi, cm$wt / (cm$ht / 100)^2)
  expect_equal(cd$bmi, cd$wt / (cd$ht / 100)^2)
})
