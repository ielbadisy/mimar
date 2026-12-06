test_that("chains start from random draws of the observed values (mice) or a common fill", {
  d <- airquality
  r <- impute(d, m = 3, maxit = 0, seed = 1, progress = FALSE)
  mm <- impute(d, m = 3, maxit = 0, seed = 1, progress = FALSE, init = "meanmode")
  mis <- is.na(d$Ozone)
  oz <- sapply(1:3, function(k) complete(r, k)$Ozone[mis])
  expect_true(all(oz %in% d$Ozone[!mis]))
  expect_false(isTRUE(all.equal(oz[, 1], oz[, 2])))
  expect_true(all(sapply(1:3, function(k) complete(mm, k)$Ozone[mis]) == median(d$Ozone, na.rm = TRUE)))
  expect_equal(r$init, "random"); expect_equal(mm$init, "meanmode")
  expect_error(impute(d, init = "zero"), "should be one of")
  skip_if_not_installed("mice")
  # mice with maxit = 0 also returns draws of the observed values
  mi <- mice::mice(d, m = 3, maxit = 0, printFlag = FALSE, seed = 1)
  expect_true(all(unlist(mi$imp$Ozone) %in% d$Ozone[!mis]))
})

test_that("rhat() matches the Gelman-Rubin formula", {
  set.seed(1)
  th <- matrix(rnorm(40), 10, 4) + rep(c(0, 0, 0.5, 1), each = 10)
  tr <- data.frame(imputation = rep(1:4, each = 10), iteration = rep(1:10, 4), variable = "y",
                   mean = c(th), sd = c(th) + 5)
  hand <- function(x) {
    n <- nrow(x); b <- n * var(colMeans(x)); w <- mean(apply(x, 2, var))
    sqrt(((n - 1) / n * w + b / n) / w)
  }
  r <- rhat(tr, from = 1)
  expect_equal(r$rhat[r$stat == "mean"], hand(th))
  expect_equal(r$splitrhat[r$stat == "mean"], hand(cbind(th[1:5, ], th[6:10, ])))
  expect_equal(r$rhat[r$stat == "sd"], hand(th))
  expect_equal(rhat(tr)$iterations[1], 5L)
  expect_true(is.na(rhat(tr, from = 8)$splitrhat[1]))
  expect_equal(nrow(rhat(impute(iris, m = 2, maxit = 1, seed = 1, progress = FALSE))), 0L)
})

test_that("random starts let R-hat see a drift shared by all chains", {
  set.seed(18)
  n <- 600; ht <- rnorm(n, 170, 10); wt <- 0.9 * ht - 85 + rnorm(n, 0, 12)
  d <- data.frame(age = rnorm(n, 50, 15), ht = ht, wt = wt, bmi = wt / (ht / 100)^2)
  k <- sample(n, 180); d$wt[k] <- NA; d$bmi[k] <- NA
  fit <- function(init) impute(d, m = 4, maxit = 12, seed = 1, init = init, progress = FALSE)
  r <- fit("random"); mm <- fit("meanmode")
  expect_s3_class(r$diagnostics$rhat, "basetable")
  get <- function(x) with(rhat(x, from = 7), rhat[variable == "wt" & stat == "mean"])
  expect_gt(get(r), get(mm))
  expect_output(print(r), "max R-hat")
  expect_s3_class(summary(r)$convergence, "basetable")
})
