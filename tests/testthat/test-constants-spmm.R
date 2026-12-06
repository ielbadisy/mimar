test_that("constant imputers follow one rule: all observed values, no bootstrap", {
  set.seed(1)
  d <- data.frame(a = c(rnorm(40), rep(NA, 10)),
                  b = factor(c(sample(c("x", "y", "z"), 45, TRUE), rep(NA, 5))),
                  c = rnorm(50))
  for (im in c("mean", "median", "naive")) {
    imp <- impute(d, m = 3, maxit = 2, imputer = im, seed = 1, progress = FALSE)
    a <- sapply(1:3, function(k) complete(imp, k)$a[41:50])
    expect_true(all(a == a[1, 1]))
    expect_equal(a[1, 1], if (im == "mean") mean(d$a, na.rm = TRUE) else median(d$a, na.rm = TRUE))
  }
  imp <- impute(d, m = 3, maxit = 2, imputer = "mode", seed = 1, progress = FALSE)
  expect_true(all(sapply(1:3, function(k) complete(imp, k)$b[46:50]) == names(which.max(table(d$b)))))
  expect_false(imp$stochastic)
  expect_false(impute(d, m = 2, imputer = "naive", seed = 1, progress = FALSE)$stochastic)
  expect_true(impute(d, m = 2, imputer = "pmm", seed = 1, progress = FALSE)$stochastic)
})

test_that("type switches of the constant imputers are reported", {
  d <- data.frame(a = c(1:9, NA), b = factor(c("x", "y", NA, "x", "y", "z", "x", "y", "z", "x")))
  imp <- impute(d, m = 1, imputer = "mean", seed = 1, progress = FALSE)
  expect_equal(unname(imp$variable_methods[c("a", "b")]), c("mean", "polyreg"))
  expect_output(print(imp), "b \\(polyreg, for mean\\)")
  imp <- impute(d, m = 1, imputer = "mode", seed = 1, progress = FALSE)
  expect_output(print(imp), "a \\(median, for mode\\)")
  expect_output(print(imp), "b \\(mode\\)")
})

test_that("spmm is one sweep: maxit is ignored and the trace has no duplicate rows", {
  d <- airquality
  s5 <- impute(d, m = 2, maxit = 5, imputer = "spmm", seed = 1, progress = FALSE)
  p1 <- impute(d, m = 2, maxit = 1, imputer = "pmm", seed = 1, progress = FALSE)
  expect_equal(s5$maxit, 1L)
  expect_equal(nrow(s5$diagnostics$trace), 4L)
  expect_equal(complete(s5, "all"), complete(p1, "all"))
  # mixed with other imputers: spmm variables are updated in the first iteration only
  mx <- impute(d, m = 1, maxit = 3, imputer = c(Ozone = "spmm", Solar.R = "pmm"), seed = 1, progress = FALSE)
  tr <- mx$diagnostics$trace
  expect_equal(tr$iteration[tr$variable == "Ozone"], 1L)
  expect_equal(tr$iteration[tr$variable == "Solar.R"], 1:3)
  expect_equal(mx$maxit, 3)
})

test_that("constant imputers match mice.impute.mean", {
  skip_if_not_installed("mice")
  d <- mice::nhanes
  mi <- mice::mice(d, m = 2, maxit = 2, method = "mean", printFlag = FALSE, seed = 1)
  imp <- impute(d, m = 2, maxit = 2, imputer = "mean", seed = 1, progress = FALSE)
  for (k in 1:2) expect_equal(as.data.frame(complete(imp, k)), mice::complete(mi, k), ignore_attr = TRUE)
})
