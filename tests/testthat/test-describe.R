test_that("describe states the pattern coding and offers the response-indicator convention", {
  d <- data.frame(a = c(1, NA, 3, 4), b = c(NA, NA, 1, 2))
  x <- describe(d)
  expect_equal(x$coding, "missing")
  expect_setequal(x$pattern$pattern, c("00", "01", "11"))
  y <- describe(d, coding = "observed")
  expect_setequal(y$pattern$pattern, c("11", "10", "00"))
  expect_equal(y$pattern$n, x$pattern$n)
  expect_output(print(x), "1 = missing, 0 = observed")
  expect_output(print(y), "1 = observed, 0 = missing")
})

test_that("describe on an imputation describes the imputation, not a completed set", {
  imp <- impute(airquality[1:4], m = 3, maxit = 2, imputer = "pmm", seed = 1)
  x <- describe(imp)
  expect_s3_class(x, "mimar_imputation_description")
  expect_equal(list(x$m, x$maxit, x$imputer), list(3, 2, "pmm"))
  expect_equal(x$methods$variable, c("Ozone", "Solar.R"))
  expect_equal(x$methods$n_missing, c(37, 7))
  expect_equal(x$missing$complete_cases, sum(complete.cases(airquality[1:4])))
  expect_equal(x$predictors["Ozone", ], c(Ozone = 0, Solar.R = 1, Wind = 1, Temp = 1))
  expect_equal(sum(x$predictors["Wind", ]), 0)
  expect_equal(x$settings$seed, 1)
  expect_output(print(x), "Imputations m: 3")
  expect_output(print(x), "all others")
  expect_s3_class(plot(x), "ggplot")
  # a predictor matrix stored by impute() takes precedence
  imp$predictor_matrix <- x$predictors
  imp$predictor_matrix["Ozone", "Temp"] <- 0
  expect_output(print(describe(imp)), "Solar.R, Wind")
})

test_that("print(describe(<imputation>)) keeps each predictor list with its variable", {
  d <- as.data.frame(matrix(rnorm(400), 40, 10, dimnames = list(NULL, paste0("longvariablename", 1:10))))
  d[1:5, 1] <- NA; d[6:9, 2] <- NA
  pm <- matrix(1, 10, 10, dimnames = list(names(d), names(d))); diag(pm) <- 0; pm[1, 10] <- 0
  imp <- impute(d, m = 1, maxit = 1, predictors = pm, seed = 1, progress = FALSE)
  op <- options(width = 76); on.exit(options(op))
  out <- capture.output(print(describe(imp)))
  expect_true(all(nchar(out) <= 76))
  i <- grep("^  longvariablename1 ", out)
  expect_match(out[i + 1], "^    predictors: longvariablename2")
  expect_match(out[grep("^  longvariablename2 ", out) + 1], "predictors: all others")
})
