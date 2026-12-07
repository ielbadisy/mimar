reg_lmnoise <- function(...) {
  registerimputer("lmnoise",
    fit = function(x, y, scale = 1) {
      f <- lm(y ~ ., data.frame(y = y, x))
      list(f = f, s = scale * sigma(f))
    },
    predict = function(model, newdata) predict(model$f, newdata) + rnorm(nrow(newdata), 0, model$s),
    types = "numeric", description = "Linear regression plus noise", ...)
}

test_that("a registered imputer works in impute(), predict(), fitimputer() and the diagnostics", {
  on.exit(registerimputer("lmnoise", fit = NULL))
  obj <- reg_lmnoise()
  expect_s3_class(obj, "mimar_imputer")
  reg <- as.data.frame(imputerregistry())
  expect_true("lmnoise" %in% reg$imputer)
  expect_equal(reg$implementation[reg$imputer == "lmnoise"], "custom")
  d <- airquality
  imp <- impute(d, m = 3, maxit = 4, imputer = "lmnoise", seed = 1, progress = FALSE)
  expect_equal(unname(imp$variable_methods[c("Ozone", "Solar.R")]), c("lmnoise", "lmnoise"))
  expect_false(anyNA(complete(imp, 1)))
  # draws, not means: imputations differ across chains and are not observed values only
  expect_false(isTRUE(all.equal(complete(imp, 1)$Ozone, complete(imp, 2)$Ozone)))
  expect_equal(nrow(imp$diagnostics$trace), 3 * 4 * 2)
  expect_equal(nrow(rhat(imp)), 4L)
  # per-variable use with hyperparameters, and the object itself
  imp2 <- impute(d, m = 1, imputer = list(Ozone = imputer("lmnoise", scale = 0)), seed = 1, progress = FALSE)
  expect_equal(unname(imp2$variable_methods["Solar.R"]), "pmm")
  imp3 <- impute(d, m = 1, imputer = c(Ozone = "lmnoise"), scale = 0, seed = 1, progress = FALSE)
  expect_equal(imp3$imputer_specs$Ozone$args$scale, 0)
  imp4 <- impute(d, m = 1, imputer = obj, seed = 1, progress = FALSE)
  expect_equal(imp4$imputer, "lmnoise")
  # predict() on new rows
  p <- predict(imp, d[1:40, ], seed = 2)
  expect_false(anyNA(complete(p, 1)))
  expect_equal(unname(p$variable_methods["Ozone"]), "lmnoise")
  # fitimputer() + predict()
  o <- d[!is.na(d$Ozone), ]
  fit <- fitimputer("lmnoise", x = o[c("Wind", "Temp")], y = o$Ozone)
  expect_length(predict(fit, d[1:5, c("Wind", "Temp")]), 5L)
  # type support is enforced
  g <- data.frame(a = rnorm(20), b = factor(c(NA, rep(c("x", "y"), length.out = 19))))
  expect_error(impute(g, imputer = "lmnoise", m = 1, progress = FALSE), "does not support")
})

test_that("registered categorical imputers and bootstrap = FALSE", {
  on.exit(registerimputer("drawobs", fit = NULL))
  registerimputer("drawobs", fit = function(x, y, ...) y,
                  predict = function(model, newdata) sample(model, nrow(newdata), TRUE),
                  bootstrap = FALSE)
  d <- data.frame(a = c(rnorm(30), NA, NA), g = factor(c(NA, NA, rep(c("x", "y", "z"), 10))))
  imp <- impute(d, m = 2, imputer = "drawobs", seed = 1, progress = FALSE)
  expect_true(all(complete(imp, 1)$g %in% c("x", "y", "z")))
  expect_true(is.factor(complete(imp, 1)$g))
  expect_true(all(complete(imp, 1)$a %in% d$a))
  expect_error(registerimputer("pmm", fit = identity, predict = identity), "built-in")
  expect_error(registerimputer("bad", fit = 1, predict = identity), "must be functions")
  registerimputer("drawobs", fit = NULL)
  expect_error(impute(d, imputer = "drawobs"), "Unknown imputer")
})

test_that("a registered sampler matches mice.impute.sample", {
  skip_if_not_installed("mice")
  on.exit(registerimputer("sample", fit = NULL))
  registerimputer("sample", fit = function(x, y, ...) y,
                  predict = function(model, newdata) sample(model, nrow(newdata), TRUE), bootstrap = FALSE)
  d <- mice::nhanes
  imp <- impute(d, m = 2, imputer = "sample", seed = 1, progress = FALSE)
  mi <- mice::mice(d, m = 2, method = "sample", printFlag = FALSE, seed = 1)
  for (v in c("bmi", "hyp", "chl")) {
    obs <- d[[v]][!is.na(d[[v]])]
    expect_true(all(complete(imp, 1)[[v]] %in% obs))
    expect_true(all(unlist(mi$imp[[v]]) %in% obs))
  }
})

test_that("fit() with an `observed` argument sees all observed rows under the bootstrap", {
  on.exit(registerimputer("seeall", fit = NULL))
  n_boot <- n_obs <- integer()
  registerimputer("seeall",
    fit = function(x, y, observed = NULL) {
      n_boot <<- c(n_boot, nrow(unique(x))); n_obs <<- c(n_obs, length(observed$y))
      list(v = observed$y %||% y)
    },
    predict = function(model, newdata) sample(model$v, nrow(newdata), TRUE), types = "numeric")
  imp <- impute(airquality, m = 2, maxit = 1, imputer = c(Ozone = "seeall"), seed = 1, progress = FALSE)
  expect_true(all(n_obs == sum(!is.na(airquality$Ozone))))
  expect_true(all(n_boot < n_obs))
  f <- fitimputer("seeall", x = airquality[c("Wind", "Temp")], y = airquality$Ozone)
  expect_equal(tail(n_obs, 1), 0L)
})
