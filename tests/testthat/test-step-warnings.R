test_that("impute() warns once per message, not once per fit", {
  set.seed(4)
  d <- data.frame(g = factor(rep(c("u", "v"), c(150, 2))), a = rnorm(152))
  d$y <- d$a + rnorm(152)
  d$y[c(10:30, 151, 152)] <- NA
  w <- character()
  withCallingHandlers(impute(d, m = 3, maxit = 2, imputer = c(y = "hotdeck"), seed = 1, progress = FALSE),
                      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_length(w, 1)
  expect_match(w, "no donor in their cell.*variable 'y': 6 of 6 fits, 2 row\\(s\\) per fit")
})
