skip_if_not_installed("glmnet")
set.seed(8)
n <- 300
gd <- data.frame(a = rnorm(n), b = rnorm(n))
gd$k <- factor(c("r", "r", sample(c("x", "y", "z"), n - 2, TRUE)))

test_that("glmnet draws a rare class with its share instead of failing to the mode", {
  expect_warning(f <- fitimputer("glmnet", x = gd[c("a", "b")], y = gd$k), "fewer than 3 cases")
  p <- mimar:::.class_prob(f, gd[1:5, c("a", "b")])
  expect_equal(unname(p[, "r"]), rep(2 / n, 5))
  expect_equal(unname(rowSums(p)), rep(1, 5))
  v <- replicate(10, as.character(predict(f, gd[c("a", "b")])))
  expect_gt(length(unique(c(v))), 2)
})

test_that("impute() with glmnet and a rare class stays stochastic", {
  d <- gd; d$k[sample(3:n, 60)] <- NA
  w <- character()
  im <- withCallingHandlers(impute(d, m = 3, maxit = 2, imputer = "glmnet", seed = 1, progress = FALSE),
                            warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("imputing the mode", w)))
  x <- vapply(im$imputations, function(z) paste(z$k[is.na(d$k)], collapse = ""), "")
  expect_gt(length(unique(x)), 1)
  expect_gt(length(unique(unlist(lapply(im$imputations, function(z) z$k[is.na(d$k)])))), 2)
})

test_that("glmnet falls back to polyreg, not the mode, when the fit fails", {
  expect_warning(f <- fitimputer("glmnet", x = gd[-(1:2), c("a", "b")], y = droplevels(gd$k[-(1:2)]),
                                   family = "gaussian"), "using 'polyreg'")
  expect_identical(f$imputer$method, "polyreg")
})
