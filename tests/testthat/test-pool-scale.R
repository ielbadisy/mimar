test_that("pooling does not depend on the measurement scale", {
  set.seed(1); q <- rnorm(10, 5, 0.1); u <- rep(0.01, 10)
  g <- c("df", "fmi", "relative_increase_variance", "p.value")
  a <- as.data.frame(pool(q, variance = u)$pooled)
  for (k in c(1e-3, 1e-6)) {
    b <- as.data.frame(pool(k * q, variance = k^2 * u)$pooled)
    expect_equal(b[g], a[g]); expect_equal(c(b$conf.low, b$conf.high), k * c(a$conf.low, a$conf.high))
  }
})

test_that("zero within or between variance gives the limiting degrees of freedom", {
  a <- as.data.frame(pool(1:5 / 1, variance = rep(0, 5))$pooled)
  expect_equal(a$df, 4); expect_equal(a$fmi, 1)
  b <- as.data.frame(pool(rep(1, 5), variance = rep(0.1, 5))$pooled)
  expect_equal(b$df, Inf); expect_equal(b$fmi, 0)
})

test_that("strip and box plots keep a numeric axis with categorical variables present", {
  d <- airquality; d$f <- factor(rep(c("a", "b", NA), length.out = nrow(d)))
  i <- impute(d, m = 2, maxit = 1, seed = 1, progress = FALSE)
  for (t in c("strip", "boxplot")) expect_type(plot(i, type = t)$data$value, "double")
  expect_setequal(plot(i, type = "strip", variable = "f")$data$value, c("a", "b"))
})
