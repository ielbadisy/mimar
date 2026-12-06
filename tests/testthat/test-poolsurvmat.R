test_that("poolsurvmat converts survival-scale standard errors by the delta method", {
  S <- list(matrix(c(.90, .70), 1), matrix(c(.88, .72), 1), matrix(c(.91, .66), 1))
  se <- list(matrix(c(.02, .04), 1), matrix(c(.025, .035), 1), matrix(c(.02, .05), 1))
  p <- as.data.frame(poolsurvmat(S, std.error = se)$pooled)
  # hand calculation for the second cell
  s <- sapply(S, `[`, 2); u <- sapply(se, `[`, 2)^2 / (s * log(s))^2; z <- log(-log(s))
  m <- 3; b <- var(z); t <- mean(u) + (1 + 1 / m) * b
  r <- (1 + 1 / m) * b / mean(u); df <- (m - 1) * (1 + 1 / r)^2
  est <- exp(-exp(mean(z))); hw <- qt(.975, df) * sqrt(t)
  expect_equal(p$estimate[2], est)
  expect_equal(p$df[2], df)
  expect_equal(p$total_variance[2], t)
  expect_equal(p$std.error[2], est * (-log(est)) * sqrt(t))
  expect_equal(c(p$conf.low[2], p$conf.high[2]), exp(-exp(mean(z) + c(hw, -hw))))
  # variance on the survival scale gives the same result as its square root
  expect_equal(as.data.frame(poolsurvmat(S, variance = lapply(se, `^`, 2))$pooled), p)
  # cloglog scale: used as given (earlier behaviour)
  zse <- Map(function(e, q) e / (q * -log(q)), se, S)
  expect_equal(as.data.frame(poolsurvmat(S, std.error = zse, scale = "cloglog")$pooled), p)
})

test_that("poolsurvmat agrees with summary.survfit standard errors", {
  skip_if_not_installed("survival")
  d <- survival::lung
  fits <- lapply(1:3, function(k) {
    set.seed(k); survival::survfit(survival::Surv(time, status) ~ 1, d[sample(nrow(d), replace = TRUE), ])
  })
  sf <- lapply(fits, function(f) summary(f, times = c(180, 365)))
  p <- poolsurvmat(lapply(sf, function(s) matrix(s$surv, 1)),
                   std.error = lapply(sf, function(s) matrix(s$std.err, 1)))
  w <- mean(vapply(sf, function(s) (s$std.err[1] / (s$surv[1] * log(s$surv[1])))^2, numeric(1)))
  expect_equal(p$pooled$within_variance[1], w)
  expect_true(all(p$pooled$conf.low < p$estimate & p$estimate < p$pooled$conf.high))
})

test_that("pool uses variance over std.error when both are given", {
  expect_equal(pool(c(1, 2, 3), variance = c(1, 1, 1), std.error = c(5, 5, 5))$pooled$within_variance, 1)
})
