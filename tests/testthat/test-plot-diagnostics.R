test_that("propensity plot uses the response propensity averaged over imputations", {
  imp <- impute(airquality[1:4], m = 2, maxit = 2, seed = 1, progress = FALSE)
  p <- plot(imp, type = "propensity")
  expect_s3_class(p, "ggplot")
  d <- p$data
  r <- is.na(airquality$Ozone)
  e <- rowMeans(sapply(1:2, function(k) {
    dk <- as.data.frame(complete(imp, k))[c("Solar.R", "Wind", "Temp")]
    fitted(glm(r ~ ., binomial, dk))
  }))
  oz <- d[d$variable == "Ozone", ]
  expect_equal(oz$propensity[oz$status == "observed"], unname(e[!r]))
  expect_equal(oz$propensity[oz$status == "imputed"], unname(rep(e[r], 2)))
  expect_equal(oz$value[oz$status == "imputed"], c(complete(imp, 1)$Ozone[r], complete(imp, 2)$Ozone[r]))
  expect_equal(levels(plot(imp, type = "propensity", variable = "Solar.R")$data$variable), "Solar.R")
  b <- ggplot2::ggplot_build(p)$data
  expect_length(b, 3)
  # the imputed curve is not drawn in the colour of the imputed points
  expect_false(any(unique(b[[3]]$colour) %in% unique(b[[1]]$fill)))
})

test_that("propensity plot honours `where`", {
  w <- is.na(airquality[1:4]); w[1:10, "Ozone"] <- TRUE
  imp <- impute(airquality[1:4], m = 2, maxit = 2, where = w, seed = 1, progress = FALSE)
  d <- plot(imp, type = "propensity", variable = "Ozone")$data
  expect_equal(sum(d$status == "imputed"), 2 * sum(w[, "Ozone"]))
  expect_equal(d$value[d$status == "imputed"], c(complete(imp, 1)$Ozone[w[, "Ozone"]], complete(imp, 2)$Ozone[w[, "Ozone"]]))
})

test_that("propensity plot shows the misfit of an imputation that ignores the predictors", {
  set.seed(2)
  n <- 600; x <- rnorm(n); y <- x + rnorm(n, sd = .5)
  y[runif(n) < plogis(-1 + 2 * x)] <- NA
  imp <- impute(data.frame(x, y), m = 2, maxit = 1, imputer = "mean", seed = 1, progress = FALSE)
  d <- plot(imp, type = "propensity")$data
  slope <- function(s) unname(coef(lm(value ~ propensity, d[d$status == s, ]))[2])
  expect_gt(slope("observed"), 1)
  expect_lt(abs(slope("imputed")), slope("observed") / 2)
  good <- impute(data.frame(x, y), m = 2, imputer = "norm", seed = 1, progress = FALSE)
  good <- plot(good, type = "propensity")$data
  expect_gt(unname(coef(lm(value ~ propensity, good[good$status == "imputed", ]))[2]), 1)
})

test_that("trace plot shows stored R-hat in panel titles", {
  imp <- impute(airquality[1:4], m = 3, maxit = 10, seed = 1, progress = FALSE)
  strips <- function(p) as.character(ggplot2::ggplot_build(p)$layout$layout$variable)
  s <- strips(plot(imp, type = "trace"))
  r <- as.data.frame(imp$diagnostics$rhat)
  r <- r[r$stat == "mean" & r$variable == "Ozone", ]
  expect_true(any(grepl(sprintf("Ozone (R-hat %.3f, split %.3f)", r$rhat, r$splitrhat), s, fixed = TRUE)))
  expect_setequal(strips(plot(imp, type = "trace", rhat = FALSE)), c("Ozone", "Solar.R"))
  expect_true(any(grepl("^O3 \\(R-hat", strips(plot(imp, type = "trace", labels = c(Ozone = "O3"))))))
  imp$diagnostics$rhat <- NULL
  expect_setequal(strips(plot(imp, type = "trace")), c("Ozone", "Solar.R"))
})
