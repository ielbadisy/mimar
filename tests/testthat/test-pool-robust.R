test_that("robust pooling reports range and IQR, not a confidence interval", {
  q <- c(0.71, 0.74, 0.69, 0.80, 0.72)
  p <- as.data.frame(pool(q, name = "auc")$pooled)
  expect_false(any(c("conf.low", "conf.high") %in% names(p)))
  expect_equal(p$estimate, median(q))
  expect_equal(c(p$q25, p$q75), unname(quantile(q, c(.25, .75))))
  expect_equal(p$iqr, IQR(q))
  expect_equal(c(p$min, p$max, p$range), c(min(q), max(q), diff(range(q))))
  # transformed scale: summaries are back-transformed, widths on the original scale
  l <- as.data.frame(pool(q, transform = "logit")$pooled)
  expect_equal(l$iqr, l$q75 - l$q25)
  expect_equal(l$range, l$max - l$min)
  s <- as.data.frame(poolsurvmat(list(matrix(.8), matrix(.9), matrix(.85)))$pooled)
  expect_equal(c(s$min, s$max, s$range), c(.8, .9, .1))
  # mixed tidy table: Rubin terms keep intervals, robust ones do not
  met <- data.frame(metric = rep(c("auc", "brier"), each = 3), value = c(.7, .72, .71, .2, .21, .19),
                    imputation = rep(1:3, 2))
  expect_false("conf.low" %in% names(pool(met)$pooled))
  expect_s3_class(plot(pool(met)), "ggplot")
  b <- ggplot2::ggplot_build(plot(pool(q, name = "auc")))$data[[2]]
  expect_equal(c(b$xmin, b$xmax), c(p$q25, p$q75))
})
