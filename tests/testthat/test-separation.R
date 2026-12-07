# Separated data: class "a" never occurs with er == "neg" (as METABRIC grade 1 among ER-negative tumours).
set.seed(11)
n <- 600
sd0 <- data.frame(er = factor(sample(c("neg", "pos"), n, TRUE, c(0.25, 0.75))), age = rnorm(n))
sd0$g <- factor(ifelse(sd0$er == "neg", sample(c("b", "c"), n, TRUE), sample(c("a", "b", "c"), n, TRUE, c(0.2, 0.4, 0.4))))
sd0$y2 <- factor(ifelse(sd0$er == "neg", "no", sample(c("no", "yes"), n, TRUE)))
neg <- sd0[sd0$er == "neg", c("er", "age")]

share <- function(method, y, cls) {
  replicate(30, mean(predict(fitimputer(method, x = sd0[c("er", "age")], y = sd0[[y]]), neg) == cls))
}

test_that("polyreg and logreg draws stay near the observed share under separation", {
  expect_lt(max(share("polyreg", "g", "a")), 0.1)
  expect_lt(max(share("logreg", "y2", "yes")), 0.1)
})

test_that("impute() under separation keeps the imputed share near the observed share", {
  d <- sd0[c("er", "age", "g")]
  d$g[sample(n, 150)] <- NA
  im <- impute(d, m = 5, maxit = 3, seed = 2, progress = FALSE)
  x <- unlist(lapply(im$imputations, function(z) as.character(z$g[is.na(d$g)])))
  expect_lt(abs(mean(x == "a") - mean(d$g == "a", na.rm = TRUE)), 0.06)
})
