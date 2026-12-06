set.seed(3)
n <- 400
cd <- data.frame(a = rnorm(n), b = rnorm(n))
cd$k <- factor(cut(cd$a + rnorm(n, sd = 0.8), c(-Inf, -1, 1, Inf), labels = c("lo", "mid", "hi")))
cd$k2 <- factor(ifelse(cd$b + rnorm(n) > 1.2, "yes", "no"))
tr <- 1:300; te <- 301:400
args <- list(bart = list(ntree = 20, ndpost = 50, nskip = 20), xgboost = list(nrounds = 10, nthread = 1),
             fastgbm = list(ntrees = 20, threads = 1), ranger = list(num.threads = 1))

draw_share <- function(m, y) {
  f <- do.call(fitimputer, c(list(m, x = cd[tr, c("a", "b")], y = cd[[y]][tr]), args[[m]]))
  p <- replicate(20, as.character(predict(f, cd[te, c("a", "b")])))
  list(minority = mean(p == if (y == "k") "lo" else "yes"), varies = mean(apply(p, 1, function(r) length(unique(r)) > 1)))
}

test_that("categorical learners draw classes instead of imputing the modal class", {
  for (m in c("rpart", "svm", "nbayes", "glmnet", "superlearner", "bart", "polyreg", "ranger",
              "xgboost", "fastgbm", "densemlp")) {
    s <- draw_share(m, "k")
    expect_gt(s$minority, 0.08)
    expect_gt(s$varies, 0.3)
  }
  for (m in c("rpart", "svm", "nbayes", "glmnet", "logreg", "superlearner")) {
    expect_gt(draw_share(m, "k2")$minority, 0.08)
  }
})

test_that("class probabilities keep the level order (xgboost multiclass)", {
  f <- fitimputer("xgboost", x = cd[tr, c("a", "b")], y = cd$k[tr], nrounds = 20, nthread = 1)
  p <- mimar:::.class_prob(f, cd[te, c("a", "b")])
  expect_equal(colnames(p), levels(cd$k))
  expect_gt(mean(colnames(p)[max.col(p)] == cd$k[te]), 0.5)
})

test_that("logreg and polyreg fits carry a parameter draw", {
  f <- fitimputer("logreg", x = cd[tr, c("a", "b")], y = cd$k2[tr])
  expect_false(isTRUE(all.equal(coef(f$fit), coef(f$fit_draw))))
  g <- fitimputer("polyreg", x = cd[tr, c("a", "b")], y = cd$k[tr])
  expect_length(g$fits_draw, 3)
  expect_false(isTRUE(all.equal(coef(g$fits[[1]]), coef(g$fits_draw[[1]]))))
})

test_that("superlearner scores conditional means and stacks by NNLS", {
  d <- data.frame(a = rnorm(n), b = rnorm(n)); d$y <- d$a + 0.5 * d$b + rnorm(n)
  f <- fitimputer("superlearner", x = d[c("a", "b")], y = d$y, library = c("pmm", "knn", "rpart"))
  # pmm is charged its regression risk (about sigma^2 = 1), not that of a random donor (2 sigma^2)
  expect_lt(f$losses[["pmm"]], 1.25)
  expect_true(all(f$all_weights >= 0))
  expect_equal(sum(f$weights), 1)
  expect_equal(f$metalearner, "nnls")
  expect_equal(mimar:::.nnls(cbind(1:5, c(2, 1, 3, 5, 4)), 1:5), c(1, 0))
  inv <- fitimputer("superlearner", x = d[c("a", "b")], y = d$y, metalearner = "inverse_loss")
  expect_true(all(inv$weights > 0))
})

test_that("superlearner folds follow the row id, so bootstrap copies share a fold", {
  d <- data.frame(a = rnorm(60)); d$y <- d$a + rnorm(60)
  boot <- sample.int(60, replace = TRUE)
  f <- fitimputer("superlearner", x = d[boot, "a", drop = FALSE], y = d$y[boot], id = boot,
                  library = c("pmm", "knn"))
  g <- fitimputer("superlearner", x = d[boot, "a", drop = FALSE], y = d$y[boot],
                  library = c("pmm", "knn"))
  # with copies split over folds knn finds the copy itself and looks better than it is
  expect_gt(f$losses[["knn"]], g$losses[["knn"]])
})

test_that("polyreg ignores predictor levels seen only in rows to impute", {
  set.seed(4)
  d <- data.frame(id = factor(rep(1:40, each = 3)), z = rnorm(120))
  d$k <- factor(sample(c("u", "v", "w"), 120, TRUE))
  d$k[1:3] <- NA
  imp <- impute(d, m = 2, imputer = "polyreg", maxit = 1, seed = 1)
  expect_false(anyNA(complete(imp)$k))
})

test_that("numeric nbayes draws a bin from its probabilities", {
  d <- data.frame(a = rnorm(n)); d$y <- d$a + rnorm(n, sd = 0.5)
  f <- fitimputer("nbayes", x = d[tr, "a", drop = FALSE], y = d$y[tr])
  v <- replicate(30, predict(f, d[te, "a", drop = FALSE]))
  expect_true(all(v %in% d$y[tr]))
  expect_gt(mean(apply(v, 1, function(r) length(unique(r)) > 1)), 0.9)
})
