amp_dat <- function(n = 4000) {
  set.seed(10)
  data.frame(x = rnorm(n), y = rnorm(n), g = factor(sample(c("a", "b", "c"), n, TRUE, prob = c(.7, .2, .1))))
}

test_that("ampute default keeps the earlier MAR and MNAR probabilities", {
  d <- amp_dat(500)
  s <- mimar:::.standardize_score(d["x"])
  a <- ampute(d, prop = .3, mechanism = "MAR", target = "y", by = "x", seed = 1)
  set.seed(1)
  expect_identical(a$mask_added$y, stats::runif(500) < mimar:::.calibrated_prob(s, .3))
  expect_equal(a$direction, "right")
  expect_equal(ampute(d, prop = .3, mechanism = "MNAR", target = "y", seed = 1)$direction, "both")
})

test_that("ampute strength sets the slope of the logistic model", {
  d <- amp_dat()
  slope <- function(st) {
    a <- ampute(d, prop = .3, mechanism = "MAR", target = "y", by = "x", strength = st, seed = 2)
    unname(coef(glm(a$mask_added$y ~ scale(d$x)[, 1], family = binomial))[2])
  }
  expect_equal(slope(1), 1, tolerance = .15)
  expect_equal(slope(3), 3, tolerance = .15)
  expect_equal(slope(0), 0, tolerance = .1)
  expect_equal(mean(ampute(d, prop = .3, mechanism = "MAR", target = "y", by = "x", strength = 3,
                           seed = 2)$mask_added$y), .3, tolerance = .05)
})

test_that("ampute honours direction for MAR and numeric MNAR", {
  d <- amp_dat()
  mx <- function(dir, mech = "MAR") {
    a <- ampute(d, prop = .3, mechanism = mech, target = "y", by = if (mech == "MAR") "x",
                direction = dir, strength = 2, seed = 3)
    v <- if (mech == "MAR") d$x else d$y
    c(mis = mean(v[a$mask_added$y]), abs = mean(abs(v[a$mask_added$y])))
  }
  expect_gt(mx("right")[["mis"]], .5)
  expect_lt(mx("left")[["mis"]], -.5)
  expect_lt(abs(mx("both")[["mis"]]), .15)
  expect_gt(mx("both")[["abs"]], 1.2)
  expect_lt(mx("left", "MNAR")[["mis"]], -.5)
  # same direction as mice::ampute logistic types
  skip_if_not_installed("mice")
  set.seed(3)
  m <- mice::ampute(d[c("x", "y")], prop = .3, patterns = matrix(c(1, 0), 1), mech = "MAR",
                    weights = matrix(c(1, 0), 1), type = "RIGHT")$amp
  expect_gt(mean(d$x[is.na(m$y)]), .5)
})

test_that("ampute warns that direction does not apply to factor MNAR targets", {
  d <- amp_dat()
  expect_warning(a <- ampute(d, prop = .2, mechanism = "MNAR", target = "g", direction = "left", seed = 4),
                 "ignored for factor")
  expect_silent(ampute(d, prop = .2, mechanism = "MNAR", target = "g", seed = 4))
  r <- tapply(a$mask_added$g, d$g, mean)
  expect_gt(r[["c"]], r[["a"]])
})
