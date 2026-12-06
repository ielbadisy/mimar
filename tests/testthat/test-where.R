test_that("where overimputes observed cells and leaves cells outside it alone", {
  d <- airquality
  w <- is.na(d); w[1:20, "Wind"] <- TRUE; w[5, "Ozone"] <- FALSE
  imp <- impute(d, m = 2, maxit = 2, where = w, seed = 1, progress = FALSE)
  for (k in 1:2) {
    cd <- as.data.frame(complete(imp, k))
    expect_equal(cd[!w], d[!w])
    expect_false(anyNA(cd[w]))
  }
  # overimputed Wind values are redrawn (pmm donors), not the observed ones throughout
  expect_false(all(complete(imp, 1)$Wind[1:20] == d$Wind[1:20]))
  expect_true(all(complete(imp, 1)$Wind[1:20] %in% d$Wind))
  expect_equal(unname(imp$variable_methods["Wind"]), "pmm")
  # Ozone keeps an NA cell outside where, so it no longer predicts
  expect_false("Ozone" %in% unlist(imp$predictors))
  expect_equal(imp$where, w)
  expect_output(print(imp), "overimputed: 20")
  # default where is is.na(x)
  a <- impute(d, m = 1, maxit = 1, seed = 3, progress = FALSE)
  b <- impute(d, m = 1, maxit = 1, seed = 3, progress = FALSE, where = is.na(d))
  expect_equal(complete(a), complete(b))
  expect_error(impute(d, where = w[1:10, ]), "logical matrix")
})

test_that("where follows the mice semantics", {
  skip_if_not_installed("mice")
  d <- mice::nhanes
  w <- is.na(d); w[1:5, "age"] <- TRUE
  mi <- mice::mice(d, m = 1, maxit = 2, where = w, printFlag = FALSE, seed = 1)
  imp <- impute(d, m = 1, maxit = 2, where = w, seed = 1, progress = FALSE)
  cm <- mice::complete(mi); cd <- as.data.frame(complete(imp))
  # same cells kept and same cells imputed
  expect_equal(cm[!w], d[!w]); expect_equal(cd[!w], d[!w])
  expect_false(anyNA(cm)); expect_false(anyNA(cd))
  expect_equal(rownames(mi$imp$age), rownames(d)[1:5])
  expect_equal(sum(imp$where[, "age"]), nrow(mi$imp$age))
})
