#' Potential scale reduction of imputation chains
#'
#' `rhat()` computes the Gelman-Rubin potential scale reduction factor and its
#' split version for the chain mean and standard deviation of the imputed
#' values of each numeric variable, from the trace stored by [impute()]
#' (`x$diagnostics$trace`). With \eqn{M} chains (imputations) of \eqn{N}
#' iterations, chain means \eqn{\bar\theta_m} and variances \eqn{s_m^2},
#' \deqn{B = \frac{N}{M-1}\sum_m (\bar\theta_m - \bar\theta)^2, \quad
#' W = \frac{1}{M}\sum_m s_m^2, \quad
#' \hat R = \sqrt{\frac{(N-1)W/N + B/N}{W}}.}
#' Split-\eqn{\hat R} applies the same formula after cutting each chain into
#' its first and last \eqn{\lfloor N/2 \rfloor} iterations, so that a trend
#' shared by all chains shows up as a difference between halves; it needs at
#' least 4 iterations per half (8 in the window) and is `NA` otherwise, since
#' variances over 2 or 3 values are too noisy to compare. Values near
#' 1 (below 1.1, or 1.01 for the stricter rule) are consistent with
#' convergence. Both need dispersed starting values (`init = "random"`, the
#' default of [impute()]); with a common start, plain \eqn{\hat R} can stay
#' below 1 while every chain drifts.
#'
#' When a variable is visited several times per iteration, the last visit is
#' used. Categorical variables have no mean in the trace and are skipped.
#' `impute()` stores the result for the default window in
#' `x$diagnostics$rhat`, and `print()` reports the largest value.
#'
#' @param x A `mimar_imputation`, or a trace data frame with columns
#'   `imputation`, `iteration`, `variable`, `mean` and `sd`.
#' @param from First iteration used. The default discards the first half of
#'   the iterations as burn-in, but keeps the last 8 when that leaves fewer
#'   (and always drops the first, the starting values): with `maxit = 5`
#'   iterations 2 to 5 (plain R-hat only), with `maxit = 10` iterations 3 to
#'   10, from `maxit = 16` on the second half. A split R-hat therefore needs
#'   `maxit >= 9`.
#' @return A basetable with one row per variable and statistic (`mean`,
#'   `sd`): `rhat`, `splitrhat` (`NA` with fewer than 8 iterations) and the
#'   number of `iterations` used.
#' @examples
#' imp <- impute(airquality, m = 3, maxit = 10, seed = 1, progress = FALSE)
#' rhat(imp)
#' @export
rhat <- function(x, from = NULL) {
  tr <- as.data.frame(if (inherits(x, "mimar_imputation")) x$diagnostics$trace else x)
  empty <- data.frame(variable = character(), stat = character(), rhat = numeric(),
                      splitrhat = numeric(), iterations = integer())
  if (!nrow(tr) || all(is.na(tr$mean))) return(.as_dt(empty))
  tr <- tr[!duplicated(tr[c("variable", "imputation", "iteration")], fromLast = TRUE), ]
  n <- max(tr$iteration)
  from <- from %||% if (n <= 2) 1 else max(2, min(n %/% 2 + 1, n - 7))
  tr <- tr[tr$iteration >= from & !is.na(tr$mean), ]
  rows <- lapply(unique(tr$variable), function(v) {
    d <- tr[tr$variable == v, ]
    do.call(rbind, lapply(c("mean", "sd"), function(s) {
      th <- tapply(d[[s]], list(d$iteration, d$imputation), c)
      data.frame(variable = v, stat = s, rhat = .psrf(th), splitrhat = .psrf(.halves(th)),
                 iterations = nrow(th))
    }))
  })
  .as_dt(.rbind_or_empty(rows))
}

.psrf <- function(th) {
  n <- nrow(th)
  if (is.null(n) || n < 2 || ncol(th) < 2 || anyNA(th)) return(NA_real_)
  w <- mean(apply(th, 2, stats::var))
  if (!is.finite(w) || w <= 0) return(NA_real_)
  b <- n * stats::var(colMeans(th))
  sqrt(((n - 1) / n * w + b / n) / w)
}

.halves <- function(th) {
  h <- nrow(th) %/% 2
  if (h < 4) return(NULL)
  cbind(th[seq_len(h), , drop = FALSE], th[nrow(th) - h + seq_len(h), , drop = FALSE])
}
