#' @rdname describe
#' @param coding Coding of the pattern strings in `$pattern`: `"missing"` (default, 1 = missing,
#'   0 = observed, the indicator \eqn{R_{ij}} of Details) or `"observed"` (1 = observed, 0 =
#'   missing, the response-indicator convention of most multiple-imputation texts and of
#'   `mice::md.pattern()`).
#' @export
describe.data.frame <- function(x, coding = c("missing", "observed"), ...) {
  .check_data_frame(x)
  coding <- match.arg(coding)
  variable_summary <- .as_dt(data.frame(
    variable = names(x),
    type = vapply(x, .variable_type, character(1)),
    n_missing = colSums(is.na(x)),
    prop_missing = colMeans(is.na(x)),
    row.names = NULL
  ))
  complete_cases <- sum(stats::complete.cases(x))
  out <- list(
    call = match.call(),
    n = nrow(x),
    p = ncol(x),
    variable_summary = variable_summary,
    pattern = .missing_pattern(x, coding),
    coding = coding,
    row_summary = .row_summary(x),
    complete_cases = complete_cases,
    complete_case_prop = complete_cases / max(nrow(x), 1),
    data = .as_dt(x)
  )
  class(out) <- c("mimar_missing", "list")
  out
}

#' @export
describe.character <- function(x, ...) {
  if (length(x) != 1 || !identical(tolower(x), "imputers")) {
    .mimar_stop('Only describe("imputers") is supported for character input.')
  }
  out <- imputerregistry()
  class(out) <- c("mimar_imputers", setdiff(class(out), "mimar_imputers"))
  out
}

#' @export
describe.mimar_amputation <- function(x, ...) describe.data.frame(x$data, ...)

#' @rdname describe
#' @export
describe.mimar_imputation <- function(x, coding = c("missing", "observed"), ...) {
  orig <- as.data.frame(x$data_original)
  vm <- x$variable_methods %||% stats::setNames(rep(x$imputer %||% NA_character_, ncol(orig)), names(orig))
  inc <- names(orig)[colSums(is.na(orig)) > 0]
  methods <- .as_dt(data.frame(variable = inc, method = unname(as.character(vm[inc])),
                               n_missing = colSums(is.na(orig[inc])), row.names = NULL))
  # newer objects may carry their own predictor matrix; otherwise every other column predicts
  pm <- x$predictor_matrix %||% x$predictormatrix %||% x$predictors
  if (is.null(pm)) {
    pm <- matrix(0L, ncol(orig), ncol(orig), dimnames = list(names(orig), names(orig)))
    pm[inc, ] <- 1L
    diag(pm) <- 0L
  }
  spec <- x$imputer_spec
  settings <- c(list(m = x$m, maxit = x$maxit, imputer = x$imputer, init = x$init, seed = x$seed,
                     donors = x$donors, ncore = x$ncore, stochastic = x$stochastic),
                if (is.list(spec)) spec$args)
  out <- list(call = match.call(), m = x$m, maxit = x$maxit, imputer = x$imputer,
              methods = methods, predictors = pm, visit = x$visit, passive = x$passive,
              n_where = if (is.matrix(x$where)) sum(x$where & !is.na(as.matrix(orig))) else 0L, settings = settings[!vapply(settings, is.null, logical(1))],
              missing = describe.data.frame(orig, coding = coding), diagnostics = x$diagnostics)
  class(out) <- c("mimar_imputation_description", "list")
  out
}

#' @export
print.mimar_imputation_description <- function(x, ...) {
  cat("mimar imputation description\n")
  cat("Imputations m:", x$m, " Iterations maxit:", x$maxit, " Imputer:", x$imputer, "\n")
  st <- x$settings[setdiff(names(x$settings), c("m", "maxit", "imputer"))]
  if (length(st)) cat("Settings:", paste(names(st), vapply(st, function(v) paste(format(v), collapse = ","),
                                                         character(1)), sep = " = ", collapse = "; "), "\n")
  cat("Original data: ", x$missing$n, " rows, ", x$missing$p, " columns, ", x$missing$complete_cases,
      sprintf(" complete cases (%.1f%%)\n", 100 * x$missing$complete_case_prop), sep = "")
  cat("\nImputed variables:\n")
  pm <- x$predictors
  d <- as.data.frame(x$methods)
  # one line per variable, predictors wrapped under it: a predictors column made the
  # table wider than the console and print.data.frame() split it into blocks
  pr <- vapply(d$variable, function(v) {
    if (!v %in% rownames(pm)) return("?")
    p <- colnames(pm)[pm[v, ] != 0]
    if (length(p) == ncol(pm) - 1) "all others" else if (!length(p)) "none" else paste(p, collapse = ", ")
  }, character(1))
  head <- sprintf(paste0("  %-", max(nchar(d$variable), 8), "s %-12s %s"), d$variable, d$method,
                  paste(d$n_missing, "missing"))
  for (i in seq_len(nrow(d))) {
    cat(head[i], "\n", sep = "")
    cat(strwrap(paste("predictors:", pr[i]), width = getOption("width") - 4, indent = 4, exdent = 8), sep = "\n")
  }
  if (length(x$visit)) cat("\nVisit sequence:", paste(x$visit, collapse = " -> "), "\n")
  if (length(x$passive)) cat("Passive:", paste(names(x$passive), vapply(x$passive, function(f)
    paste(deparse(f), collapse = ""), character(1)), sep = " = ", collapse = "; "), "\n")
  if (x$n_where > 0) cat("Overimputed observed cells (where):", x$n_where, "\n")
  invisible(x)
}

#' @export
describe.mimar_evaluation <- function(x, ...) x$summary

#' @export
describe.mimar_pool <- function(x, ...) x$pooled

#' @export
plot.mimar_imputation_description <- function(x, ...) plot(x$missing, ...)
