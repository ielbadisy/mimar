#' @export
print.mimar_missing <- function(x, ...) {
  cat("mimar missing-data description\n")
  cat("Rows:", x$n, " Columns:", x$p, "\n")
  cat("Complete cases:", x$complete_cases, sprintf("(%.1f%%)\n", 100 * x$complete_case_prop))
  cat("Patterns:", nrow(x$pattern), if (identical(x$coding, "observed")) "(1 = observed, 0 = missing)\n"
      else "(1 = missing, 0 = observed)\n")
  invisible(x)
}

#' @export
summary.mimar_missing <- function(object, ...) object$variable_summary

#' @export
print.mimar_amputation <- function(x, ...) {
  cat("mimar amputation\n")
  cat("Mechanism:", x$mechanism, " Added missing cells:", sum(x$mask_added), "\n")
  invisible(x)
}

#' @export
summary.mimar_amputation <- function(object, ...) {
  .as_dt(data.frame(variable = names(object$data), original = colSums(object$mask_original),
                        added = colSums(object$mask_added), total = colSums(object$mask_total), row.names = NULL))
}

#' @export
print.mimar_imputation <- function(x, ...) {
  cat("mimar imputation\n")
  overview <- .imputation_overview(x)
  imputed <- .imputation_variable_summary(x)
  vars <- imputed$variable[imputed$n_missing_before > 0]
  cat("Completed datasets:", x$m, "\n")
  cat("Rows x columns:", overview$rows, "x", overview$columns, "\n")
  cat("Imputer:", x$imputer, " maxit:", x$maxit, " ncore:", x$ncore %||% 1L,
      " stochastic:", x$stochastic, "\n")
  cat("Missing cells imputed:", overview$total_imputed, "/", overview$total_missing_before, "\n")
  if (length(vars)) {
    vm <- x$variable_methods[vars] %||% stats::setNames(rep("", length(vars)), vars)
    skip <- vars[vm[vars] %in% ""]
    if (is.null(x$variable_methods)) skip <- character()
    vars <- setdiff(vars, skip)
    # name the requested imputer when type compatibility replaced it (e.g. mean on a factor)
    req <- vapply(vars, function(v) x$imputer_specs[[v]]$method %||% vm[[v]], character(1))
    lab <- ifelse(req == vm[vars], vm[vars], paste0(vm[vars], ", for ", req))
    cat("Variables imputed:", paste0(vars, if (!is.null(x$variable_methods)) paste0(" (", lab, ")"),
                                     collapse = ", "), "\n")
    if (length(skip)) cat("Not imputed:", paste(skip, collapse = ", "), "\n")
  } else {
    cat("Variables imputed: none\n")
  }
  if (!is.null(x$where)) {
    cat("Cells in `where`:", sum(x$where), " observed cells overimputed:",
        sum(x$where & !is.na(as.data.frame(x$data_original))), "\n")
  }
  r <- x$diagnostics$rhat
  if (!is.null(r) && nrow(r) && any(is.finite(r$rhat))) {
    cat(sprintf("Convergence (last %s iterations): max R-hat %.3f, max split R-hat %s; see rhat()\n",
                max(r$iterations), max(r$rhat, na.rm = TRUE),
                if (any(is.finite(r$splitrhat))) sprintf("%.3f", max(r$splitrhat, na.rm = TRUE)) else "NA"))
    if (!any(is.finite(r$splitrhat))) {
      cat("  maxit =", x$maxit, "is too short for a split R-hat (needs 8 iterations after the first, maxit >= 9)\n")
    }
  }
  cat("Use complete(x) to extract completed data.\n")
  if (x$m == 1) {
    cat("\nCompleted data preview:\n")
    print(utils::head(x$data, 6))
  }
  invisible(x)
}

#' @export
summary.mimar_imputation <- function(object, ...) {
  out <- list(
    overview = .imputation_overview(object),
    variables = .imputation_variable_summary(object),
    convergence = object$diagnostics$rhat,
    diagnostics = object$diagnostics
  )
  class(out) <- c("summary_mimar_imputation", "list")
  out
}

#' @export
print.summary_mimar_imputation <- function(x, ...) {
  cat("mimar imputation summary\n")
  print(x$overview)
  cat("\nVariables:\n")
  print(x$variables)
  if (!is.null(x$convergence) && nrow(x$convergence)) {
    cat("\nConvergence (R-hat of chain mean and sd):\n")
    print(x$convergence)
  }
  invisible(x)
}

#' @export
print.mimar_evaluation <- function(x, ...) {
  cat("mimar imputation evaluation\n")
  if (!is.null(x$summary)) print(x$summary)
  invisible(x)
}

#' @export
summary.mimar_evaluation <- function(object, ...) object$summary

#' @export
print.mimar_pool <- function(x, ...) {
  cat("mimar pooled results\n")
  print(x$pooled)
  invisible(x)
}

#' @export
summary.mimar_pool <- function(object, ...) object$pooled

#' @export
print.mimar_imputers <- function(x, ...) {
  cat("mimar available imputers\n")
  print(.as_dt(x))
  invisible(x)
}
