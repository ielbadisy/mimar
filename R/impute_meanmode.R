# Starting values of the cells to impute `wh` (named list of logical vectors):
# random draws of the observed values of each variable ("random", as mice,
# dispersed across chains) or its median / mode ("meanmode", common to all).
.start_values <- function(x, wh, init = "random") {
  for (v in names(wh)) {
    obs <- x[[v]][!is.na(x[[v]])]
    if (!any(wh[[v]]) || !length(obs)) next
    x[[v]][wh[[v]]] <- if (init == "random") obs[sample.int(length(obs), sum(wh[[v]]), replace = TRUE)] else
      .simple_fill_value(x[[v]])
  }
  x
}
