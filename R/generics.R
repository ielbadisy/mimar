#' Describe missing data and mimar objects
#'
#' `describe()` summarizes missingness for data frames and returns compact
#' summaries for `mimar` objects.
#'
#' For a data matrix \eqn{X \in R^{n \times p}}, missingness is represented by
#' the indicator
#' \deqn{R_{ij} = I(X_{ij}\ \text{is missing}),}
#' where \eqn{i} indexes rows and \eqn{j} indexes variables. The variable-level
#' missingness proportion reported by `describe()` is
#' \deqn{\hat{\pi}_j = n^{-1}\sum_{i=1}^n R_{ij}.}
#' Row summaries use \eqn{p^{-1}\sum_{j=1}^p R_{ij}}, and missingness patterns
#' are the unique row vectors of \eqn{R}. The pattern strings in `$pattern`
#' therefore code 1 = missing and 0 = observed, the opposite of the response
#' indicator (1 = observed) used in most multiple-imputation texts; set
#' `coding = "observed"` for that convention. The print method states the
#' coding.
#'
#' On a `mimar_imputation`, `describe()` describes the imputation itself rather
#' than a completed data set: the number of imputations `m`, the iterations
#' `maxit`, the imputer, the method used for each imputed variable, the
#' predictor matrix (rows: imputed variables; columns: predictors; 1 = used),
#' the other settings (seed, donors, learner hyperparameters) and the
#' missing-data description of the original incomplete data (`$missing`, a
#' `mimar_missing` object). It returns a `mimar_imputation_description`.
#' Use `describe(complete(x, 1))` to describe a completed data set.
#'
#' @param x An object to describe.
#' @param ... Passed to methods.
#' @return A mimar S3 object.
#' @export
describe <- function(x, ...) UseMethod("describe")

#' Artificially introduce missing data
#'
#' `ampute()` creates benchmark data by adding missing values under MCAR, MAR,
#' or MNAR mechanisms. The returned object keeps the original data, amputated
#' data, and masks for original, added, and total missingness.
#'
#' For each target variable \eqn{X_j}, observed cells are removed by drawing
#' \deqn{A_{ij} \sim \mathrm{Bernoulli}(p_i)}
#' and setting \eqn{X_{ij}} to missing when \eqn{A_{ij}=1}. For MCAR,
#' \eqn{p_i = \pi}, where \eqn{\pi} is `prop`. For MAR and MNAR,
#' probabilities follow a logistic model on a standardised score \eqn{s_i}:
#' \deqn{p_i = \mathrm{logit}^{-1}(\alpha + \beta s_i),}
#' where \eqn{\beta} is `strength` (default 1) and \eqn{\alpha} is calibrated
#' so that the average probability is `prop`. Larger \eqn{\beta} makes
#' missingness depend more strongly on the score; \eqn{\beta = 0} gives MCAR.
#'
#' For MAR, \eqn{s_i} is built from the `by` variables: each is standardised
#' (factors through their integer codes, missing values set to the median), the
#' row mean is taken, and `direction` maps it to \eqn{s_i} (`"right"`: the mean
#' itself, so high values are more often missing; `"left"`: its negative;
#' `"both"`: its absolute value). The default for MAR is `"right"`.
#'
#' For MNAR, \eqn{s_i} is derived from the target variable itself. Numeric
#' targets are standardised and `direction` selects high values, low values, or
#' both tails (default `"both"`). Factor targets use minus the frequency of the
#' level, standardised, so rarer levels are more often missing; `direction` does
#' not apply to them.
#'
#' The design resembles the logistic mechanisms of `mice::ampute()` (types
#' `"RIGHT"`, `"LEFT"` and `"TAIL"` match `direction`), but `ampute()` removes
#' cells variable by variable, independently given the scores, rather than
#' assigning whole missing-data patterns, and calibrates the intercept instead
#' of using fixed shifts.
#'
#' @param x A data frame.
#' @param ... Passed to methods.
#' @return A `mimar_amputation` object.
#' @export
ampute <- function(x, ...) UseMethod("ampute")

#' Impute missing data
#'
#' `impute()` performs single or multiple imputation through a chained update
#' procedure owned by `mimar`. The default `imputer = "pmm"` uses predictive
#' mean matching. A named imputer such as `"naive"`, `"rf"`, `"xgboost"`,
#' `"knn"`, or `"glmnet"` can also be supplied to use that learner for every
#' incomplete variable it supports. The returned
#' object keeps completed datasets first; use `complete()` to extract one
#' completed dataset, all completed datasets, or a stacked long data frame.
#'
#' Hyperparameters for learner-backed imputers can be supplied through the
#' `imputer()` specification or directly through `...` when calling `impute()`.
#' For donor-based imputers, `donors` controls the donor pool used by `"pmm"`,
#' `"spmm"`, `"knn"`, and `"hotdeck"`.
#'
#' Let \eqn{X_j} be an incomplete variable and \eqn{X_{-j}} all remaining
#' variables. At each iteration, `mimar` fits an imputer learner on observed rows
#' \deqn{\hat f_j: X_{-j}^{obs} \rightarrow X_j^{obs}}
#' and predicts missing cells \eqn{X_j^{mis}} from \eqn{X_{-j}^{mis}}. This is
#' repeated across incomplete variables for `maxit` iterations and across
#' \eqn{m} independent completed data sets. The algorithm is intentionally
#' learner-agnostic: each imputer is constructed with `imputer()`, trained with
#' `fitimputer()`, and used through `predict()`.
#'
#' A single imputer is applied to all incomplete variables it supports; a
#' named vector or list sets one imputer per variable (as `method` in
#' `mice::mice()`), `predictors` restricts the imputation model of each
#' variable (as `predictorMatrix`), and `visit` sets the order of the updates
#' within an iteration (default: incomplete variables in column order).
#' `passive` defines variables as functions of others, recomputed in the
#' chain (passive imputation).
#' `where` selects the cells to impute, so observed cells can be overimputed.
#' Each chain starts from random draws of the observed values (`init`), and
#' [rhat()] measures convergence on the stored trace.
#' Use `imputerregistry()` to inspect target-type compatibility.
#'
#' Type compatibility replaces a requested imputer that does not fit the
#' variable type: `"mean"`, `"median"`, `"norm"`, `"pmm"` and `"spmm"` on a
#' factor, character or logical variable become `"logreg"` (two levels) or
#' `"polyreg"` (more levels); `"mode"` on a numeric variable becomes
#' `"median"`; `"logreg"`/`"polyreg"` on a numeric variable become `"pmm"`,
#' and swap with each other by the number of levels. The method run is stored
#' in `variable_methods`, and `print()` names the requested imputer next to it
#' (e.g. `sex (logreg, for mean)`).
#'
#' The constant imputers `"mean"`, `"median"`, `"mode"` and `"naive"`
#' (median for numeric, mode for categorical variables) are computed on all
#' observed values of the variable, without bootstrap, so all `m` imputations
#' carry the same values (as `mice.impute.mean()`); they are single
#' imputation methods and `stochastic` is `FALSE` when only they are used.
#' The other learners are fitted on a bootstrap sample of the observed rows,
#' except `"norm"`, `"pmm"` and `"spmm"`, which draw their parameters from the
#' posterior.
#'
#' `"spmm"` is single-step predictive mean matching: a variable imputed by
#' `"spmm"` is updated in the first iteration only. When every imputed
#' variable uses `"spmm"`, `maxit` is set to 1 (stored in the result), so the
#' trace has one row per variable and imputation.
#' Learner-backed methods are supervised stochastic update rules inside the
#' chained workflow; inspect diagnostics and downstream sensitivity rather than
#' treating any single learner as a guarantee of proper uncertainty
#' quantification.
#'
#' Warnings raised inside single fits (a learner falling back to the median
#' or mode, `hotdeck` rows without a donor in their cell) are collected over
#' all imputations and iterations and issued once per message and variable,
#' with the number of fits affected and of rows per fit.
#'
#' @param x A data frame or `mimar_amputation` object.
#' @param m Number of completed data sets to generate.
#' @param imputer Imputer name or a `mimar_imputer` specification.
#' @param maxit Number of chained-equation iterations.
#' @param seed Optional random seed.
#' @param donors Number of candidate donors used by donor-based imputers.
#' @param ncore Number of CPU cores used to run completed datasets in
#'   parallel. The default, `1`, runs sequentially. Values greater than one are
#'   passed to `functionals::fmap()` as `ncores`.
#' @param verbose Logical; if `TRUE`, print an informative progress log for the
#'   chained-imputation workflow. The default, `FALSE`, runs silently.
#' @param ... Passed to methods.
#' @return A `mimar_imputation` object.
#' @export
impute <- function(x, m = 5, imputer = "pmm", maxit = 5, seed = NULL,
                   donors = 5, ncore = 1, verbose = FALSE, ...) UseMethod("impute")

#' Extract completed imputed data
#'
#' `complete()` extracts completed data sets from imputation objects. For
#' `mimar_imputation` objects, use `complete(x)` or `complete(x, 1)` for one
#' completed data set, `complete(x, "all")` for all completed data sets, and
#' `complete(x, "long")` for a stacked long data frame.
#'
#' @param x An object containing completed data.
#' @param ... Passed to methods.
#' @return A data frame or list of data frames.
#' @export
complete <- function(x, ...) UseMethod("complete")

#' Build an imputer learner
#'
#' `imputer()` constructs a standalone learner descriptor used by the chained
#' imputation engine. All imputers expose the same standard lifecycle:
#'
#' \enumerate{
#'   \item construct with `imputer(method)`;
#'   \item fit on observed rows with `fitimputer(object, x, y)`;
#'   \item impute new rows with `predict(fitted, newdata)`.
#' }
#'
#' Native learners implemented in `mimar` include `"mean"`, `"median"`,
#' `"mode"`, `"naive"`, `"norm"`, `"pmm"`, `"spmm"`, `"logreg"`, `"polyreg"`,
#' `"knn"`, and `"hotdeck"`. Learner-backed imputers such as `"rf"`,
#' `"ranger"`, `"xgboost"`, `"svm"`, `"bart"`, `"nbayes"`, `"cart"`, `"rpart"`,
#' `"glmnet"`, `"fastgbm"`, `"densemlp"`, `"famd"`, and `"missknn"` are called
#' directly through their original packages installed with `mimar`.
#' Additional arguments supplied to `imputer()` are
#' retained as hyperparameters and used by `impute()` and `fitimputer()`.
#' The `"superlearner"` imputer, also available as `"sl"`, cross-validates a
#' candidate imputer library on observed cells and combines candidates using
#' non-negative loss-based weights.
#'
#' Compatibility with target types is explicit. If an imputer does not support a
#' numeric, binary, or multiclass target, `mimar` stops with an error rather than
#' silently falling back to another method.
#'
#' @param method Imputer method name.
#' @param ... Passed to the imputer constructor.
#' @return A `mimar_imputer` object.
#' @export
imputer <- function(method, ...) UseMethod("imputer")

#' Assess imputation quality
#'
#' `assess()` compares imputed values with known truth when an amputation
#' object is available. Numeric targets are summarized with errors such as
#' \deqn{e_{ij} = \tilde X_{ij} - X_{ij},}
#' and the normalized root mean squared error over the scored cells
#' \eqn{\mathcal M_j},
#' \deqn{\mathrm{NRMSE}_j = \left\{\frac{|\mathcal M_j|^{-1}\sum_{i \in \mathcal M_j}
#'   e_{ij}^2}{\widehat{\mathrm{Var}}(X_{ij} : i \in \mathcal M_j)}\right\}^{1/2},}
#' where the variance is the sample variance of the true values in the scored
#' cells, as in Stekhoven and Buhlmann (2012, p. 113) and `missForest::nrmse()`
#' applied to one variable. `nrmse = "column"` divides instead by the variance of
#' the whole true column (all rows), the definition of earlier mimar versions.
#' Categorical targets are summarized with the proportion of falsely
#' classified cells (`pfc`), agreement and balanced accuracy across classes.
#' When no truth is available, `assess()` reports diagnostics that can be
#' computed from the imputed data alone. Distribution, variability, and
#' recovery summaries are computed across all completed data sets. Recovery
#' metrics are computed in each completed data set separately (kept in
#' `recovery_by_imputation`) and `recovery` reports their mean over the
#' \eqn{m} imputations; they are not computed on an averaged imputation.
#'
#' Truth is taken from the amputation stored in the imputation object, or from
#' the `truth` argument of the methods: either a `mimar_amputation` object (its
#' added mask defines the scored cells) or the complete data as a data frame
#' (every cell missing in the imputed data and known in `truth` is scored).
#' Completed data from other imputers, such as the list of data frames returned
#' by `missknn::missknn(m >= 2)` or a single completed data frame, are accepted
#' too; pass the incomplete data as `data` unless `truth` is an amputation
#' object, whose amputed data is then used.
#'
#' @param x A `mimar_imputation` or `mimar_amputation` object, a list of
#'   completed data frames (for example class `mimar_mi`), or one completed
#'   data frame.
#' @param ... Passed to methods: `truth` (a `mimar_amputation` object or the
#'   complete data), `nrmse` (`"scored"`, the default, or `"column"`: the
#'   variance that scales the NRMSE, see Details) and, for lists and data
#'   frames, `data` (the incomplete data that was imputed).
#' @return A `mimar_evaluation` object.
#' @references Stekhoven DJ, Buhlmann P. MissForest: non-parametric missing
#'   value imputation for mixed-type data. Bioinformatics. 2012;28(1):112-118.
#' @examples
#' amp <- ampute(airquality[c("Ozone", "Wind", "Temp")], prop = 0.2, seed = 1)
#' assess(impute(amp, m = 2, seed = 1))
#' @export
assess <- function(x, ...) UseMethod("assess")

#' Pool post-fit quantities across imputations
#'
#' `pool()` combines post-fit quantities estimated separately on each completed
#' data set. The object being pooled is a quantity: a scalar, vector, matrix,
#' array, model coefficient, survival probability, metric, or other estimate of
#' interest. A data frame is only a convenient tabular adapter for tidy scalar
#' estimates; it is not the statistical target being pooled.
#'
#' For a scalar quantity with estimates \eqn{Q_1,\ldots,Q_m} and complete-data
#' variances \eqn{U_1,\ldots,U_m}, Rubin rules are
#' \deqn{\bar Q = m^{-1}\sum_{k=1}^m Q_k,}
#' \deqn{\bar U = m^{-1}\sum_{k=1}^m U_k,}
#' \deqn{B = (m-1)^{-1}\sum_{k=1}^m (Q_k-\bar Q)^2,}
#' and total variance is
#' \deqn{T = \bar U + (1 + m^{-1})B.}
#' The reported standard error is \eqn{\sqrt{T}}. Confidence intervals use a
#' \eqn{t} reference distribution with
#' \deqn{\nu = (m-1)\left(1 + r^{-1}\right)^2,\quad
#' r = \frac{(1 + m^{-1})B}{\bar U}.}
#'
#' For a vector quantity, pass `x` as a list of numeric vectors and `covariance`
#' as a list of complete-data covariance matrices. Rubin's matrix form is then
#' used: \eqn{\bar Q} is a vector and \eqn{T = \bar U + (1 + m^{-1})B} is the
#' pooled covariance matrix. For matrices or arrays, pass a list of same-shaped
#' quantities. Unless a joint covariance structure is supplied through a vector
#' input, these are pooled element by element, which is appropriate for grids of
#' scalar estimands such as survival probabilities at several times and
#' covariate profiles. For survival-probability matrices, `poolsurvmat()`
#' applies the complementary log-log transform and back-transform automatically.
#'
#' Degrees of freedom. Without `dfcom`, `pool()` uses the Rubin (1987)
#' degrees of freedom \eqn{\nu} above, which assume a large complete-data
#' sample and can be far larger than the sample allows (with few rows they may
#' exceed \eqn{n}). Supply `dfcom`, the complete-data degrees of freedom
#' (for example \eqn{n - p} for a regression coefficient), to use the
#' Barnard-Rubin (1999) degrees of freedom, which never exceed `dfcom`. The
#' model-pooling helpers [poollm()], [poolglm()] and [poolsurvreg()] take
#' `dfcom` from `df.residual()` of the first fit and so use Barnard-Rubin;
#' [poolcoxph()] and [poolclogit()] use the number of events minus the number
#' of coefficients, and [poolpanglm()] the number of clusters minus one (see
#' its help). Pooling a derived quantity with
#' `pool()` therefore gives wider intervals than the helpers only when `dfcom`
#' is passed.
#'
#' Some metrics do not have reliable complete-data variance estimates or do not
#' satisfy approximate normality. Following Marshall et al. (2009), who report
#' such quantities as medians with interquartile ranges and ranges rather than
#' as intervals, `pool()` reports robust summaries by default when no variance
#' is supplied: the median (`estimate`), the quartiles `q25` and `q75` with
#' their difference `iqr`, and `min`, `max` and `range` across imputations.
#' These describe between-imputation spread only, so the robust rule returns no
#' `conf.low` or `conf.high`. Use `rule = "mean"` to request a mean and
#' between-imputation standard error for such metrics.
#'
#' Under Rubin pooling the `$pooled` table also reports, per quantity, the
#' relative increase in variance \eqn{r = (1 + m^{-1})B/\bar U}, the
#' proportion of total variance due to missingness
#' \eqn{\lambda = (1 + m^{-1})B/T}, and the fraction of missing information
#' \eqn{\gamma = \{r + 2/(\nu + 3)\}/(1 + r)} (`fmi`), where \eqn{\nu} is the
#' reported `df` (Rubin 1987 or Barnard-Rubin 1999). These match the `riv`,
#' `lambda` and `fmi` columns of `mice::pool()` for the same `df`. The
#' model-pooling helpers ([poollm()], [poolglm()], [poolcoxph()],
#' [poolclogit()], [poolsurvreg()], [poolpanglm()]) carry the same columns in
#' their `$pooled` element.
#'
#' @examples
#' pool(c(0.10, 0.11, 0.09), std.error = c(0.04, 0.05, 0.04), name = "age")
#'
#' betas <- list(c(age = 0.10, bmi = 0.30),
#'               c(age = 0.11, bmi = 0.32),
#'               c(age = 0.09, bmi = 0.29))
#' covs <- list(diag(c(0.04, 0.08)^2),
#'              diag(c(0.05, 0.09)^2),
#'              diag(c(0.04, 0.08)^2))
#' pool(betas, covariance = covs)
#'
#' # C-index with standard errors: pool on the logit scale
#' pool(c(0.71, 0.74, 0.69), std.error = c(0.020, 0.021, 0.019),
#'      transform = "logit", name = "cindex")
#'
#' @references Marshall A, Altman DG, Holder RL, Royston P. Combining estimates
#'   of interest in prognostic modelling studies after multiple imputation:
#'   current practice and guidelines. BMC Medical Research Methodology. 2009;9:57.
#'
#' @param x Quantity estimates across imputations. Use a numeric vector for one
#'   scalar quantity, a list for scalar/vector/matrix/array quantities, a matrix
#'   with imputations in rows and quantities in columns, or a data frame as a
#'   tabular adapter for tidy scalar estimates.
#' @param ... Passed to methods.
#' @return A `mimar_pool` object.
#' @export
pool <- function(x, ...) UseMethod("pool")
