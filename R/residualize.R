# Residualization --------------------------------------------------------------
#
# Two different things, kept apart on purpose:
#  * "variation left"     : each variable residualized on the FE only (R_fe).
#  * "identifying variation" for beta_x : x residualized on FE + controls + the
#    other variables of interest (Frisch-Waugh-Lovell). Its squared values are the
#    implicit regression weights (Aronow & Samii 2016; ididvar).

#' Analyse a dataset with a fixed-effects specification
#'
#' Builds one estimation sample (complete rows, singletons removed) and residualizes
#' every variable on the fixed effects, and each variable of interest on the fixed
#' effects, controls and other variables of interest (Frisch-Waugh-Lovell). Use it
#' when you have no fixest model; with one, use [fevar()].
#'
#' @param data A data frame.
#' @param spec A specification from [fe_spec()].
#' @param drop_singletons Remove observations alone in a fixed-effect group,
#'   repeatedly, as fixest does.
#' @param tol Convergence tolerance for the fixed effects.
#' @return A `fevar_fit` object, accepted by every function of the package.
#' @seealso [fe_spec()], [variance_table()], [compare_specs()]
#' @examples
#' d <- demo_data("sim_concentrated")
#' f <- fe_fit(d, fe_spec(x = "fert", y = "yield", fe = c("hh", "year")))
#' f
fe_fit <- function(data, spec, drop_singletons = TRUE, tol = 1e-10) {
  data <- as.data.frame(data)
  check_spec(spec, data)
  pr <- prepare_spec(data, spec)   # interaction terms among x become columns
  data <- pr$data
  spec <- pr$spec
  s <- estimation_sample(data, spec, drop_singletons)
  # Only the columns the spec uses are copied; any other column is read from the
  # full data on demand (fit_column), so wide datasets are not duplicated.
  keep <- unique(c(spec_vars(spec, data), intersect(c(spec$unit, spec$time), names(data))))
  d <- data[s$rows, keep, drop = FALSE]
  rownames(d) <- NULL
  cols <- names(d)
  for (v in intersect(c(spec$x, spec$y), cols)) if (is.logical(d[[v]])) d[[v]] <- as.numeric(d[[v]])
  num_controls <- spec$controls[spec$controls %in% cols]
  num_controls <- num_controls[vapply(num_controls, function(v) is.numeric(d[[v]]), logical(1))]
  fit_core(d, spec, source = data, rows = s$rows, sample = s,
           inspect = unique(c(spec$y, spec$x, num_controls)), tol = tol)
}

# The fit itself, on a frame `d` that is already the estimation sample. Shared by
# fe_fit() (a dataset and a spec) and fevar() (a model from the user's script).
fit_core <- function(d, spec, source, rows, sample, inspect, tol = 1e-10) {
  cols <- names(d)
  fe_q <- quote_term(spec$fe, cols)
  ctrl_q <- quote_term(spec$controls, cols)
  w <- if (!is.null(spec$weights)) d[[spec$weights]] else NULL

  # (1) FE only
  R_fe <- resid_fit(inspect, character(), fe_q, d, spec, tol = tol)

  # (2) FWL, one fit per variable of interest
  fwl <- lapply(spec$x, function(xk) {
    lhs <- unique(c(spec$y, xk))
    rhs <- c(ctrl_q, bt(setdiff(spec$x, xk)))
    R <- resid_fit(lhs, rhs, fe_q, d, spec, tol = tol)
    list(xt = unname(R[, xk]), yt = if (!is.null(spec$y)) unname(R[, spec$y]) else NULL)
  })
  names(fwl) <- spec$x

  # (3) The regression itself (only with an outcome)
  model <- NULL
  vcov_label <- NULL
  if (!is.null(spec$y)) {
    vcov_label <- spec[["se_label"]] %||%
      (if (!is.null(spec$cluster)) paste("clustered by", spec$cluster) else "heteroskedasticity-robust")
    model <- tryCatch(fit_model(spec, d, fe_q, ctrl_q, tol = tol, vcov = spec_vcov(spec), fixef.rm = "none"),
                      error = function(e) NULL)
  }

  structure(list(spec = spec, data = d, source = source, rows = rows, sample = sample, w = w,
                 inspect = inspect, R_fe = R_fe, fwl = fwl, model = model,
                 fe_q = fe_q, ctrl_q = ctrl_q, tol = tol, vcov_label = vcov_label),
            class = "fevar_fit")
}

# The regression itself on a frame `d`: OLS, or for a GLM fit (fevar() on a
# fepois()/feglm() model) the GLM on the original outcome with the model's prior
# weights and offset.
fit_model <- function(spec, d, fe_q, ctrl_q, tol = 1e-8, vcov = NULL, fixef.rm = "singletons") {
  g <- spec$glm
  if (is.null(g)) {
    return(fit_feols(make_fml(spec$y, c(bt(spec$x), ctrl_q), fe_q), d, spec, fixef.rm = fixef.rm,
                     tol = tol, vcov = vcov))
  }
  args <- list(fml = make_fml(g$y, c(bt(spec$x), ctrl_q), fe_q), data = d, fixef.rm = g$fixef_rm,
               fixef.tol = tol, glm.tol = 1e-10, notes = FALSE, warn = FALSE)
  if (!is.null(g$prior_w)) args$weights <- one_sided(g$prior_w)
  if (!is.null(g$offset)) args$offset <- one_sided(g$offset)
  if (!is.null(vcov)) args$vcov <- vcov
  if (!is.null(spec[["ssc"]])) args$ssc <- spec[["ssc"]]
  if (g$method == "fepois") return(do.call(fixest::fepois, args))
  args$family <- g$family
  do.call(fixest::feglm, args)
}

# Standard errors of every refit: those of the user's model (fevar()), else
# clustered by spec$cluster, else heteroskedasticity-robust. NULL = fixest default.
spec_vcov <- function(spec) {
  if (isTRUE(spec[["model_vcov"]])) return(spec[["vcov"]])
  if (!is.null(spec$cluster)) one_sided(spec$cluster) else "hetero"
}

#' Print and plot fevar objects
#'
#' A fit prints the share of variance left for each variable; a specification its
#' label and variables; a [drop_influential()] result one row per step, and `plot()`
#' draws it with [plot_drops()]; a [latex_drops()] result prints its LaTeX code.
#'
#' @param x An object made by fevar.
#' @param ... For `plot()`, passed to [plot_drops()]; otherwise ignored.
#' @return `x`, invisibly; `plot()` returns a ggplot.
#' @name fevar-methods
#' @method print fevar_fit
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' print(f)
#' plot(drop_influential(f, group = "id", k = 1, candidates = 3))
print.fevar_fit <- function(x, ...) {
  cat("<fevar fit>", x$spec$label, "\n  N =", fmt_int(nrow(x$data)), "\n")
  vt <- variance_table(x)[, c("variable", "share_left_fe", "share_left_identifying", "status")]
  vt$variable <- vapply(vt$variable, function(v) var_label(x, v), character(1))
  print(vt, row.names = FALSE)
  invisible(x)
}

# A variable of interest given by the user (a coefficient name of their model, or
# a column of the fit) -> the column of the fit. NULL -> the first one.
# `any_var = TRUE` also accepts the outcome and the inspected controls.
resolve_x <- function(fit, x = NULL, any_var = FALSE) {
  if (is.null(x) || !length(x)) return(fit$spec$x[1])
  al <- fit$spec$aliases
  v <- if (!is.null(al) && x[1] %in% names(al)) unname(al[[x[1]]]) else x[1]
  ok <- if (any_var) c(fit$spec$x, fit$inspect) else fit$spec$x
  if (!v %in% ok) {
    shown <- vapply(fit$spec$x, function(k) var_label(fit, k), character(1))
    hint <- if (!is.null(al)) sprintf(' Choose it when you build the fit, e.g. fevar(m, x = c("%s", "%s")).',
                                       shown[1], x[1]) else ""
    stop(sprintf("'%s' is not a variable of interest of this fit (those are: %s).%s",
                 x[1], paste(shown, collapse = ", "), hint), call. = FALSE)
  }
  v
}

# How a column of the fit is shown: the coefficient name for fevar() fits, the
# "a × b" label for interactions, else the column name.
var_label <- function(fit, v) {
  lab <- fit$spec$labels
  if (!is.null(lab) && v %in% names(lab)) return(unname(lab[[v]]))
  xl <- x_labels(fit$spec)
  if (v %in% names(xl)) unname(xl[[v]]) else v
}

# Any column of the loaded data, on the estimation sample.
fit_column <- function(fit, v) {
  if (v %in% names(fit$data)) return(fit$data[[v]])
  if (!v %in% names(fit$source)) stop("Unknown column: ", v, call. = FALSE)
  fit$source[[v]][fit$rows]
}

# Several columns as a data.frame (estimation sample).
fit_frame <- function(fit, vars) {
  vars <- unique(vars)
  out <- lapply(vars, function(v) fit_column(fit, v))
  names(out) <- vars
  structure(out, class = "data.frame", row.names = c(NA_integer_, -length(fit$rows)))
}

#' Slope of the residualized outcome on the residualized x
#'
#' By Frisch-Waugh-Lovell this equals the regression coefficient on `x`: a quick
#' check that the fit reproduces the model.
#'
#' @inheritParams id_weights
#' @return A number; `NA` without an outcome.
#' @seealso [plot_fwl()]
#' @examples
#' m <- fixest::feols(y ~ x1 | id + period, fixest::base_did)
#' fwl_slope(fevar(m))
#' coef(m)
fwl_slope <- function(fit, x = NULL) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  f <- fit$fwl[[x]]
  if (is.null(f$yt)) return(NA_real_)
  w <- fit$w %||% 1
  den <- sum(w * f$xt^2)
  if (den <= 0) return(NA_real_)
  sum(w * f$xt * f$yt) / den
}

# Coefficient and SE of x in the fitted model (NA when x was dropped as collinear).
beta_se <- function(fit, x) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  na <- c(beta = NA_real_, se = NA_real_)
  if (is.null(fit$model)) return(na)
  ct <- tryCatch(fixest::coeftable(fit$model), error = function(e) NULL)
  if (is.null(ct)) return(na)
  key <- intersect(c(x, bt(x)), rownames(ct))
  if (!length(key)) return(na)
  c(beta = unname(ct[key[1], 1]), se = unname(ct[key[1], 2]))
}
