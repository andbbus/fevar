# A model from your own script ----------------------------------------------------
#
# fevar(m) takes a feols(), fepois() or feglm() model and rebuilds, on the
# model's own estimation sample (obs(m)), exactly what fixest estimated: the
# outcome and every regressor as fixest built them (model.matrix), the fixed
# effects, the weights, the offset and the standard errors. Nothing is
# re-specified by hand, so i(), log(), factor dummies, a:b and subset = all carry
# over. The result is an ordinary fevar fit: every function works on it.
#
# feols() with an offset is OLS of y - offset, so that difference is the outcome
# of the fit (a column of its own: the data's y stays what it is).
#
# Poisson and other GLMs. At convergence, beta is the weighted least-squares
# coefficient of the working response z = X beta + (y - mu) / mu.eta(eta) on X
# and the fixed effects, with working weights W = omega mu.eta(eta)^2 / V(mu)
# (omega mu for Poisson). The fixed-effect part of the linear predictor, and the
# offset, are absorbed by the residualization, so they can be left out of z.
# Residualizing with W therefore gives beta exactly as a weighted FWL slope, and
# the identifying weights, contributions and so on are those of the model at its
# estimate (a local, linearized description). Every refit re-estimates the GLM.

#' Analyse a fixest model from your own script
#'
#' Rebuilds what fixest estimated (outcome, regressors, fixed effects, weights,
#' offset, standard errors) on the model's own sample, so that every fevar function
#' can describe the identifying variation of its coefficients. Start here.
#'
#' @details
#' The outcome and regressors are taken as fixest built them (`model.matrix()`), so
#' `i()`, `log()`, factor dummies, `a:b` and `subset =` carry over. `fevar()` checks
#' that it gets the model's coefficient and standard error back, and warns if not
#' (most often fixed effects that did not converge: re-estimate with
#' `fixef.tol = 1e-10`). For `fepois()` and `feglm()` models the analysis uses the
#' working response and working weights at the estimate, and every refit
#' re-estimates the model itself. For a `feols()` model with an offset, the outcome
#' analysed is y minus the offset. Not supported: IV, `fenegbin()`, and a whole
#' multiple estimation (pass one model, e.g. `m[[2]]`).
#'
#' @param model A `feols()`, `fepois()` or `feglm()` model (one estimation).
#' @param x Coefficient(s) to analyse, named as in `coef(model)`. Default: the first.
#' @param data The data the model was estimated on. Default: found from the model's
#'   call; pass it if that object has changed or is gone.
#' @param unit,time Optional panel id columns, used by [plot_heatmap()] and
#'   [plot_negative_weights()].
#' @param tol Convergence tolerance for the fixed effects.
#' @param max_design_gb Stop if rebuilding the regressors would need more memory than
#'   this, in GB. Moving a large categorical control into the fixed effects avoids it
#'   and leaves the coefficient on `x` unchanged.
#' @return A `fevar_fit` object, accepted by every function of the package. Printing
#'   it shows the share of variance left for each variable.
#' @seealso [weight_summary()], [influence_table()], [drop_influential()]; [fe_fit()]
#'   to start from a dataset instead.
#' @examples
#' library(fixest)
#' m <- feols(y ~ x1 | id + period, base_did, cluster = ~id)
#' f <- fevar(m)
#' f
#' weight_summary(f)
fevar <- function(model, x = NULL, data = NULL, unit = NULL, time = NULL, tol = 1e-10,
                  max_design_gb = 2) {
  m <- model
  if (inherits(m, "fixest_multi")) {
    stop("This is a multiple estimation (split, sw()/csw() or several outcomes). ",
         "Pass one model, e.g. fevar(m[[1]]).", call. = FALSE)
  }
  if (!inherits(m, "fixest")) stop("`model` must be a fixest model: feols(), fepois() or feglm().", call. = FALSE)
  if (!m$method %in% c("feols", "fepois", "feglm")) {
    stop("Supported: feols(), fepois() and feglm() models, not ", m$method, "().", call. = FALSE)
  }
  glm <- m$method != "feols"
  if (isTRUE(m$is_iv) || !is.null(m$fml_all$iv)) stop("IV models are not supported.", call. = FALSE)
  cf_all <- stats::coef(m)
  cf <- cf_all[names(cf_all) != "(Intercept)"]
  if (!length(cf)) stop("The model has no coefficients.", call. = FALSE)
  x <- unique(x %||% names(cf)[1])
  bad <- setdiff(x, names(cf))
  if (length(bad)) {
    stop("Not a coefficient of the model: ", paste(bad, collapse = ", "), ". The coefficients are: ",
         paste(utils::head(names(cf), 15), collapse = ", "), if (length(cf) > 15) ", ...", ".", call. = FALSE)
  }
  n <- stats::nobs(m)
  gb <- 8 * n * (length(cf) + 1) / 1024^3
  if (gb > max_design_gb) {
    stop(sprintf("The model has %s coefficients on %s observations: rebuilding its design takes about %.1f GB. ",
                 fmt_int(length(cf)), fmt_int(n), gb),
         "Move large categorical controls into the fixed effects (after |): the coefficient on x is the same. ",
         "Or raise max_design_gb.", call. = FALSE)
  }

  # The data and the estimation sample.
  user_data <- !is.null(data)
  if (!user_data) {
    data <- tryCatch(fixest::fixest_data(m, "original"), error = function(e) {
      stop("Could not find the model's data (", conditionMessage(e), "). Pass it with data = .", call. = FALSE)
    })
  }
  if (nrow(data) != m$nobs_origin) {
    stop(sprintf("`data` has %s rows but the model was estimated on a data set of %s rows: pass the data used in feols().",
                 fmt_int(nrow(data)), fmt_int(m$nobs_origin)), call. = FALSE)
  }
  rows <- fixest::obs(m)
  cols_of <- function(vars) {
    vars <- intersect(vars, names(data))
    structure(lapply(stats::setNames(vars, vars), function(v) data[[v]][rows]),
              class = "data.frame", row.names = c(NA_integer_, -length(rows)))
  }

  # Outcome and regressors exactly as fixest built them. Without collinearity
  # removal: a variable written twice (e.g. once more inside csw0()) is kept in
  # coef() but dropped by model.matrix()'s own removal. The coefficients' columns
  # are then picked by name (the first one when a name repeats).
  mm <- function(type) {
    if (user_data) stats::model.matrix(m, data = cols_of(all.vars(m$fml_all$linear)), type = type, collin.rm = FALSE)
    else stats::model.matrix(m, type = type, collin.rm = FALSE)
  }
  Y <- as.numeric(mm("lhs"))
  X_all <- mm("rhs")
  miss_cf <- setdiff(names(cf_all), colnames(X_all))
  if (length(Y) != n || nrow(X_all) != n || length(miss_cf)) {
    stop("Could not rebuild the model's design (", nrow(X_all), " rows for ", n, " observations",
         if (length(miss_cf)) paste0("; no column for ", paste(utils::head(miss_cf, 5), collapse = ", ")), "). ",
         "If the data changed since the model was estimated, pass data = .", call. = FALSE)
  }
  X_all <- X_all[, match(names(cf_all), colnames(X_all)), drop = FALSE]
  colnames(X_all) <- names(cf_all)
  X <- X_all[, names(cf), drop = FALSE]

  # The offset is recovered from the linear predictor: the stored one can belong to
  # another sample for models taken from a csw()/sw() list.
  has_offset <- !is.null(m$offset)
  if (glm || has_offset) {
    mu <- as.numeric(m$fitted.values)
    if (length(mu) != n || (!is.null(m$sumFE) && length(m$sumFE) != n) || (!is.null(m$weights) && length(m$weights) != n)) {
      stop("The model's fitted values do not match its ", fmt_int(n), " observations: re-estimate it as a single model.",
           call. = FALSE)
    }
  }
  off <- if (has_offset) {
    (if (glm) m$family$linkfun(mu) else mu) - drop(X_all %*% cf_all) - (m$sumFE %||% 0)
  } else NULL
  # GLM: working response and working weights at the estimate. OLS: the outcome is
  # y - offset.
  if (glm) {
    fam <- m$family
    prior <- if (!is.null(m$weights)) as.numeric(m$weights) else NULL
    wk <- glm_working(fam, Y, mu, drop(X %*% cf), prior)
  } else if (has_offset) {
    Y <- Y - off
  }
  rm(X_all)

  # Fixed effects, standard errors, weights.
  fe <- if (!is.null(m$fml_all$fixef)) parse_fe_terms(deparse1(m$fml_all$fixef[[2]])) else character()
  fe_vars <- unique(unlist(lapply(fe, term_vars)))
  vc <- m$summary_flags$vcov
  vc_vars <- if (inherits(vc, "formula")) all.vars(vc[[length(vc)]]) else character()
  ids <- c(unit, time)
  miss <- setdiff(c(fe_vars, vc_vars, ids), names(data))
  if (length(miss)) stop("Column(s) not in the data: ", paste(miss, collapse = ", "), ".", call. = FALSE)
  id_cols <- unique(c(fe_vars, vc_vars, ids))

  # Columns of the fit. Coefficient names that fixest would misread in a formula
  # ("period::3", "x1:treat", "log(z)") get safe names; the user keeps using the
  # coefficient names (spec$aliases) and sees them in tables and plots (spec$labels).
  y_name <- deparse1(m$fml_all$linear[[2]])
  public <- c(y_name, names(cf))
  ok <- make.names(public) == public & !grepl(":", public, fixed = TRUE) & !(public %in% id_cols)
  y_diff <- !glm && has_offset            # the outcome is y - offset, not the data's y
  if (y_diff) ok[1] <- FALSE
  safe <- public
  cand <- gsub(":", "_x_", gsub("::", "_", public[!ok], fixed = TRUE), fixed = TRUE)
  cand <- make.names(gsub("^_+|_+$", "", gsub("[^A-Za-z0-9_.]+", "_", cand)))
  if (y_diff) cand[1] <- paste0(cand[1], "_minus_offset")
  taken <- c(id_cols, public[ok])
  safe[!ok] <- utils::tail(make.unique(c(taken, cand), sep = "_"), length(cand))
  extra <- utils::tail(make.unique(c(taken, safe, "model_weights", paste0(safe[1], "_working"),
                                      "working_weights", "model_offset"), sep = "_"), 4)
  w_name <- if (!is.null(m$weights)) extra[1] else NULL

  cols <- c(list(as.numeric(Y)), lapply(seq_along(cf), function(j) unname(X[, j])))
  names(cols) <- safe
  rm(X)
  d <- c(cols, as.list(cols_of(id_cols)))
  if (!is.null(w_name)) d[[w_name]] <- as.numeric(m$weights)
  if (glm) {
    d[[extra[2]]] <- wk$z
    d[[extra[3]]] <- wk$W
    if (!is.null(off)) d[[extra[4]]] <- off
  }
  d <- structure(d[unique(names(d))], class = "data.frame", row.names = c(NA_integer_, -n))

  x_safe <- safe[match(x, public)]
  ctrl_safe <- setdiff(safe[-1], x_safe)
  # Controls that are plain numeric columns of the data are inspected too.
  plain <- names(cf)[names(cf) %in% names(data)]
  plain <- plain[vapply(plain, function(v) is.numeric(data[[v]]), logical(1))]
  ctrl_inspect <- setdiff(safe[match(plain, public)], x_safe)

  fixef_rm <- tryCatch(eval(m$call$fixef.rm, m$call_env), error = function(e) NULL) %||% "perfect_fit"
  model_txt <- paste(deparse1(m$fml), if (length(fe)) paste("|", paste(fe, collapse = " + ")) else "")
  if (glm) model_txt <- sprintf("%s (%s, %s link)", model_txt, fam$family, fam$link)
  # For a GLM the analysis runs on the working response, weighted by the working weights.
  spec <- fe_spec(x = x_safe, y = if (glm) extra[2] else safe[1], controls = ctrl_safe, fe = fe,
                  weights = if (glm) extra[3] else w_name,
                  unit = unit, time = time, label = paste("Your model:", trimws(model_txt)))
  spec$aliases <- stats::setNames(safe, public)
  spec$labels <- stats::setNames(public, safe)
  if (y_diff) spec$labels[[safe[1]]] <- paste(y_name, "minus offset")
  if (glm) {
    spec$labels[[extra[2]]] <- paste(y_name, "(working response)")
    spec$glm <- list(method = m$method, family = fam, y = safe[1], prior_w = w_name,
                     offset = if (!is.null(off)) extra[4] else NULL, fixef_rm = fixef_rm)
  }
  spec$model_vcov <- TRUE
  spec["vcov"] <- list(vc)                # NULL = fixest's default, as in the model
  spec["ssc"] <- list(m$summary_flags$ssc)
  spec$se_label <- "as in your model"
  spec$prepared <- TRUE

  sample <- list(
    rows = rows,
    accounting = data.frame(
      step = c("Rows in data", "Dropped by the model (missing values, subset, singletons)", "Estimation sample"),
      n = c(m$nobs_origin, m$nobs_origin - n, n)),
    fe_sizes = m$fixef_sizes, drop_singletons = !identical(fixef_rm, "none"))

  fit <- fit_core(d, spec, source = data, rows = rows, sample = sample,
                  inspect = unique(c(if (!glm) spec$y, x_safe, ctrl_inspect)), tol = tol)
  if (is.null(fit$model)) {
    # The model's standard errors could not be reproduced (e.g. Newey-West without
    # panel.id): use heteroskedasticity-robust ones for the refits.
    warning("Could not reproduce your model's standard errors; fevar uses heteroskedasticity-robust ones.",
            call. = FALSE)
    fit$spec[["vcov"]] <- "hetero"
    fit$spec$se_label <- fit$vcov_label <- "heteroskedasticity-robust"
    fit$model <- tryCatch(fit_model(fit$spec, d, fit$fe_q, fit$ctrl_q, tol = tol, vcov = "hetero",
                                    fixef.rm = "none"), error = function(e) NULL)
  }
  check_against_model(fit, m, x)
  # To re-estimate the user's own model on a subsample (drop_influential()): its
  # call, with the formula of this model (a model taken from a csw()/sw() list
  # still carries the call of the whole list).
  fit$model_call <- m$call
  fit$model_env <- m$call_env
  fit["model_fml"] <- list(single_model_formula(m))
  fit$model_coef <- cf_all
  # Descriptive (nominal) means use the prior weights, not the working weights.
  fit["w_nominal"] <- list(if (glm) (if (!is.null(w_name)) d[[w_name]] else NULL) else fit$w)
  fit
}

# Working response (without the fixed-effect part and the offset, which the
# residualization absorbs) and working weights of a GLM at fitted values mu.
glm_working <- function(fam, y, mu, xb, prior = NULL) {
  eta <- fam$linkfun(mu)
  dmu <- fam$mu.eta(eta)
  list(z = xb + (y - mu) / dmu, W = (prior %||% 1) * dmu^2 / fam$variance(mu))
}

# fevar() must reproduce the model: same coefficient (from the refit and from the
# FWL slope) and same standard error. A difference means the model's FE did not
# fully converge (fevar uses a tighter tolerance) or something was rebuilt wrongly.
check_against_model <- function(fit, m, x) {
  se_m <- tryCatch(fixest::se(m), error = function(e) NULL)
  for (k in x) {
    b_m <- unname(stats::coef(m)[k])
    s_m <- if (!is.null(se_m) && k %in% names(se_m)) unname(se_m[k]) else NA_real_
    bs <- beta_se(fit, k)
    b_f <- c(fwl_slope(fit, k), bs[["beta"]])
    scale <- if (is.finite(s_m) && s_m > 0) s_m else max(abs(b_m), 1e-12)
    dev <- max(abs(b_f - b_m)) / scale
    if (!is.finite(dev) || dev > 1e-3) {
      warning(sprintf(paste0("%s: fevar finds %s, your model %s (a difference of %s standard errors). ",
                             "Either the model's fixed effects did not fully converge (fixef.tol = %s; fevar uses %s): ",
                             "re-estimate it with fixef.tol = 1e-10 to check; or the data changed after the model ",
                             "was estimated: re-estimate it on the current data."),
                      k, fmt_num(b_f[1], 6), fmt_num(b_m, 6), fmt_num(dev, 2), format(m$fixef.tol), format(fit$tol)),
              call. = FALSE)
    }
    if (is.finite(s_m) && is.finite(bs[["se"]]) && abs(bs[["se"]] / s_m - 1) > 1e-3) {
      warning(sprintf("%s: standard error %s in fevar's refits, %s in your model.",
                      k, fmt_num(bs[["se"]], 4), fmt_num(s_m, 4)), call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Every function takes the result of fevar() / fe_fit(). A feols() model passed
# instead is converted here (with a note: doing it once is faster); anything else
# gets a clear error instead of a failure deep inside.
as_fit <- function(fit, x = NULL) {
  if (inherits(fit, "fevar_fit")) return(fit)
  if (inherits(fit, c("fixest", "fixest_multi"))) {
    message("This is a fixest model: running fevar() on it first. It takes about as long as the model, ",
            "so to do it once: f <- fevar(model), then pass f.")
    xx <- if (inherits(fit, "fixest")) intersect(x, names(stats::coef(fit))) else character()
    return(fevar(fit, x = if (length(xx)) xx else NULL))
  }
  stop("Expected the result of fevar(model) or fe_fit(), not an object of class '", class(fit)[1], "'. ",
       "For a feols() model m: f <- fevar(m); weight_summary(f).", call. = FALSE)
}

# The formula to re-estimate this one model: NULL when the call's own formula is
# fine (it keeps the user's names exactly); for a model taken from a csw()/sw()
# list or a multi-outcome call, the model's resolved formula, with fixest's
# I(x^2) wrapping undone (re-using it would give I(I(x^2))).
single_model_formula <- function(m) {
  f0 <- tryCatch(eval(m$call$fml, m$call_env), error = function(e) NULL)
  txt <- if (inherits(f0, "formula")) deparse1(f0) else ""
  multi <- !nzchar(txt) || grepl("(^|[^A-Za-z0-9._])(sw|sw0|csw|csw0|mvsw)\\(", txt) ||
    grepl("^\\s*c\\(", deparse1(f0[[2]]))
  if (!multi) return(NULL)
  lin <- gsub("I\\(([A-Za-z.][A-Za-z0-9._]*\\^[0-9.]+)\\)", "\\1", deparse1(m$fml))
  if (!is.null(m$fml_all$fixef)) lin <- paste(lin, "|", deparse1(m$fml_all$fixef[[2]]))
  stats::as.formula(lin, env = if (is.environment(m$call_env)) m$call_env else globalenv())
}
