# Where the identifying variation lives ------------------------------------------
#
# beta_x = sum_i omega_i x~_i y~_i / sum_j omega_j x~_j^2
#        = sum_i w_i (y~_i / x~_i),  w_i = omega_i x~_i^2 / sum_j omega_j x~_j^2.
# w_i are the implicit regression weights (Aronow & Samii 2016) = ididvar's
# identifying-variation weights; they sum to 1.

#' Identifying weight of each observation
#'
#' The share of the coefficient on `x` that rests on each observation:
#' `omega * xt^2 / sum(omega * xt^2)`, where `xt` is `x` after the fixed effects,
#' controls and other variables of interest, and `omega` the regression weights. The
#' coefficient is the weighted average, with these weights, of each observation's
#' slope `yt / xt` (Aronow and Samii 2016).
#'
#' @param fit A fit from [fevar()] (a fixest model) or [fe_fit()] (a dataset and a
#'   specification). A fixest model also works: `fevar()` is run on it first.
#' @param x Variable of interest: a coefficient name as in `coef(model)` for a
#'   `fevar()` fit, or one of the specification's `x` for an `fe_fit()` fit. Default:
#'   the first.
#' @return A numeric vector, one weight per observation of the estimation sample,
#'   summing to 1.
#' @seealso [weight_summary()], [weight_by_group()], [plot_lorenz()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' w <- id_weights(f)
#' sum(w)
id_weights <- function(fit, x = NULL) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  xt <- fit$fwl[[x]]$xt
  num <- if (is.null(fit$w)) xt^2 else fit$w * xt^2
  tot <- sum(num)
  if (!is.finite(tot) || tot <= 0) return(rep(0, length(xt)))
  num / tot
}

#' How concentrated the identifying weights are
#'
#' How many observations effectively identify the coefficient, and how few hold most
#' of the weight ([id_weights()]).
#'
#' @inheritParams id_weights
#' @return A one-row data frame: `n`; `eff_n`, the effective number of observations
#'   (1 / sum of squared weights); `eff_share` = `eff_n / n`; `max_share`, the largest
#'   single weight; `n50`, `n80`, `n90`, the fewest observations that hold 50, 80 and
#'   90 percent of the weight; `n_zero`, observations with no identifying variation;
#'   `absorbed`, `TRUE` if none is left.
#' @seealso [plot_lorenz()], [weight_by_group()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' weight_summary(f)
weight_summary <- function(fit, x = NULL) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  w <- id_weights(fit, x)
  n <- length(w)
  xt <- fit$fwl[[x]]$xt
  n_zero <- sum(abs(xt) <= zero_tol(fit$data[[x]], fit$w))
  if (all(w == 0)) {
    return(data.frame(n = n, eff_n = 0, eff_share = 0, max_share = NA_real_, n50 = NA_integer_,
                      n80 = NA_integer_, n90 = NA_integer_, n_zero = n, absorbed = TRUE))
  }
  ws <- sort(w, decreasing = TRUE)
  cs <- cumsum(ws)
  nq <- function(p) which(cs >= p - 1e-12)[1]
  eff <- 1 / sum(w^2)
  data.frame(n = n, eff_n = eff, eff_share = eff / n, max_share = ws[1],
             n50 = nq(0.5), n80 = nq(0.8), n90 = nq(0.9), n_zero = n_zero, absorbed = FALSE)
}

#' Share of the weight held by the top share of observations
#'
#' The data behind [plot_lorenz()]: observations sorted by identifying weight, and the
#' share of the weight the top ones hold.
#'
#' @inheritParams id_weights
#' @param max_points Most points returned (the curve is thinned for large samples).
#' @return A data frame: `obs_share` (top share of observations) and `weight_share`
#'   (share of the weight they hold).
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' head(lorenz_curve(f))
lorenz_curve <- function(fit, x = NULL, max_points = 1000) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  w <- id_weights(fit, x)
  n <- length(w)
  ws <- sort(w, decreasing = TRUE)
  cs <- cumsum(ws)
  idx <- unique(round(seq(1, n, length.out = min(n, max_points))))
  data.frame(obs_share = c(0, idx / n), weight_share = c(0, cs[idx]))
}

#' Identifying weight held by each group
#'
#' Sums the identifying weights by group and compares each group's weight with its
#' share of observations: a group with far more weight than observations carries the
#' estimate.
#'
#' @inheritParams id_weights
#' @param group What to group by: a column (`"region"`), several columns for their
#'   combinations (`c("region", "year")`, `"region^year"` or `~region^year`), a
#'   fixed-effect term (`"id[year]"` groups by id), or a vector of values, one per
#'   data row or one per observation of the estimation sample.
#' @param name What to call the groups in plots: `"firm"`, or `c("firm", "firms")`.
#' @return A data frame sorted by weight: `group`, `weight`, `n`, `share_obs`,
#'   `weight_per_obs_ratio`. Rows with a missing group value are summed in a last row,
#'   `"(missing)"`. Attributes: `eff_groups` (effective number of groups), `n_groups`,
#'   `n_missing`.
#' @seealso [plot_weight_by_group()], [influence_table()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' head(weight_by_group(f, group = "id"))
weight_by_group <- function(fit, x = NULL, group, name = NULL) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  if (missing(group) || is.null(group)) stop("group is needed: a column, e.g. group = \"product\".", call. = FALSE)
  w <- id_weights(fit, x)
  ks <- resolve_group(fit, group, name)
  W <- numeric(ks$G)
  s <- rowsum(w, ks$key)
  W[as.integer(rownames(s))] <- s[, 1]
  is_miss <- ks$n_missing > 0 & seq_len(ks$G) == ks$G
  out <- data.frame(group = ks$labels, weight = W, n = tabulate(ks$key, ks$G), stringsAsFactors = FALSE)
  out$share_obs <- out$n / sum(out$n)
  out$weight_per_obs_ratio <- out$weight / out$share_obs
  Wg <- W[!is_miss]
  out <- out[order(is_miss, -W), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "eff_groups") <- if (sum(Wg) > 0) sum(Wg)^2 / sum(Wg^2) else 0
  attr(out, "n_groups") <- sum(!is_miss)
  attr(out, "n_missing") <- ks$n_missing
  attr(out, "group_title") <- ks$title
  out
}

# Expand variables for a balance table: numerics as-is, categoricals as dummies.
expand_balance_vars <- function(d, vars, max_levels = 12) {
  out <- list()
  for (v in vars) {
    col <- d[[v]]
    if (is.numeric(col) || is.logical(col)) {
      out[[v]] <- as.numeric(col)
    } else {
      tab <- sort(table(col), decreasing = TRUE)
      for (lev in head(names(tab), max_levels)) out[[paste0(v, " = ", lev)]] <- as.numeric(col == lev)
    }
  }
  out
}

#' Whom the estimate speaks for
#'
#' Compares the means of other variables in the estimation sample (nominal) with their
#' means under the identifying weights (implicit). Large differences mean that the
#' coefficient describes a different population than the sample. With `term`, also the
#' means where `x` varies within the groups and where it does not (Miller, Shenhav
#' and Grosz 2023).
#'
#' @inheritParams id_weights
#' @param vars Columns to compare: numeric, or categorical (one row per category, up
#'   to 12).
#' @param term A fixed-effect term, e.g. `"id"`: adds the means among switchers
#'   (groups in which `x` varies) and non-switchers.
#' @return A data frame: `variable`, `nominal`, `implicit`, `std_diff` (the difference
#'   in standard deviations), and with `term` also `switchers` and `non_switchers`.
#' @seealso [switcher_table()], [id_weights()]
#' @examples
#' d <- demo_data("sim_concentrated")
#' f <- fe_fit(d, fe_spec(x = "fert", y = "yield", fe = c("hh", "year")))
#' balance_table(f, vars = c("hh_size", "region"), term = "hh")
balance_table <- function(fit, x = NULL, vars, term = NULL) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  w <- id_weights(fit, x)
  # Nominal means: the regression weights (the prior weights for a GLM, not its
  # working weights).
  om <- (if ("w_nominal" %in% names(fit)) fit$w_nominal else fit$w) %||% rep(1, length(w))
  sw <- if (!is.null(term)) switcher_flag(fit, x, term) else NULL
  z <- expand_balance_vars(fit_frame(fit, vars), vars)
  rows <- lapply(names(z), function(nm) {
    v <- z[[nm]]
    ok <- !is.na(v)
    nominal <- sum(om[ok] * v[ok]) / sum(om[ok])
    sdn <- sqrt(sum(om[ok] * (v[ok] - nominal)^2) / sum(om[ok]))
    implicit <- if (sum(w[ok]) > 0) sum(w[ok] * v[ok]) / sum(w[ok]) else NA_real_
    r <- data.frame(variable = nm, nominal = nominal, implicit = implicit,
                    std_diff = if (sdn > 0) (implicit - nominal) / sdn else NA_real_,
                    stringsAsFactors = FALSE)
    if (!is.null(sw)) {
      a <- ok & sw
      b <- ok & !sw
      r$switchers <- if (any(a)) sum(om[a] * v[a]) / sum(om[a]) else NA_real_
      r$non_switchers <- if (any(b)) sum(om[b] * v[b]) / sum(om[b]) else NA_real_
    }
    r
  })
  do.call(rbind, rows)
}
