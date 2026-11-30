# Where the identifying variation lives ------------------------------------------
#
# beta_x = sum_i omega_i x~_i y~_i / sum_j omega_j x~_j^2
#        = sum_i w_i (y~_i / x~_i),  w_i = omega_i x~_i^2 / sum_j omega_j x~_j^2.
# w_i are the implicit regression weights (Aronow & Samii 2016) = ididvar's
# identifying-variation weights; they sum to 1.

#' Identifying-variation weights for variable of interest `x` (sum to 1).
id_weights <- function(fit, x = NULL) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  xt <- fit$fwl[[x]]$xt
  num <- if (is.null(fit$w)) xt^2 else fit$w * xt^2
  tot <- sum(num)
  if (!is.finite(tot) || tot <= 0) return(rep(0, length(xt)))
  num / tot
}

#' Effective sample size and concentration of the weights.
#' eff_n = 1 / sum(w^2) (inverse Herfindahl); max_share = largest single weight;
#' n50/n80/n90 = fewest observations that hold 50/80/90% of the weight;
#' n_zero = observations with (numerically) no identifying variation.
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

#' Lorenz-type curve: share of the weight held by the top share of observations.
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

#' Sum of the weights by group: a column ("product"), several columns for their
#' combinations (c("exporter", "year") or "exporter^year"), a FE term, a one-sided
#' formula, or a vector of values (see influence_table()). Rows with a missing
#' group value are summed in the row "(missing)", last, so the weights sum to one.
#' Attributes: "eff_groups" = 1 / sum(W_g^2), the effective number of groups (the
#' missing row not counted as a group); "n_groups"; "n_missing" (rows).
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

#' Who identifies beta_x? Means of `vars` in the full estimation sample (nominal),
#' under the identifying weights (implicit), and - for a FE term - in groups with
#' and without within variation in x (Miller, Shenhav & Grosz 2023).
#' std_diff = (implicit - nominal) / SD(nominal).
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
