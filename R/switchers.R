# Switchers: groups that have within variation in x ---------------------------------

# TRUE for observations whose group (of FE `term`) has variation in x left after
# that FE term alone. For a plain FE "a": x is not constant within the group. For
# "id[t]": x is not exactly linear in t within the id.
switcher_flag <- function(fit, x, term) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  d <- fit_frame(fit, c(x, term_vars(term), fit$spec$weights))
  term_q <- quote_term(term, names(d))
  r <- resid_fit(x, character(), term_q, d, fit$spec, tol = fit$tol)[, 1]
  nz <- abs(r) > zero_tol(d[[x]], fit$w)
  g <- group_key(d, term)
  dt <- data.table::data.table(g = g, nz = nz)
  dt[, sw := any(nz), by = "g"]
  dt$sw
}

#' How many fixed-effect groups have variation in x
#'
#' For each fixed-effect term, the groups in which `x` is not fully explained by that
#' term (not constant within the group; for `id[t]`, not a straight line in `t`). Only
#' these groups identify the coefficient.
#'
#' @inheritParams id_weights
#' @return A data frame, one row per fixed-effect term: `fe_term`, `groups`,
#'   `groups_with_variation`, `share_groups`, `obs_in_those_groups`, `share_obs`.
#'   `NULL` without fixed effects.
#' @seealso [balance_table()]
#' @examples
#' d <- demo_data("sim_concentrated")
#' switcher_table(fe_fit(d, fe_spec(x = "fert", y = "yield", fe = c("hh", "year"))))
switcher_table <- function(fit, x = NULL) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  terms <- fit$spec$fe
  if (!length(terms)) return(NULL)
  rows <- lapply(terms, function(t) {
    sw <- switcher_flag(fit, x, t)
    g <- group_key(fit$data, t)
    gs <- tapply(sw, g, `[`, 1)
    data.frame(fe_term = t, groups = length(gs), groups_with_variation = sum(gs),
               share_groups = mean(gs), obs_in_those_groups = sum(sw),
               share_obs = mean(sw), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' Treated observations with negative weight (binary x)
#'
#' For a 0/1 treatment: how many treated observations have a negative residual after
#' the fixed effects and controls, and so enter the coefficient with a negative
#' weight (Jakiela 2021). With staggered adoption these are typically observations
#' treated for a long time.
#'
#' @inheritParams id_weights
#' @return A one-row data frame: `treated_obs`, `treated_negative`,
#'   `share_treated_negative`, `control_obs`, `control_positive`,
#'   `negative_weight_mass_treated`. `NULL` if `x` is not 0/1.
#' @seealso [plot_negative_weights()]
#' @examples
#' d <- demo_data("sim_staggered")
#' f <- fe_fit(d, fe_spec(x = "treat", y = "y", fe = c("unit", "t"), unit = "unit", time = "t"))
#' negative_weight_share(f)
negative_weight_share <- function(fit, x = NULL) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  raw <- fit$data[[x]]
  if (!is_binary01(raw)) return(NULL)
  xt <- fit$fwl[[x]]$xt
  thr <- zero_tol(raw, fit$w)
  treated <- raw == 1
  w_y <- xt * (fit$w %||% 1)
  w_y <- if (sum(w_y * xt) > 0) w_y / sum(w_y * xt) else w_y
  data.frame(
    treated_obs = sum(treated),
    treated_negative = sum(treated & xt < -thr),
    share_treated_negative = if (any(treated)) mean(xt[treated] < -thr) else NA_real_,
    control_obs = sum(!treated),
    control_positive = sum(!treated & xt > thr),
    negative_weight_mass_treated = sum(w_y[treated & xt < -thr])
  )
}
