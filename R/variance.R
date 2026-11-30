# How much variation is left ---------------------------------------------------

ABSORBED_SHARE <- 1e-10

#' How much variation is left after the fixed effects
#'
#' For each variable: its standard deviation and share of variance before and after
#' the fixed effects; for variables of interest, also the identifying share left after
#' the fixed effects, controls and other variables of interest. With an outcome, the
#' coefficient and the effect of a one-SD change on three scales (Mummolo and
#' Peterson 2018).
#'
#' @inheritParams id_weights
#' @return A data frame, one row per variable: `variable`, `role`, `n`, `mean`,
#'   `sd_raw`, `sd_within_fe`, `share_left_fe`, `sd_identifying`,
#'   `share_left_identifying`, `beta`, `se`, `effect_sd_raw`, `effect_sd_within`,
#'   `effect_sd_identifying`, and `status` (`"ok"`, or why no variation is left).
#' @seealso [sequential_decomp()], [shapley_decomp()], [plot_raw_vs_resid()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' variance_table(f)
variance_table <- function(fit) {
  fit <- as_fit(fit)
  d <- fit$data
  w <- fit$w
  spec <- fit$spec
  out <- lapply(fit$inspect, function(v) {
    raw <- d[[v]]
    tot <- wtotal(length(raw), w)
    ss_raw <- wss_centered(raw, w)
    ss_fe <- wsum_sq(fit$R_fe[, v], w)
    share_fe <- if (ss_raw > 0) ss_fe / ss_raw else NA_real_
    role <- if (identical(v, spec$y)) "outcome" else if (v %in% spec$x) "interest" else "control"
    status <- if (ss_raw == 0) "constant in sample"
              else if (share_fe < ABSORBED_SHARE) "fully absorbed by the FE"
              else "ok"
    sd_id <- share_id <- NA_real_
    if (v %in% spec$x) {
      ss_id <- wsum_sq(fit$fwl[[v]]$xt, w)
      sd_id <- sqrt(ss_id / tot)
      share_id <- if (ss_raw > 0) ss_id / ss_raw else NA_real_
      if (status == "ok" && share_id < ABSORBED_SHARE) status <- "fully absorbed by FE + controls"
    }
    bs <- if (v %in% spec$x) beta_se(fit, v) else c(beta = NA_real_, se = NA_real_)
    data.frame(
      variable = v, role = role, n = length(raw), mean = wmean(raw, w),
      sd_raw = sqrt(ss_raw / tot), sd_within_fe = sqrt(ss_fe / tot),
      share_left_fe = share_fe, sd_identifying = sd_id, share_left_identifying = share_id,
      beta = bs[["beta"]], se = bs[["se"]],
      effect_sd_raw = bs[["beta"]] * sqrt(ss_raw / tot),
      effect_sd_within = bs[["beta"]] * sqrt(ss_fe / tot),
      effect_sd_identifying = bs[["beta"]] * sd_id,
      status = status, stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

# Share of var's variance left after residualizing on FE terms `fe` and RHS `rhs`.
share_left <- function(fit, var, fe = character(), rhs = character()) {
  d <- fit$data
  ss_raw <- wss_centered(d[[var]], fit$w)
  if (ss_raw == 0) return(NA_real_)
  if (!length(fe) && !length(rhs)) return(1)
  r <- resid_fit(var, rhs, fe, d, fit$spec, tol = fit$tol)
  wsum_sq(r[, 1], fit$w) / ss_raw
}

# RHS block that turns "variation left" into "identifying variation" for x.
other_rhs <- function(fit, var) {
  if (!(var %in% fit$spec$x)) return(character())
  c(fit$ctrl_q, bt(setdiff(fit$spec$x, var)))
}

#' Share of variance left as the fixed effects are added one at a time
#'
#' Adds the fixed-effect terms in `order`, then the controls and other variables of
#' interest, and gives the share of `var`'s variance left after each step. The order
#' changes the steps but not the end point; [shapley_decomp()] gives an order-free
#' split.
#'
#' @inheritParams id_weights
#' @param var Variable to describe: a variable of interest, the outcome or a numeric
#'   control. Default: the first variable of interest.
#' @param order Fixed-effect terms in the order to add them. Default: as in the
#'   specification.
#' @return A data frame: `step`, `share_left`, and `removed` (the share removed by that
#'   step).
#' @seealso [plot_decomp()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' sequential_decomp(f, order = c("period", "id"))
sequential_decomp <- function(fit, var = NULL, order = NULL) {
  fit <- as_fit(fit, var)
  var <- resolve_x(fit, var, any_var = TRUE)
  fe <- if (is.null(order)) fit$fe_q else quote_term(order, names(fit$data))
  steps <- data.frame(step = "Raw (demeaned)", share_left = 1, stringsAsFactors = FALSE)
  for (j in seq_along(fe)) {
    steps <- rbind(steps, data.frame(step = paste("+", fe[j]),
                                     share_left = share_left(fit, var, fe[seq_len(j)])))
  }
  rhs <- other_rhs(fit, var)
  if (length(rhs)) {
    steps <- rbind(steps, data.frame(step = "+ controls & other x",
                                     share_left = share_left(fit, var, fe, rhs)))
  }
  steps$removed <- c(0, -diff(steps$share_left))
  steps$step <- factor(steps$step, levels = steps$step)
  steps
}

#' Order-free split of the variance removed by each fixed effect
#'
#' Splits the share of `var`'s variance that is removed (one minus the share left)
#' across the fixed-effect terms and the block of controls, averaging over all the
#' orders in which they could be added (Shapley values). Up to 6 blocks.
#'
#' @inheritParams sequential_decomp
#' @return A data frame: `block`, `contribution` (share of the variance it removes),
#'   `share_of_removed`.
#' @seealso [plot_shapley()], [sequential_decomp()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' shapley_decomp(f)
shapley_decomp <- function(fit, var = NULL) {
  fit <- as_fit(fit, var)
  var <- resolve_x(fit, var, any_var = TRUE)
  blocks <- fit$fe_q
  rhs <- other_rhs(fit, var)
  if (length(rhs)) blocks <- c(blocks, ".controls")
  k <- length(blocks)
  if (!k) return(data.frame(block = character(), contribution = numeric(), share_of_removed = numeric()))
  if (k > 6) stop("Shapley split is limited to 6 blocks (", k, " given).", call. = FALSE)
  r2 <- numeric(2^k)
  for (mask in seq_len(2^k - 1)) {
    inc <- bitwAnd(mask, 2^(seq_len(k) - 1)) > 0
    b <- blocks[inc]
    fe <- setdiff(b, ".controls")
    rr <- if (".controls" %in% b) rhs else character()
    r2[mask + 1] <- 1 - share_left(fit, var, fe, rr)
  }
  contrib <- vapply(seq_len(k), function(j) {
    tot <- 0
    for (mask in 0:(2^k - 1)) {
      if (bitwAnd(mask, 2^(j - 1)) > 0) next
      s <- sum(bitwAnd(mask, 2^(seq_len(k) - 1)) > 0)
      wgt <- factorial(s) * factorial(k - s - 1) / factorial(k)
      tot <- tot + wgt * (r2[mask + 2^(j - 1) + 1] - r2[mask + 1])
    }
    tot
  }, numeric(1))
  lab <- ifelse(blocks == ".controls", "controls & other x", blocks)
  total <- r2[2^k]
  data.frame(block = lab, contribution = contrib,
             share_of_removed = if (total > 0) contrib / total else NA_real_,
             stringsAsFactors = FALSE)
}
