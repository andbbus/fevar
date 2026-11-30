# How much variation is left ---------------------------------------------------

ABSORBED_SHARE <- 1e-10

#' Per-variable table: raw SD, SD after FE, share of variance left after FE, and
#' for variables of interest the identifying SD/share (after FE + controls + other
#' x). With an outcome: beta, SE and the effect of a 1-SD change measured with the
#' raw, within and identifying SD (Mummolo & Peterson 2018).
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

#' Share of variance left as FE terms are added one at a time (in `order`), then
#' controls and the other variables of interest. The order matters; see
#' shapley_decomp() for an order-free split.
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

#' Order-free split of the variance removed (1 - share left) across FE terms and
#' the controls block: Shapley values over all 2^k orderings. k <= 6 blocks.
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
