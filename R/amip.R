# Units needed to change the result: the linear approximation of Broderick,
# Giordano and Meager (Approximate Maximum Influence Perturbation) -----------------
#
# To first order, dropping group g changes beta by
#   Delta_g = beta W_g - C_g = -psi_g / Sxx,  psi_g = sum_{i in g} omega_i x~_i e_i,
# which is the derivative of beta with respect to the data weights of g, times -1
# (with the working weights for a GLM). Sorting the groups by how far they move
# beta towards zero and adding up their Delta gives the linear path; the counts
# are where it crosses the thresholds. The standard error is held at its
# full-sample value, as in the drop-k note's benchmark figure: the sign count does
# not need it; the significance counts ignore how the SE changes.

#' Units to drop to change the result (Broderick, Giordano and Meager)
#'
#' How many groups (or observations) have to be dropped to make the coefficient lose
#' significance, change sign, or become significant with the opposite sign, by the
#' linear approximation of Broderick, Giordano and Meager (the Approximate Maximum
#' Influence Perturbation). Each set found is then refit once, to check that it does
#' change the result.
#'
#' @details
#' To first order, dropping group g changes the coefficient by \eqn{\beta W_g - C_g}
#' (see [influence_table()] for the weight \eqn{W_g} and contribution \eqn{C_g}): minus
#' the derivative of the coefficient with respect to the data weights of g. The
#' groups that move the coefficient towards zero are sorted by that change, and their
#' changes added up; each count is the first point where this linear path crosses the
#' threshold. Nothing is refit to find the sets, so this is fast on any sample size.
#'
#' The standard error is held at its full-sample value: the significance thresholds
#' are \eqn{\pm c \cdot SE_0}, with \eqn{c} the critical value the model's own p-values
#' use (a t distribution with fixest's degrees of freedom, or the normal). The sign
#' count needs no standard error; the two significance counts do not account for how
#' the standard error changes as units are dropped.
#'
#' The linear approximation ignores that dropping units also re-estimates the fixed
#' effects and controls, so the count is not a bound in either direction. The
#' `refit_*` columns give the model refit without each set: `reached` says whether
#' the set actually changes the result. For a fevar() fit of a GLM, the changes use
#' the working weights.
#'
#' @inheritParams influence_table
#' @param x Coefficient(s). Default: every variable of interest of the fit. To pass
#'   several to a fixest model, name them: `amip(m, x = c("x1", "x2"))`.
#' @param level Confidence level of the significance thresholds.
#' @param refit Refit the model without each set found, to check it.
#' @return A `fevar_amip` object: `table` (one row per coefficient and threshold:
#'   `coefficient`, `beta`, `se`, `t`, `threshold` (`"significance"`: no longer
#'   significant; `"sign"`: changes sign; `"opposite"`: significant with the opposite
#'   sign), `units` and `units_share` dropped (`NA`: not reachable),
#'   `obs` and `obs_share` dropped, and `refit_beta`, `refit_se`, `refit_p`,
#'   `reached`), `path` (the linear path of each coefficient: `k`, `beta`, and `t0_k`,
#'   the coefficient in full-sample standard errors, signed to start above zero),
#'   `sets` (the units dropped for each coefficient, in order, up to the largest
#'   count), and `critical`. It prints as a table; [plot_amip()] plots it.
#' @references Broderick, T., Giordano, R. and Meager, R. An Automatic Finite-Sample
#'   Robustness Metric: When Can Dropping a Little Data Make a Big Difference?
#' @seealso [plot_amip()], [drop_influential()] for the exact greedy path.
#' @examples
#' d <- demo_data("sim_concentrated")
#' m <- fixest::feols(yield ~ fert + rain | hh + year, d, cluster = ~village)
#' f <- fevar(m, x = c("fert", "rain"))
#' a <- amip(f, group = "hh", name = c("household", "households"))
#' a
#' plot_amip(a)
amip <- function(fit, x = NULL, group = NULL, level = 0.95, refit = TRUE, name = NULL, id = NULL,
                 missing_as_group = FALSE) {
  fit <- as_fit(fit, x)
  if (is.null(fit$spec$y)) stop("An outcome is needed to measure influence on the coefficient.", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1)
    stop("level must be a number between 0 and 1, e.g. 0.95.", call. = FALSE)
  xs <- if (is.null(x) || !length(x)) fit$spec$x else unique(vapply(x, function(v) resolve_x(fit, v), ""))
  ks <- resolve_group(fit, group, name, id, missing_as_group)
  n_obs <- nrow(fit$data)
  sizes <- tabulate(ks$key, ks$G)
  n_units <- sum(ks$cand)
  crit <- critical_value(fit$model, level)
  rows <- list(); paths <- list(); sets <- list()
  for (v in xs) {
    lab <- var_label(fit, v)
    b <- beta_se(fit, v)
    if (!all(is.finite(b)) || !(b[["se"]] > 0)) stop("No coefficient and standard error for ", lab, ".", call. = FALSE)
    s0 <- if (b[["beta"]] < 0) -1 else 1
    change <- amip_changes(fit, v, ks)
    pull <- -s0 * change                                   # > 0: dropping moves beta towards zero
    cand <- which(ks$cand & pull > 0)
    ord <- cand[order(pull[cand], decreasing = TRUE)]
    path_b <- b[["beta"]] + c(0, cumsum(change[ord]))
    t_k <- s0 * path_b / b[["se"]]
    first <- function(hit) { i <- which(hit)[1]; if (is.na(i)) NA_integer_ else i - 1L }
    K <- c(significance = first(t_k < crit), sign = first(t_k <= 0), opposite = first(t_k <= -crit))
    obs_k <- c(0L, cumsum(sizes[ord]))
    tab <- data.frame(coefficient = lab, beta = b[["beta"]], se = b[["se"]], t = b[["beta"]] / b[["se"]],
                      threshold = names(K), units = unname(K),
                      units_share = unname(K) / n_units, obs = obs_k[unname(K) + 1L],
                      obs_share = obs_k[unname(K) + 1L] / n_obs,
                      refit_beta = NA_real_, refit_se = NA_real_, refit_p = NA_real_, reached = NA,
                      stringsAsFactors = FALSE)
    if (isTRUE(refit)) {
      base_p <- NULL
      for (j in seq_along(K)) {
        if (is.na(K[j])) next
        r <- if (K[j] == 0) (base_p <- base_p %||% refit_beta(fit, v, seq_len(n_obs), p = TRUE))
             else refit_beta(fit, v, which(!ks$key %in% ord[seq_len(K[j])]), p = TRUE)
        tab$refit_beta[j] <- r[["beta"]]
        tab$refit_se[j] <- r[["se"]]
        tab$refit_p[j] <- r[["p"]]
        sig <- r[["p"]] < 1 - level
        tab$reached[j] <- switch(names(K)[j], significance = !sig, sign = s0 * r[["beta"]] <= 0,
                                 opposite = s0 * r[["beta"]] < 0 && sig)
      }
    }
    rows[[lab]] <- tab
    paths[[lab]] <- data.frame(coefficient = lab, k = seq_along(path_b) - 1L, beta = path_b, t0_k = t_k,
                               stringsAsFactors = FALSE)
    top <- seq_len(max(c(0L, K), na.rm = TRUE))
    sets[[lab]] <- data.frame(rank = top, unit = ks$display[ord[top]], label = ks$labels[ord[top]],
                              n = sizes[ord[top]], change = change[ord[top]], stringsAsFactors = FALSE)
  }
  ct <- tryCatch(fixest::coeftable(fit$model), error = function(e) NULL)
  structure(list(table = do.call(rbind, unname(rows)), path = do.call(rbind, unname(paths)), sets = sets,
                 critical = crit, level = level, group = ks$term, name = ks$name, n_units = n_units,
                 n_obs = n_obs, vcov_type = attr(ct, "vcov_type") %||% "",
                 n_missing = if (!isTRUE(missing_as_group)) ks$n_missing else 0L, missing_title = ks$title),
            class = "fevar_amip")
}

# First-order change of the coefficient on x when each group of `ks` is dropped
# (length G): beta W_g - C_g, from the identifying (FWL) residuals of the fit.
amip_changes <- function(fit, x, ks) {
  f <- fit$fwl[[x]]
  sc <- influence_scores(f$xt, f$yt, fit$w %||% 1, ks$key, ks$G)
  if (is.null(sc)) stop(var_label(fit, x), " has no identifying variation left.", call. = FALSE)
  sc$beta * sc$W - sc$C
}

# The critical value behind the model's own p-values: a t distribution with
# fixest's degrees of freedom when the coefficient table shows t values, else the normal.
critical_value <- function(m, level) {
  a <- 1 - (1 - level) / 2
  ct <- tryCatch(fixest::coeftable(m), error = function(e) NULL)
  if (!is.null(ct) && identical(colnames(ct)[3], "t value")) {
    df <- tryCatch(fixest::degrees_freedom(m, "t"), error = function(e) NA_real_)
    if (is.finite(df) && df > 0) return(stats::qt(a, df))
  }
  stats::qnorm(a)
}

#' @rdname fevar-methods
#' @method print fevar_amip
print.fevar_amip <- function(x, ...) {
  nm <- x$name
  cat(sprintf("Units to drop to change the result, by %s (linear approximation of Broderick, Giordano and Meager)\n",
              nm[1]))
  size <- if (identical(x$group, "observation")) paste(fmt_int(x$n_obs), "observations")
          else sprintf("%s %s, %s observations", fmt_int(x$n_units), nm[2], fmt_int(x$n_obs))
  alpha <- formatC(1 - x$level, format = "fg")
  cat(sprintf("%s. SE held at its full-sample value; critical value %s.\n", size,
              formatC(x$critical, format = "f", digits = 3)))
  if (isTRUE(x$n_missing > 0))
    cat(sprintf("%s rows with a missing %s value are never dropped (missing_as_group = TRUE to allow it).\n",
                fmt_int(x$n_missing), x$missing_title))
  pct <- function(v) ifelse(is.na(v), "", paste0(formatC(100 * v, format = "f", digits = 1), "%"))
  what <- c(significance = paste("p >", alpha), sign = "sign flips", opposite = paste("other sign, p <", alpha))
  for (lab in unique(x$table$coefficient)) {
    tb <- x$table[x$table$coefficient == lab, , drop = FALSE]
    cat(sprintf("\n%s: beta = %s, t = %s\n", lab, fmt_num(tb$beta[1], 4), formatC(tb$t[1], format = "f", digits = 2)))
    out <- data.frame(threshold = unname(what[tb$threshold]),
                      units = ifelse(is.na(tb$units), "not reached", fmt_int(tb$units)),
                      `% units` = pct(tb$units_share), obs = ifelse(is.na(tb$obs), "", fmt_int(tb$obs)),
                      `% obs` = pct(tb$obs_share),
                      `refit beta` = ifelse(is.na(tb$refit_beta), "", fmt_num(tb$refit_beta, 4)),
                      `refit p` = ifelse(is.na(tb$refit_p), "", formatC(tb$refit_p, format = "f", digits = 3)),
                      reached = ifelse(is.na(tb$reached), "", ifelse(tb$reached, "yes", "no")),
                      check.names = FALSE, stringsAsFactors = FALSE)
    print(out, row.names = FALSE, right = FALSE)
  }
  cat("\nnot reached: dropping every unit that pulls towards zero is not enough, by the linear approximation.\n",
      "reached: the model refit without that set does cross the threshold.\n", sep = "")
  invisible(x)
}

#' Plot the units needed to change the result
#'
#' The linear path of [amip()] for each coefficient: the coefficient in units of its
#' full-sample standard error, signed so that each starts above zero, as more units
#' are dropped. The line crosses zero where the sign changes, and the dashed line (the
#' critical value) where significance is lost. A line stops when no unit left moves
#' its coefficient towards zero.
#'
#' @param ... One or more results of [amip()]. Results with different groupings (or
#'   names: `plot_amip(households = a1, villages = a2)`) go in separate panels.
#' @param k_max Last number of units dropped shown. Default: a little past the
#'   largest count.
#' @return A ggplot.
#' @seealso [amip()]
#' @examples
#' d <- demo_data("sim_concentrated")
#' f <- fevar(fixest::feols(yield ~ fert + rain | hh + year, d, cluster = ~village), x = c("fert", "rain"))
#' plot_amip(households = amip(f, group = "hh", refit = FALSE),
#'           villages = amip(f, group = "village", refit = FALSE))
plot_amip <- function(..., k_max = NULL) {
  res <- list(...)
  if (!length(res) || !all(vapply(res, inherits, logical(1), "fevar_amip")))
    stop("Expected the result of amip(), e.g. a <- amip(f, group = \"id\"); plot_amip(a).", call. = FALSE)
  if (!is.null(k_max) && (!is.numeric(k_max) || length(k_max) != 1 || is.na(k_max) || k_max < 1))
    stop("k_max must be a number, e.g. 40.", call. = FALSE)
  panel <- names(res) %||% rep("", length(res))
  panel[panel == ""] <- vapply(res, function(a) a$name[2], "")[panel == ""]
  d <- do.call(rbind, Map(function(a, p) {
    t0 <- a$table[!duplicated(a$table$coefficient), c("coefficient", "t")]
    lab <- sprintf("%s (%s = %s)", t0$coefficient, ifelse(t0$t < 0, "|t0|", "t0"),
                   formatC(abs(t0$t), format = "f", digits = 2))
    cbind(a$path, panel = p, series = lab[match(a$path$coefficient, t0$coefficient)], stringsAsFactors = FALSE)
  }, res, panel))
  if (is.null(k_max)) {
    ks <- unlist(lapply(res, function(a) a$table$units))
    k_max <- if (any(!is.na(ks))) max(10, ceiling(1.15 * max(ks, na.rm = TRUE))) else min(100, max(d$k))
  }
  d <- d[d$k <= k_max, , drop = FALSE]
  series <- unique(d$series)
  pal <- c(FV$blue, FV$orange, FV$aqua, FV$ink2, FV$div_hi, FV$seq_hi)
  if (length(series) > length(pal)) stop("At most ", length(pal), " coefficients fit in one plot.", call. = FALSE)
  d$series <- factor(d$series, levels = series)
  d$panel <- factor(d$panel, levels = unique(panel))
  crit <- unique(data.frame(panel = factor(panel, levels = levels(d$panel)),
                            c = vapply(res, function(a) a$critical, 1)))
  types <- unique(vapply(res, function(a) a$vcov_type, ""))
  types <- types[nzchar(types)]
  several <- nlevels(d$panel) > 1
  what <- if (several) "units" else levels(d$panel)

  p <- ggplot2::ggplot(d, ggplot2::aes(k, t0_k, colour = series)) +
    ggplot2::geom_hline(yintercept = 0, colour = FV$ink2, linewidth = 0.4) +
    ggplot2::geom_hline(data = crit, ggplot2::aes(yintercept = c), colour = FV$context, linetype = "dashed",
                        linewidth = 0.6) +
    ggplot2::geom_line(linewidth = 0.8)
  if (k_max <= 60) p <- p + ggplot2::geom_point(size = 1.2)
  if (several) p <- p + ggplot2::facet_wrap(~panel, scales = "free_x")
  p + ggplot2::scale_colour_manual(values = pal[seq_along(series)], name = NULL) +
    ggplot2::labs(
      title = wrap(sprintf("How many %s must be dropped to change the result", what), 60),
      subtitle = wrap(sprintf(paste0("Linear approximation (Broderick, Giordano and Meager): each line drops the %s ",
                                     "that move its coefficient most towards zero. Standard error held at its ",
                                     "full-sample value%s. Dashed: critical value (%s)."),
                              what, if (length(types) == 1) paste0(", ", se_words(types)) else "",
                              paste(formatC(unique(crit$c), format = "f", digits = 3), collapse = ", ")), 80),
      x = sprintf("%s dropped (k)", paste0(toupper(substr(what, 1, 1)), substring(what, 2))),
      y = quote(sign(hat(beta)[0]) %*% hat(beta)[k] / SE[0])) +
    theme_fevar() +
    ggplot2::theme(legend.position = "bottom", legend.direction = "vertical")
}

#' @rdname fevar-methods
#' @method plot fevar_amip
plot.fevar_amip <- function(x, ...) plot_amip(x, ...)
