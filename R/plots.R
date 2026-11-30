# Plots (ggplot2; the `text` aesthetic is hover text for plotly::ggplotly(p, tooltip = "text")) --
#
# Palette: reference categorical slots 1-3 (validated all-pairs, light mode),
# one-hue blue ramp for magnitudes, blue <-> red with a gray midpoint for signs.
# Slots 2-3 are below 3:1 contrast on white, so every view also has a table.

FV <- list(
  blue = "#257de0", orange = "#f47230", aqua = "#00b894",
  context = "#c2c2c2", ink = "#191919", ink2 = "#666666", grid = "#e7e7e7",
  seq_lo = "#cce3fd", seq_hi = "#0e3d7e", div_mid = "#efefef", div_hi = "#ec4647"
)

theme_fevar <- function(base_size = 12) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = FV$ink),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.subtitle = ggplot2::element_text(colour = FV$ink2),
      axis.text = ggplot2::element_text(colour = FV$ink2),
      axis.title = ggplot2::element_text(colour = FV$ink2),
      legend.text = ggplot2::element_text(colour = FV$ink2),
      legend.position = "top", legend.justification = "left",
      panel.grid.major = ggplot2::element_line(colour = FV$grid, linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = FV$ink, face = "bold", hjust = 0),
      plot.title.position = "plot"
    )
}

# Layers carrying the `text` aesthetic (hover text for plotly::ggplotly()): silence ggplot's warning.
q <- function(layer) suppressWarnings(layer)

pct <- function(v, acc = 0.1) paste0(formatC(100 * v, format = "f", digits = if (acc < 1) 1 else 0), "%")

# Percent axis labels with as many decimals as the breaks need (small shares
# such as 0.05% must not all print as "0%").
pct_axis <- function(v) {
  r <- max(abs(v), na.rm = TRUE)
  d <- if (!is.finite(r) || r >= 0.1) 0 else if (r >= 0.01) 1 else if (r >= 0.001) 2 else 3
  ifelse(is.na(v), NA_character_, paste0(formatC(100 * v, format = "f", digits = d), "%"))
}

# Static plots sit in half-width cards: wrap long titles instead of cutting them.
wrap <- function(s, width = 52) if (is.null(s)) NULL else paste(strwrap(s, width), collapse = "\n")

#' Histograms of a variable before and after residualizing
#'
#' The raw values (minus their mean) above and the residualized values below, on the
#' same scale: how much variation the fixed effects (or the fixed effects and
#' controls) leave.
#'
#' @inheritParams sequential_decomp
#' @param mode `"fe"`: after the fixed effects only; `"identifying"`: after the fixed
#'   effects, controls and other variables of interest (variables of interest only).
#' @param bins Number of histogram bins.
#' @return A ggplot.
#' @seealso [variance_table()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' plot_raw_vs_resid(f, mode = "identifying")
plot_raw_vs_resid <- function(fit, var = NULL, mode = c("fe", "identifying"), bins = 60) {
  mode <- match.arg(mode)
  fit <- as_fit(fit, var)
  var <- resolve_x(fit, var, any_var = TRUE)
  if (mode == "identifying" && !(var %in% fit$spec$x)) mode <- "fe"
  raw <- fit$data[[var]]
  res <- if (mode == "fe") fit$R_fe[, var] else fit$fwl[[var]]$xt
  lab_res <- if (mode == "fe") "After the fixed effects" else "Identifying variation (after FE + controls)"
  df <- rbind(data.frame(panel = "Raw (minus its mean)", value = raw - wmean(raw, fit$w)),
              data.frame(panel = lab_res, value = res))
  df$panel <- factor(df$panel, levels = c("Raw (minus its mean)", lab_res))
  share <- wsum_sq(res, fit$w) / wss_centered(raw, fit$w)
  ggplot2::ggplot(df, ggplot2::aes(value, fill = panel)) +
    ggplot2::geom_histogram(bins = bins, colour = "white", linewidth = 0.2, boundary = 0) +
    ggplot2::facet_wrap(~panel, ncol = 1) +
    ggplot2::scale_fill_manual(values = c(FV$context, FV$blue), guide = "none") +
    ggplot2::labs(title = var_label(fit, var), x = NULL, y = "Observations",
                  subtitle = sprintf("SD %s → %s  ·  %s of the variance is left",
                                     fmt_num(wsd(raw, fit$w)), fmt_num(sqrt(wsum_sq(res, fit$w) / wtotal(length(res), fit$w))),
                                     pct(share))) +
    theme_fevar()
}

#' Plot the share of variance left at each step
#'
#' @param steps A table from [sequential_decomp()].
#' @param var Name of the variable, for the title.
#' @return A ggplot.
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' plot_decomp(sequential_decomp(f), var = "x1")
plot_decomp <- function(steps, var = NULL) {
  ggplot2::ggplot(steps, ggplot2::aes(step, share_left)) +
    ggplot2::geom_col(fill = FV$blue, width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = pct(share_left)), vjust = -0.4, colour = FV$ink, size = 3.6) +
    ggplot2::scale_y_continuous(labels = pct_axis, limits = c(0, 1.08), expand = c(0, 0)) +
    ggplot2::labs(title = wrap(paste("Variance left, step by step", if (!is.null(var)) paste0("— ", var))),
                  subtitle = wrap("Terms are added in the order shown; the order changes the steps, not the end point", 60),
                  x = NULL, y = "Share of variance left") +
    theme_fevar()
}

#' Plot the order-free split of the variance removed
#'
#' @param sh A table from [shapley_decomp()].
#' @param var Name of the variable, for the title.
#' @return A ggplot.
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' plot_shapley(shapley_decomp(f), var = "x1")
plot_shapley <- function(sh, var = NULL) {
  sh$block <- factor(sh$block, levels = rev(sh$block))
  ggplot2::ggplot(sh, ggplot2::aes(contribution, block)) +
    ggplot2::geom_col(fill = FV$blue, width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = pct(contribution)), hjust = -0.15, colour = FV$ink, size = 3.6) +
    ggplot2::scale_x_continuous(labels = pct_axis, expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(title = wrap(paste("Who removes the variation", if (!is.null(var)) paste0("— ", var))),
                  subtitle = wrap("Shapley split of the variance removed, averaged over all orderings", 60),
                  x = "Share of total variance removed", y = NULL) +
    theme_fevar()
}

# Hover text for points: panel ids when given.
hover_text <- function(fit, idx) {
  sp <- fit$spec
  parts <- list()
  if (!is.null(sp$unit)) parts$unit <- paste0(sp$unit, ": ", fit$data[[sp$unit]][idx])
  if (!is.null(sp$time)) parts$time <- paste0(sp$time, ": ", fit$data[[sp$time]][idx])
  parts$row <- paste0("row: ", fit$rows[idx])
  do.call(paste, c(parts, sep = "<br>"))
}

#' Frisch-Waugh-Lovell plot
#'
#' The residualized outcome against the residualized `x`. The slope of the line is the
#' regression coefficient, so the plot shows which observations identify it.
#'
#' @inheritParams id_weights
#' @param add_means Shift both axes back to the variables' means (no rescaling).
#' @param binned Show binned means instead of points. Default: with more than 20,000
#'   observations.
#' @param nbins Number of bins for the binned means.
#' @param max_points Most points drawn; a random sample beyond that.
#' @param color_by_weight Colour the points by their identifying weight.
#' @param seed Seed for the random sample of points.
#' @return A ggplot.
#' @seealso [fwl_slope()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' plot_fwl(f, color_by_weight = TRUE)
plot_fwl <- function(fit, x = NULL, add_means = TRUE, binned = NULL, nbins = 20, max_points = 5000,
                     color_by_weight = FALSE, seed = 1) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  f <- fit$fwl[[x]]
  if (is.null(f$yt)) stop("The FWL plot needs an outcome.", call. = FALSE)
  w <- fit$w %||% rep(1, length(f$xt))
  mx <- if (add_means) wmean(fit$data[[x]], fit$w) else 0
  my <- if (add_means) wmean(fit$data[[fit$spec$y]], fit$w) else 0
  df <- data.frame(xt = f$xt + mx, yt = f$yt + my, weight = id_weights(fit, x))
  n <- nrow(df)
  binned <- binned %||% (n > 20000)
  b <- fwl_slope(fit, x)
  xl <- paste(var_label(fit, x), if (add_means) "(residualized, + mean)" else "(residualized)")
  yl <- paste(var_label(fit, fit$spec$y), if (add_means) "(residualized, + mean)" else "(residualized)")
  sub <- sprintf("Slope = %s (equals the regression coefficient) · N = %s", fmt_num(b, 4), format(n, big.mark = ","))
  p <- ggplot2::ggplot() + theme_fevar() + ggplot2::labs(title = paste("What identifies the coefficient on", var_label(fit, x)),
                                                          subtitle = sub, x = xl, y = yl)
  if (binned) {
    brk <- unique(stats::quantile(df$xt, probs = seq(0, 1, length.out = nbins + 1), names = FALSE))
    df$bin <- cut(df$xt, brk, include.lowest = TRUE)
    bd <- do.call(rbind, lapply(split(seq_len(n), df$bin), function(i) {
      if (!length(i)) return(NULL)
      data.frame(xt = sum(w[i] * df$xt[i]) / sum(w[i]), yt = sum(w[i] * df$yt[i]) / sum(w[i]), n = length(i))
    }))
    bd$text <- sprintf("bin mean<br>n = %s", bd$n)
    p <- p + q(ggplot2::geom_point(data = bd, ggplot2::aes(xt, yt, text = text), colour = FV$blue, size = 2.8)) +
      ggplot2::labs(caption = sprintf("Binned scatter: %d quantile bins of the residualized x", nrow(bd)))
  } else {
    idx <- if (n > max_points) withr::with_seed(seed, sort(sample(n, max_points))) else seq_len(n)
    pd <- df[idx, ]
    pd$text <- hover_text(fit, idx)
    if (color_by_weight) {
      p <- p + q(ggplot2::geom_point(data = pd, ggplot2::aes(xt, yt, colour = weight, text = text), size = 1.8, alpha = 0.8)) +
        ggplot2::scale_colour_gradient(low = FV$seq_lo, high = FV$seq_hi, name = "Identifying weight")
    } else {
      p <- p + q(ggplot2::geom_point(data = pd, ggplot2::aes(xt, yt, text = text), colour = FV$blue, size = 1.6, alpha = 0.45))
    }
    if (n > max_points) p <- p + ggplot2::labs(caption = sprintf("Random sample of %s of %s points", format(max_points, big.mark = ","), format(n, big.mark = ",")))
  }
  p + ggplot2::geom_abline(intercept = my - b * mx, slope = b, colour = FV$orange, linewidth = 0.9)
}

#' Plot how concentrated the identifying weights are
#'
#' The share of the identifying weight held by the top share of observations. The
#' further the curve bows above the diagonal, the fewer observations carry the
#' estimate.
#'
#' @inheritParams id_weights
#' @return A ggplot.
#' @seealso [weight_summary()], [lorenz_curve()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' plot_lorenz(f)
plot_lorenz <- function(fit, x = NULL) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  lc <- lorenz_curve(fit, x)
  ws <- weight_summary(fit, x)
  ggplot2::ggplot(lc, ggplot2::aes(obs_share, weight_share)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = FV$context, linewidth = 0.6) +
    ggplot2::geom_line(colour = FV$blue, linewidth = 0.9) +
    ggplot2::annotate("text", x = 0.62, y = 0.5, label = "equal weights", colour = FV$ink2, size = 3.4, angle = 0) +
    ggplot2::scale_x_continuous(labels = pct_axis, expand = c(0, 0.01)) +
    ggplot2::scale_y_continuous(labels = pct_axis, expand = c(0, 0.01)) +
    ggplot2::labs(title = wrap(paste("How concentrated is the identifying variation in", var_label(fit, x)), 44),
                  subtitle = if (isTRUE(ws$absorbed)) "No identifying variation" else
                    wrap(sprintf("%s of observations carry 50%% of the weight, %s carry 90%%",
                                 pct(ws$n50 / ws$n), pct(ws$n90 / ws$n)), 50),
                  x = "Observations, highest weight first", y = "Cumulative share of the weight") +
    ggplot2::coord_equal() + theme_fevar()
}

#' Plot the weight held by each group
#'
#' Each group's share of the identifying weight next to its share of observations.
#'
#' @param wg A table from [weight_by_group()].
#' @param group Name of the grouping, for the title. Default: taken from `wg`.
#' @param top Most groups shown; the others are summarised in the subtitle.
#' @return A ggplot.
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' plot_weight_by_group(weight_by_group(f, group = "id"), top = 15)
plot_weight_by_group <- function(wg, group = NULL, top = 25) {
  group <- group %||% attr(wg, "group_title") %||% "group"
  ng <- nrow(wg)
  eff <- attr(wg, "eff_groups")
  shown <- wg[seq_len(min(ng, top)), ]
  # The groups left out are summarised in the subtitle, not drawn as one huge
  # "Other" bar that would flatten all the others.
  rest <- if (ng > top) sprintf(" · top %d hold %s of the weight and %s of the observations", top,
                                pct(sum(shown$weight)), pct(sum(shown$share_obs))) else ""
  lev <- rev(as.character(shown$group))
  what <- c("Share of identifying weight", "Share of observations")
  long <- rbind(data.frame(group = shown$group, value = shown$weight, what = what[1]),
                data.frame(group = shown$group, value = shown$share_obs, what = what[2]))
  long$group <- factor(as.character(long$group), levels = lev)
  long$what <- factor(long$what, levels = rev(what))  # weight bar drawn above the obs bar
  long$text <- sprintf("%s = %s<br>%s: %s", group, long$group, long$what, pct(long$value))
  ggplot2::ggplot(long, ggplot2::aes(value, group, fill = what, text = text)) +
    q(ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.75)) +
    ggplot2::scale_fill_manual(values = stats::setNames(c(FV$blue, FV$context), what), breaks = what, name = NULL) +
    ggplot2::scale_x_continuous(labels = pct_axis, expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(title = paste("Identifying weight by", group),
                  subtitle = sprintf("%s groups · effective number of groups %s%s%s", fmt_int(attr(wg, "n_groups") %||% ng),
                                     fmt_num(eff %||% NA), rest,
                                     if (isTRUE(attr(wg, "n_missing") > 0))
                                       sprintf(" · %s rows with no value: \"%s\"", fmt_int(attr(wg, "n_missing")), MISSING_GROUP)
                                     else ""),
                  x = NULL, y = NULL) +
    theme_fevar()
}

#' Unit by time grid of the identifying variation
#'
#' Each cell is a unit in a period, coloured by the sign of its identifying residual
#' or by its weight: grey cells add nothing to the estimate. Needs `unit` and `time`
#' (in [fevar()] or [fe_spec()]).
#'
#' @inheritParams id_weights
#' @param value `"residual"` or `"weight"`.
#' @param max_units Most units shown: those with the most weight.
#' @return A ggplot.
#' @examples
#' d <- demo_data("sim_concentrated")
#' f <- fe_fit(d, fe_spec(x = "fert", y = "yield", fe = c("hh", "year"), unit = "hh", time = "year"))
#' plot_heatmap(f, value = "weight", max_units = 50)
plot_heatmap <- function(fit, x = NULL, value = c("residual", "weight"), max_units = 150) {
  value <- match.arg(value)
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  sp <- fit$spec
  if (is.null(sp$unit) || is.null(sp$time)) stop("Set the unit and time ids to see the grid.", call. = FALSE)
  d <- fit$data
  obs <- data.table::data.table(unit = as.character(d[[sp$unit]]), time = d[[sp$time]],
                                xt = fit$fwl[[x]]$xt, weight = id_weights(fit, x), raw = d[[x]])
  # Several observations can share a unit x time cell (e.g. unit = region):
  # sum the weights, average the residual and the raw value, count them.
  df <- as.data.frame(obs[, list(xt = mean(xt), weight = sum(weight), raw = mean(raw), n = .N),
                          by = c("unit", "time")])
  stacked <- any(df$n > 1)
  uw <- tapply(df$weight, df$unit, sum)
  keep <- names(sort(uw, decreasing = TRUE))[seq_len(min(length(uw), max_units))]
  df <- df[df$unit %in% keep, ]
  df$unit <- factor(df$unit, levels = rev(keep))
  df$text <- sprintf("%s: %s<br>%s: %s<br>%s%s = %s<br>%sresidual = %s<br>weight = %s%s", sp$unit, df$unit, sp$time,
                     df$time, if (stacked) "mean " else "", var_label(fit, x), fmt_num(df$raw), if (stacked) "mean " else "",
                     fmt_num(df$xt), pct(df$weight, 0.1), ifelse(df$n > 1, paste0("<br>", df$n, " observations"), ""))
  p <- ggplot2::ggplot(df, ggplot2::aes(factor(time), unit, text = text)) + theme_fevar() +
    ggplot2::theme(axis.text.y = if (length(keep) > 40) ggplot2::element_blank() else ggplot2::element_text(size = 7),
                   panel.grid.major = ggplot2::element_blank(), legend.position = "right") +
    ggplot2::labs(x = sp$time, y = sp$unit,
                  title = paste("Where the identifying variation in", var_label(fit, x), "sits"),
                  subtitle = sprintf("Top %d of %d units by weight%s%s", length(keep), length(uw),
                                     if (length(uw) > length(keep)) " (the rest are hidden)" else "",
                                     if (stacked) " \u00b7 cells with several observations: summed weight, mean residual" else ""))
  if (value == "residual") {
    lim <- max(abs(df$xt))
    p + ggplot2::geom_tile(ggplot2::aes(fill = xt), colour = "white", linewidth = 0.2) +
      ggplot2::scale_fill_gradient2(low = FV$blue, mid = FV$div_mid, high = FV$div_hi, midpoint = 0,
                                    limits = c(-lim, lim), name = "Residual")
  } else {
    p + ggplot2::geom_tile(ggplot2::aes(fill = weight), colour = "white", linewidth = 0.2) +
      ggplot2::scale_fill_gradient(low = FV$seq_lo, high = FV$seq_hi, name = "Weight", labels = function(v) pct(v, 0.1))
  }
}

#' Plot the negative weights of a binary treatment
#'
#' For a 0/1 `x`: each observation's identifying residual over time, treated and not.
#' Treated observations below zero enter the coefficient with a negative weight
#' (Jakiela 2021). Uses `time` if set.
#'
#' @inheritParams id_weights
#' @param max_points Most points drawn; a random sample beyond that.
#' @param seed Seed for the random sample of points.
#' @return A ggplot.
#' @seealso [negative_weight_share()]
#' @examples
#' d <- demo_data("sim_staggered")
#' f <- fe_fit(d, fe_spec(x = "treat", y = "y", fe = c("unit", "t"), unit = "unit", time = "t"))
#' plot_negative_weights(f)
plot_negative_weights <- function(fit, x = NULL, max_points = 8000, seed = 1) {
  fit <- as_fit(fit, x)
  x <- resolve_x(fit, x)
  raw <- fit$data[[x]]
  if (!is_binary01(raw)) stop("Only for a 0/1 variable.", call. = FALSE)
  t <- if (!is.null(fit$spec$time)) fit$data[[fit$spec$time]] else rep(0, length(raw))
  df <- data.frame(time = t, xt = fit$fwl[[x]]$xt,
                   status = factor(ifelse(raw == 1, "Treated (x = 1)", "Not treated (x = 0)"),
                                   levels = c("Not treated (x = 0)", "Treated (x = 1)")))
  if (nrow(df) > max_points) df <- df[withr::with_seed(seed, sample(nrow(df), max_points)), ]
  df$text <- sprintf("%s<br>residual = %s", df$status, fmt_num(df$xt))
  ut <- sort(unique(df$time))
  # Jitter a fraction of the gap between periods; label the periods themselves.
  jw <- if (is.numeric(ut) && length(ut) > 1) 0.3 * min(diff(ut)) else 0.25
  xs <- if (is.numeric(ut) && length(ut) <= 25) ggplot2::scale_x_continuous(breaks = ut) else NULL
  ggplot2::ggplot(df, ggplot2::aes(time, xt, colour = status, text = text)) +
    ggplot2::geom_hline(yintercept = 0, colour = FV$ink2, linewidth = 0.5) +
    ggplot2::geom_jitter(width = jw, height = 0, size = 1.6, alpha = 0.55) +
    ggplot2::scale_colour_manual(values = c(FV$blue, FV$orange), name = NULL) + xs +
    ggplot2::labs(title = paste("Residualized", var_label(fit, x), "by period"),
                  subtitle = "Treated observations below the line enter the estimate with negative weight",
                  x = fit$spec$time %||% "", y = paste(var_label(fit, x), "(residualized)")) +
    theme_fevar()
}

#' Plot specifications side by side on one measure
#'
#' @param cmp A result of [compare_specs()].
#' @param metric A column of `cmp$table`, e.g. `"share_left_identifying"`, `"eff_n"`,
#'   or `"beta"` (shown with its confidence interval).
#' @return A ggplot.
#' @examples
#' d <- demo_data("sim_concentrated")
#' cmp <- compare_specs(d, list(
#'   year = fe_spec(x = "fert", y = "yield", fe = "year"),
#'   twfe = fe_spec(x = "fert", y = "yield", fe = c("hh", "year"))))
#' plot_compare(cmp, "beta")
plot_compare <- function(cmp, metric = "share_left_identifying") {
  tab <- cmp$table
  labs <- c(share_left_identifying = "Share of variance left (identifying)",
            share_left_fe = "Share of variance left (FE only)", eff_n = "Effective number of observations",
            sd_identifying = "SD of identifying variation", max_share = "Largest single weight",
            beta = "Coefficient (95% CI)", n = "Observations")
  tab$value <- tab[[metric]]
  tab$text <- sprintf("%s<br>%s: %s", tab$spec, labs[[metric]] %||% metric, fmt_num(tab$value))
  tab$spec <- factor(tab$spec, levels = rev(levels(tab$spec)))
  p <- ggplot2::ggplot(tab, ggplot2::aes(value, spec, text = text)) + theme_fevar() +
    ggplot2::labs(title = labs[[metric]] %||% metric, x = NULL, y = NULL,
                  subtitle = if (isTRUE(cmp$common_sample)) sprintf("Common sample of %s observations", format(cmp$n_common, big.mark = ","))
                             else "Each specification on its own sample")
  if (metric == "beta") {
    p <- p + ggplot2::geom_vline(xintercept = 0, colour = FV$context) +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_lo, xmax = ci_hi), width = 0.15, orientation = "y", colour = FV$blue, linewidth = 0.7)
  } else {
    p <- p + ggplot2::geom_segment(ggplot2::aes(x = 0, xend = value, yend = spec), colour = FV$grid, linewidth = 0.8)
  }
  p <- p + ggplot2::geom_point(colour = FV$blue, size = 3)
  if (metric %in% c("share_left_identifying", "share_left_fe", "max_share"))
    p <- p + ggplot2::scale_x_continuous(labels = pct_axis)
  if (length(unique(tab$x)) > 1) p <- p + ggplot2::facet_wrap(~x, scales = "free_x")
  p
}

#' Plot the identifying variation under each specification
#'
#' Histograms of the identifying residual of `x`, one panel per specification.
#'
#' @param cmp A result of [compare_specs()].
#' @param x A variable of interest.
#' @param bins Number of histogram bins.
#' @return A ggplot.
#' @examples
#' d <- demo_data("sim_concentrated")
#' cmp <- compare_specs(d, list(
#'   year = fe_spec(x = "fert", y = "yield", fe = "year"),
#'   twfe = fe_spec(x = "fert", y = "yield", fe = c("hh", "year"))))
#' plot_compare_density(cmp, "fert")
plot_compare_density <- function(cmp, x, bins = 60) {
  r <- cmp$residuals[cmp$residuals$x == x, ]
  ggplot2::ggplot(r, ggplot2::aes(xt)) +
    ggplot2::geom_histogram(bins = bins, fill = FV$blue, colour = "white", linewidth = 0.2) +
    ggplot2::facet_wrap(~spec, ncol = 1, scales = "free_y") +
    ggplot2::labs(title = paste("Identifying variation in", x, "under each specification"),
                  x = paste(x, "(residualized)"), y = "Observations") +
    theme_fevar()
}

#' Plot the coefficient as the lowest-weight observations are dropped
#'
#' The relative change in the coefficient and its standard error at each refit of
#' [contrib_threshold()], with the tolerance band and the contributing sample.
#'
#' @param ct A result of [contrib_threshold()].
#' @return A ggplot.
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' plot_drop_path(contrib_threshold(f))
plot_drop_path <- function(ct) {
  p <- ct$path
  long <- rbind(data.frame(share = p$share_dropped, value = p$rel_beta, what = "Coefficient"),
                data.frame(share = p$share_dropped, value = p$rel_se, what = "Standard error"))
  long$text <- sprintf("%s dropped<br>%s: %+.1f%%", pct(long$share), long$what, 100 * long$value)
  ggplot2::ggplot(long, ggplot2::aes(share, value, colour = what)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = -ct$tol, ymax = ct$tol, fill = FV$grid, alpha = 0.7) +
    ggplot2::geom_vline(xintercept = ct$n_dropped / ct$n, colour = FV$ink2, linewidth = 0.5) +
    ggplot2::geom_line(linewidth = 0.8) + q(ggplot2::geom_point(ggplot2::aes(text = text), size = 2.2)) +
    ggplot2::scale_colour_manual(values = c(FV$blue, FV$orange), name = NULL) +
    ggplot2::scale_x_continuous(labels = pct_axis) +
    ggplot2::scale_y_continuous(labels = pct_axis) +
    ggplot2::labs(title = "Dropping the lowest-weight observations",
                  subtitle = sprintf("Gray band: ±%s. The estimate survives dropping %s of observations; %s contribute",
                                     pct(ct$tol, 1), pct(ct$n_dropped / ct$n), format(ct$n_contributing, big.mark = ",")),
                  x = "Share of observations dropped (lowest weight first)", y = "Change vs full sample") +
    theme_fevar()
}
