# Influence: which observations or groups move the coefficient ----------------------
#
# By FWL, beta = sum_i c_i with c_i = omega_i x~_i y~_i / sum_j omega_j x~_j^2.
# Summed over a group g:  C_g = sum_{i in g} c_i  and  W_g = sum_{i in g} w_i
# (the identifying weight), so beta = sum_g C_g = sum_g W_g b_g, where
# b_g = C_g / W_g is the group's own residualized slope. A group pulls beta
# towards b_g in proportion to its weight.
#
# Dropping g also changes the residualization (the FE and controls are
# re-estimated without it), so the change in beta is computed by refitting the
# model. Which groups to refit is decided by the change if x~ and y~ stayed fixed,
#   delta_g = (beta W_g - C_g) / (1 - W_g),
# ranked by |delta_g| (direction = "either") or by how far it moves beta towards
# zero, -sign(beta) delta_g (direction = "toward_zero").

DIRECTIONS <- c("either", "toward_zero")

# Weight W_g, contribution C_g (length G; 0 for groups absent from `key`), beta,
# and the fixed-residualization change delta_g, from residualized x and y.
influence_scores <- function(xt, yt, om, key, G) {
  den <- sum(om * xt^2)
  if (!(den > 0)) return(NULL)
  agg <- function(v) {
    out <- numeric(G)
    s <- rowsum(v, key)
    out[as.integer(rownames(s))] <- s[, 1]
    out
  }
  W <- agg(om * xt^2 / den)
  C <- agg(om * xt * yt / den)
  beta <- sum(C)
  list(W = W, C = C, beta = beta, delta = (beta * W - C) / pmax(1 - W, 1e-12))
}

# Residualized x and y on rows `keep` of the fit (FE + controls + other x). For a
# GLM the model is re-estimated on those rows first, and its working response and
# weights recomputed there; `rows` are the rows it kept (a GLM drops groups whose
# outcome becomes all zero).
fwl_on <- function(fit, x, keep) {
  spec <- fit$spec
  d <- fit$data[keep, , drop = FALSE]
  rows <- keep
  g <- spec$glm
  if (!is.null(g)) {
    m <- tryCatch(fit_model(spec, d, fit$fe_q, fit$ctrl_q, tol = 1e-8, vcov = "iid"), error = function(e) NULL)
    if (!is.null(m)) {
      o <- fixest::obs(m)
      d <- d[o, , drop = FALSE]
      rows <- keep[o]
      cf <- stats::coef(m)
      cf <- cf[names(cf) != "(Intercept)"]
      xb <- drop(as.matrix(d[, names(cf), drop = FALSE]) %*% cf)
      wk <- glm_working(g$family, d[[g$y]], as.numeric(m$fitted.values), xb,
                        if (!is.null(g$prior_w)) d[[g$prior_w]] else NULL)
      d[[spec$y]] <- wk$z
      d[[spec$weights]] <- wk$W
    }
  }
  R <- resid_fit(unique(c(spec$y, x)), c(fit$ctrl_q, bt(setdiff(spec$x, x))), fit$fe_q, d, spec, tol = 1e-8)
  list(xt = unname(R[, x]), yt = unname(R[, spec$y]),
       om = if (!is.null(spec$weights)) d[[spec$weights]] else 1, rows = rows)
}

# Wall time of `expr`, without the full garbage collection system.time() forces
# first (in a session holding a few GB that costs more than the refit itself).
elapsed <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  proc.time()[["elapsed"]] - t0
}

# How many refits: a number, or "all" (guarded: tens of thousands of refits take hours).
n_refits <- function(refit, available, seconds_each, what) {
  if (identical(refit, "all")) {
    if (available > 5000) {
      stop(sprintf(paste0("refit = \"all\" means %s refits of the model; at about %s s each that is about %s. ",
                          "Pass a number (e.g. refit = 200) to run that many, or use group = to refit by group."),
                   fmt_int(available), fmt_num(seconds_each, 2), fmt_duration(available * seconds_each)), call. = FALSE)
    }
    return(available)
  }
  if (!is.numeric(refit) || length(refit) != 1 || is.na(refit) || refit < 0) {
    stop("refit must be a number or \"all\".", call. = FALSE)
  }
  min(as.integer(refit), available)
}

fmt_duration <- function(s) {
  if (s < 90) return(paste(round(s), "seconds"))
  if (s < 5400) return(paste(round(s / 60), "minutes"))
  paste(formatC(s / 3600, format = "f", digits = 1), "hours")
}

refit_message <- function(k, seconds_each, what) {
  if (k * seconds_each > 10) {
    message(sprintf("Refitting the model %s more times, without one %s each (about %s)...",
                    fmt_int(k), what, fmt_duration(k * seconds_each)))
  }
}

#' Influence of each group or observation on the coefficient
#'
#' Splits the coefficient into the contributions of groups (or observations), and
#' refits the model without the most influential ones to measure how far each moves
#' it.
#'
#' @details
#' The contributions of all groups sum to the coefficient. Which groups to refit is
#' decided by how far each would move the coefficient if the residualized x and y
#' stayed fixed; the refits then give the actual change, since dropping a group also
#' re-estimates the fixed effects and controls. Rows with a missing group value form
#' the group `"(missing)"`, listed last and never refit unless
#' `missing_as_group = TRUE`.
#'
#' @inheritParams id_weights
#' @param group What to group by; `NULL` (default) for single observations. A column
#'   (`"region"`), several columns for their combinations (`c("region", "year")`,
#'   `"region^year"` or `~region^year`), a fixed-effect term (`"id[year]"` groups by
#'   id), or a vector of values, one per data row or one per observation of the
#'   estimation sample.
#' @param refit How many of the highest-ranked groups to refit, or `"all"`.
#' @param direction `"either"`: rank by the size of the change; `"toward_zero"`: by how
#'   far dropping the group moves the coefficient towards zero.
#' @param name What to call the groups in messages and plots: `"firm"`, or
#'   `c("firm", "firms")`.
#' @param id Without `group`: column(s) or values that label single observations,
#'   shown in printouts and plots instead of `row N` (and, in `influence_table()`,
#'   in the column `id_label`).
#' @param missing_as_group Treat the rows with a missing group value as one group that
#'   can be refit.
#' @return A data frame sorted by influence, refit rows first: `group` and `n` (or
#'   `row` for single observations), `weight` (share of the identifying weight),
#'   `contribution`, `slope` (the group's own residualized slope), and for the refit
#'   rows `beta_without`, `change`, `change_se` (the change in standard errors of the
#'   coefficient) and `se_without`.
#' @seealso [plot_influence()], [drop_influential()], [weight_by_group()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' inf <- influence_table(f, group = "id", refit = 3)
#' head(inf)
influence_table <- function(fit, x = NULL, group = NULL, refit = 20, direction = c("either", "toward_zero"),
                            name = NULL, id = NULL, missing_as_group = FALSE) {
  fit <- as_fit(fit, x)
  if (is.null(fit$spec$y)) stop("An outcome is needed to measure influence on the coefficient.", call. = FALSE)
  x <- resolve_x(fit, x)
  direction <- match.arg(direction)
  f <- fit$fwl[[x]]
  n <- nrow(fit$data)
  ks <- resolve_group(fit, group, name, id, missing_as_group)
  sc <- influence_scores(f$xt, f$yt, fit$w %||% 1, ks$key, ks$G)
  if (is.null(sc)) stop(var_label(fit, x), " has no identifying variation left.", call. = FALSE)
  s0 <- if (sc$beta < 0) -1 else 1

  if (is.null(group)) {
    out <- data.frame(row = fit$rows, stringsAsFactors = FALSE)
    for (v in unique(c(fit$spec$unit, fit$spec$time))) out[[v]] <- fit_column(fit, v)
    # The id = labels, in a column of their own (a unit column may be called "id").
    label_col <- NULL
    if (isTRUE(ks$id)) {
      label_col <- "id_label"
      while (label_col %in% names(out)) label_col <- paste0(".", label_col)
      out[[label_col]] <- ks$labels
    }
    members <- function(g) g
  } else {
    out <- data.frame(group = ks$labels, n = tabulate(ks$key, ks$G), stringsAsFactors = FALSE)
    idx <- split(seq_len(n), factor(ks$key, levels = seq_len(ks$G)))
    members <- function(g) idx[[g]]
  }
  out$weight <- sc$W
  out$contribution <- sc$C
  out$slope <- ifelse(sc$W > 1e-12, sc$C / sc$W, NA_real_)
  score <- if (direction == "either") abs(sc$delta) else -s0 * sc$delta
  # Groups that cannot be refit (the missing group) go last.
  ord <- order(!ks$cand, -score)
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL

  base <- beta_se(fit, x)
  out$beta_without <- out$change <- out$change_se <- out$se_without <- NA_real_
  # The baseline is refit the same way as the drops (same tolerance and sample
  # handling), so a slowly converging FE structure does not leak into `change`.
  k <- 0
  if (!(is.numeric(refit) && length(refit) == 1 && isTRUE(refit == 0))) {
    t_one <- elapsed(base_r <- refit_beta(fit, x, seq_len(n)))
    k <- n_refits(refit, sum(ks$cand), t_one, ks$name[1])
  }
  if (k > 0) {
    base <- base_r
    for (j in seq_len(k)) {
      t_j <- elapsed(r <- refit_beta(fit, x, setdiff(seq_len(n), members(ord[j]))))
      # Time estimate from a refit after the first (that one carries warm-up costs).
      if (j == 1 && k > 1) refit_message(k - 1, min(t_one, t_j), ks$name[1])
      out$beta_without[j] <- r[["beta"]]
      out$se_without[j] <- r[["se"]]
    }
    out$change <- out$beta_without - base[["beta"]]
    out$change_se <- out$change / base[["se"]]
    # The refit rows, by their actual change (the ranking above was approximate).
    exact <- if (direction == "either") abs(out$change[seq_len(k)]) else -s0 * out$change[seq_len(k)]
    out[seq_len(k), ] <- out[order(exact, decreasing = TRUE, na.last = TRUE), , drop = FALSE]
  }
  out <- out[, c(setdiff(names(out), c("beta_without", "change", "change_se", "se_without")),
                 "beta_without", "change", "change_se", "se_without")]
  attr(out, "beta") <- base[["beta"]]
  attr(out, "se") <- base[["se"]]
  attr(out, "x") <- var_label(fit, x)
  attr(out, "group") <- ks$term
  attr(out, "group_name") <- ks$name
  if (is.null(group)) attr(out, "label_col") <- label_col
  attr(out, "direction") <- direction
  attr(out, "n_missing") <- ks$n_missing
  if (ks$n_missing && !isTRUE(missing_as_group) && k > 0) {
    message(sprintf("%s rows with a missing %s value form the last row, \"%s\"; it is not refit (missing_as_group = TRUE to refit it).",
                    fmt_int(ks$n_missing), ks$title, MISSING_GROUP))
  }
  out
}

#' Drop the most influential groups together
#'
#' Drops the `k` most influential groups (or observations) one after another,
#' re-ranking after each drop, and keeps the model after each step. The robustness
#' check: can a few groups carry the result?
#'
#' @details
#' At each step the residualized x and y are recomputed on the remaining sample, the
#' `candidates` highest-ranked groups are refit, and the one that moves the
#' coefficient most is dropped. For `fevar()` fits the models re-estimate your own
#' fixest call on each subsample, so they keep your names, clustering and settings.
#'
#' @inheritParams influence_table
#' @param k How many groups to drop.
#' @param direction `"toward_zero"` (default): drop the groups whose removal moves the
#'   coefficient most towards zero; `"either"`: furthest from the full-sample
#'   estimate, in either direction.
#' @param candidates How many of the highest-ranked groups to refit at each step, or
#'   `"all"`.
#' @return A `fevar_drops` object: `steps` (one row per step: `dropped`,
#'   `obs_dropped`, `n`, `beta`, `se`, `p`, `change`, `change_se`), `dropped`, `rows`
#'   (the data rows dropped), and `models` (the model on the full sample and after
#'   each step, for `fixest::etable()`). It prints as a table; [plot_drops()] plots it.
#' @seealso [plot_drops()], [latex_drops()], [influence_table()], [amip()] for the linear
#'   approximation (no refits).
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' dr <- drop_influential(f, group = "id", k = 2, candidates = 3)
#' dr
#' fixest::etable(dr$models)
drop_influential <- function(fit, x = NULL, group = NULL, k = 2, direction = c("toward_zero", "either"),
                             candidates = 20, name = NULL, id = NULL, missing_as_group = FALSE) {
  fit <- as_fit(fit, x)
  if (is.null(fit$spec$y)) stop("An outcome is needed to measure influence on the coefficient.", call. = FALSE)
  x <- resolve_x(fit, x)
  direction <- match.arg(direction)
  n <- nrow(fit$data)
  ks <- resolve_group(fit, group, name, id, missing_as_group)
  what <- ks$name[1]
  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 1) stop("k must be at least 1.", call. = FALSE)
  n_groups <- sum(ks$cand)
  if (k > n_groups - 1) {
    if (n_groups < 2) stop(sprintf("There are %s %s that can be dropped: nothing to compare.", n_groups,
                                   if (n_groups == 1) ks$name[1] else ks$name[2]), call. = FALSE)
    message(sprintf("There are %s %s: dropping at most %s, so that one is left.", fmt_int(n_groups), ks$name[2],
                    fmt_int(n_groups - 1)))
  }
  k <- min(as.integer(k), n_groups - 1L)

  t_one <- elapsed(base <- refit_beta(fit, x, seq_len(n), p = TRUE))
  s0 <- if (isTRUE(base[["beta"]] < 0)) -1 else 1
  n_cand <- n_refits(candidates, n_groups, t_one, what)
  told <- FALSE
  better <- function(b, best) {
    if (is.na(b)) return(FALSE)
    if (is.null(best)) return(TRUE)
    if (direction == "toward_zero") s0 * b < s0 * best else abs(b - base[["beta"]]) > abs(best - base[["beta"]])
  }

  keep <- rep(TRUE, n)
  dropped <- integer()
  steps <- list(data.frame(step = 0L, dropped = "(none)", obs_dropped = 0L, n = base[["n"]],
                           beta = base[["beta"]], se = base[["se"]], p = base[["p"]], stringsAsFactors = FALSE))
  for (j in seq_len(k)) {
    idx <- which(keep)
    fw <- fwl_on(fit, x, idx)
    sc <- influence_scores(fw$xt, fw$yt, fw$om, ks$key[fw$rows], ks$G)
    if (is.null(sc)) break
    present <- setdiff(unique(ks$key[idx]), dropped)
    present <- present[ks$cand[present]]
    score <- if (direction == "toward_zero") -s0 * sc$delta else abs(sc$beta + sc$delta - base[["beta"]])
    cand <- utils::head(present[order(score[present], decreasing = TRUE)], n_cand)
    best <- NULL
    for (g in cand) {
      t_g <- elapsed(r <- refit_beta(fit, x, idx[ks$key[idx] != g], p = TRUE))
      if (!told) { refit_message(k * (n_cand + 1) - 1, min(t_one, t_g), what); told <- TRUE }
      if (better(r[["beta"]], best$r[["beta"]])) best <- list(g = g, r = r)
    }
    if (is.null(best)) break
    keep[ks$key == best$g] <- FALSE
    dropped <- c(dropped, best$g)
    steps[[j + 1]] <- data.frame(step = j, dropped = ks$labels[best$g], obs_dropped = sum(!keep),
                                 n = best$r[["n"]], beta = best$r[["beta"]], se = best$r[["se"]],
                                 p = best$r[["p"]], stringsAsFactors = FALSE)
  }
  steps <- do.call(rbind, steps)
  steps$change <- steps$beta - base[["beta"]]
  steps$change_se <- steps$change / base[["se"]]

  # The models themselves, for etable(): the full sample, then each cumulative drop.
  keep_after <- lapply(seq_len(nrow(steps)) - 1L, function(j) !(ks$key %in% dropped[seq_len(j)]))
  models <- lapply(keep_after, function(kp) refit_model(fit, kp))
  if (!same_estimate(fit, x, models[[1]])) {
    # The user's call could not be re-run faithfully: use the fit's own models.
    message("Could not re-estimate your own call on the subsamples; the models use fevar's rebuilt design.")
    models <- lapply(keep_after, function(kp) refit_model(fit, kp, use_call = FALSE))
  }
  names(models) <- c("Full sample", paste("Drop", seq_len(nrow(steps) - 1)))

  structure(list(steps = steps, dropped = ks$labels[dropped], display = ks$display[dropped],
                 rows = fit$rows[!keep_after[[length(keep_after)]]],
                 models = models, x = var_label(fit, x), coef = x, group = ks$term, name = ks$name,
                 direction = direction, candidates = n_cand, n_groups = n_groups,
                 n_missing = if (!isTRUE(missing_as_group)) ks$n_missing else 0L, missing_title = ks$title),
            class = "fevar_drops")
}

# The model on the rows `keep` (logical over the estimation sample). For fevar()
# fits this re-estimates the user's own call on that subsample, so etable() shows
# their names and settings; otherwise the fit's own regression.
refit_model <- function(fit, keep, use_call = TRUE) {
  spec <- fit$spec
  if (use_call && !is.null(fit$model_call)) {
    keep_orig <- rep(FALSE, nrow(fit$source))
    keep_orig[fit$rows[keep]] <- TRUE
    cl <- fit$model_call
    if (!is.null(fit$model_fml)) cl$fml <- fit$model_fml   # one model of a csw()/sw() list
    cl$split <- cl$fsplit <- NULL
    cl$data <- quote(.fevar_data)
    cl$subset <- quote(.fevar_keep)
    env <- new.env(parent = if (is.environment(fit$model_env)) fit$model_env else globalenv())
    env$.fevar_data <- fit$source
    env$.fevar_keep <- keep_orig
    m <- tryCatch(suppressMessages(eval(cl, env)), error = function(e) NULL)
    if (!is.null(m)) {
      if (!is.null(spec[["vcov"]])) {
        m <- tryCatch(summary(m, vcov = spec[["vcov"]], ssc = spec[["ssc"]]), error = function(e) m)
      }
      return(m)
    }
  }
  fit_model(spec, fit$data[keep, , drop = FALSE], fit$fe_q, fit$ctrl_q, tol = 1e-8, vcov = spec_vcov(spec))
}

# Does the full-sample model re-estimated from the user's call give their estimate?
same_estimate <- function(fit, x, m) {
  if (is.null(fit$model_call) || is.null(fit$model_coef)) return(TRUE)
  k <- var_label(fit, x)
  b <- tryCatch(unname(stats::coef(m)[k]), error = function(e) NA_real_)
  se <- beta_se(fit, x)[["se"]]
  is.finite(b) && abs(b - fit$model_coef[[k]]) <= 1e-3 * (if (is.finite(se) && se > 0) se else abs(b) + 1e-12)
}

#' @rdname fevar-methods
#' @method print fevar_drops
print.fevar_drops <- function(x, ...) {
  k <- nrow(x$steps) - 1
  nm <- drops_name(x)
  cat(sprintf("Dropping the %s most influential %s, %s (re-ranked after each drop, %s candidates refit per step)\n",
              k, if (k == 1) nm[1] else nm[2],
              if (x$direction == "toward_zero") "towards zero" else "in either direction", x$candidates))
  if (isTRUE(x$n_missing > 0))
    cat(sprintf("%s rows with a missing %s value are never dropped (missing_as_group = TRUE to allow it).\n",
                fmt_int(x$n_missing), x$missing_title))
  st <- x$steps
  out <- data.frame(step = st$step, dropped = st$dropped, obs_dropped = fmt_int(st$obs_dropped),
                    n = fmt_int(st$n), beta = fmt_num(st$beta, 4), se = fmt_num(st$se, 3),
                    p = formatC(st$p, format = "f", digits = 3),
                    change_se = ifelse(st$step == 0, "", formatC(st$change_se, format = "f", digits = 2)))
  print(out, row.names = FALSE, right = FALSE)
  cat("Models: fixest::etable(<this>$models)\n")
  invisible(x)
}

#' Plot the coefficient without each group
#'
#' For the rows of [influence_table()] that were refit: the coefficient without each
#' group, against the full-sample estimate and its 95 percent confidence interval.
#'
#' @param inf A table from [influence_table()].
#' @param top Most groups shown.
#' @return A ggplot.
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' plot_influence(influence_table(f, group = "id", refit = 3))
plot_influence <- function(inf, top = 20) {
  b <- attr(inf, "beta")
  se <- attr(inf, "se")
  d <- inf[!is.na(inf$beta_without), , drop = FALSE]
  if (!nrow(d)) stop("No row was refit: use influence_table(..., refit = 20).", call. = FALSE)
  d <- utils::head(d, top)   # already sorted by the table's direction
  lc <- attr(inf, "label_col")   # read from `inf`: subsetting drops attributes
  d$label <- if ("group" %in% names(d)) as.character(d$group)
             else if (!is.null(lc) && lc %in% names(d)) d[[lc]]
             else paste("row", d$row)
  d$label <- factor(d$label, levels = rev(unique(d$label)))
  grp <- (attr(inf, "group_name") %||% c(attr(inf, "group"), ""))[1]
  ggplot2::ggplot(d, ggplot2::aes(beta_without, label)) +
    ggplot2::annotate("rect", xmin = b - 1.96 * se, xmax = b + 1.96 * se, ymin = -Inf, ymax = Inf,
                      fill = FV$context, alpha = 0.35) +
    ggplot2::geom_vline(xintercept = b, colour = FV$ink2, linewidth = 0.6) +
    ggplot2::geom_segment(ggplot2::aes(x = b, xend = beta_without, yend = label), colour = FV$blue, linewidth = 0.6) +
    ggplot2::geom_point(colour = FV$blue, size = 2.4) +
    ggplot2::labs(title = wrap(sprintf("Coefficient on %s without each %s", attr(inf, "x"), grp)),
                  subtitle = wrap(sprintf("Line: estimate on the full sample (%s); band: its 95%% confidence interval",
                                          fmt_num(b, 4)), 60),
                  x = "Coefficient", y = NULL) +
    theme_fevar()
}

#' Plot the coefficient as the most influential groups are dropped
#'
#' The coefficient and its confidence interval on the full sample and after each step
#' of [drop_influential()], with each step's p-value. The intervals are those of the
#' step's model, as `confint()` and `fixest::etable()` give them.
#'
#' @param ... One or more results of [drop_influential()] (up to 4). Name them to set
#'   the legend: `plot_drops(observations = dr1, firms = dr2)`.
#' @param level Confidence level of the intervals.
#' @param p_values Write each step's p-value next to its interval. Default: for a
#'   single result.
#' @param labels Name what was dropped on the axis. Default: for a single result with
#'   up to 8 steps; otherwise the axis counts the drops.
#' @return A ggplot.
#' @seealso [latex_drops()]
#' @examples
#' f <- fevar(fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id))
#' dr <- drop_influential(f, group = "id", k = 2, candidates = 3)
#' plot_drops(dr)
plot_drops <- function(..., level = 0.95, p_values = NULL, labels = NULL) {
  drs <- check_drops(list(...), level, "plot_drops")
  dir_lab <- function(dr) if (dr$direction == "toward_zero") "towards zero" else "either direction"
  dirs <- vapply(drs, dir_lab, "")
  nm <- names(drs) %||% rep("", length(drs))
  auto <- vapply(drs, function(dr) drops_name(dr)[2], "")
  if (length(unique(dirs)) > 1) auto <- paste0(auto, " (", dirs, ")")
  nm[nm == ""] <- auto[nm == ""]
  nm <- make.unique(nm, sep = " ")
  d <- do.call(rbind, Map(drop_path, drs, nm, MoreArgs = list(level = level)))
  d$series <- factor(d$series, levels = nm)
  single <- length(drs) == 1
  k_max <- max(d$step)
  labels <- labels %||% (single && k_max <= 8)
  p_values <- p_values %||% single

  pct_lev <- paste0(formatC(100 * level, format = "fg"), "%")
  xs <- unique(vapply(drs, function(dr) dr$x, ""))
  plurals <- unique(vapply(drs, function(dr) drops_name(dr)[2], ""))
  what <- if (length(plurals) == 1) plurals else "observations or groups"
  types <- unique(d$vcov_type[nzchar(d$vcov_type)])
  b0 <- d$beta[d$step == 0]
  same_start <- all(abs(b0 - b0[1]) <= 1e-8 * max(1, abs(b0[1])))

  breaks <- 0:k_max
  tick <- if (isTRUE(labels)) {
    st <- d[d$series == nm[1], ]
    c("Full\nsample", paste0("\u2212 ", st$dropped[match(breaks[-1], st$step)]))
  } else c("Full\nsample", breaks[-1])
  dodge <- ggplot2::position_dodge(width = if (single) 0 else 0.45)
  pal <- c(FV$blue, FV$orange, FV$aqua, FV$ink2)[seq_along(nm)]
  d$p_lab <- fmt_p(d$p)
  above <- as.integer(d$series) %% 2 == 1   # several results: odd ones above, even ones below
  d$p_y <- ifelse(above, d$hi, d$lo)
  d$p_v <- ifelse(above, -0.7, 1.7)

  p <- ggplot2::ggplot(d, ggplot2::aes(step, beta, colour = series, group = series)) +
    ggplot2::geom_hline(yintercept = 0, colour = FV$context, linetype = "dashed", linewidth = 0.5)
  if (same_start) p <- p + ggplot2::geom_hline(yintercept = b0[1], colour = FV$ink2, linewidth = 0.4)
  p <- p +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), width = 0.15, linewidth = 0.7, position = dodge) +
    ggplot2::geom_point(size = 2.6, position = dodge)
  if (isTRUE(p_values))
    p <- p + ggplot2::geom_text(ggplot2::aes(y = p_y, label = p_lab, vjust = p_v), size = 3.1,
                                position = dodge, show.legend = FALSE)
  p + ggplot2::scale_colour_manual(values = pal, name = NULL, guide = if (single) "none" else "legend") +
    ggplot2::scale_x_continuous(breaks = breaks, labels = tick, expand = ggplot2::expansion(add = 0.4)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(if (isTRUE(p_values) && !single) 0.12 else 0.05, 0.12))) +
    ggplot2::labs(
      title = wrap(sprintf("Coefficient on %s as the most influential %s are dropped",
                           if (length(xs) == 1) xs else "x", what), 60),
      subtitle = wrap(sprintf("Bars: %s confidence intervals%s.%s Each step also drops the next most influential, %s.",
                              pct_lev, if (length(types) == 1) paste(" with", se_words(types), "standard errors") else "",
                              if (same_start) " Gray line: the full-sample estimate." else "",
                              if (length(unique(dirs)) == 1) dirs[1] else "see legend"), 80),
      x = if (isTRUE(labels)) NULL else paste("Most influential", what, "dropped"),
      y = sprintf("Coefficient (%s CI)", pct_lev)) +
    theme_fevar()
}

#' @rdname fevar-methods
#' @method plot fevar_drops
plot.fevar_drops <- function(x, ...) plot_drops(x, ...)

# One row per step: estimate, interval, p-value and SE type from the step's model
# (as etable() shows it); from the steps table, with a normal interval, if the
# model is missing or lacks the coefficient.
drop_path <- function(dr, series, level) {
  st <- dr$steps
  keys <- unique(c(dr$x, dr$coef, if (!is.null(dr$coef)) bt(dr$coef)))
  z <- stats::qnorm(1 - (1 - level) / 2)
  rows <- lapply(seq_len(nrow(st)), function(j) {
    m <- if (length(dr$models) >= j) dr$models[[j]] else NULL
    r <- model_ci(m, keys, level)
    r %||% data.frame(beta = st$beta[j], se = st$se[j], lo = st$beta[j] - z * st$se[j],
                      hi = st$beta[j] + z * st$se[j], p = st$p[j] %||% NA_real_, vcov_type = "")
  })
  out <- do.call(rbind, rows)
  # Readable labels ("product P3", "exporter E1, year 2016"); results made before
  # they were stored get them from the group's columns.
  dropped <- if (!is.null(dr$display)) c("", dr$display)[seq_len(nrow(st))]
             else if (dr$group == "observation") st$dropped
             else column_display(term_group_vars(dr$group), st$dropped)
  dropped[st$step == 0] <- "(none)"
  data.frame(series = series, step = st$step, dropped = dropped, n = st$n, obs_dropped = st$obs_dropped, out,
             stringsAsFactors = FALSE)
}

model_ci <- function(m, keys, level) {
  if (is.null(m)) return(NULL)
  ct <- tryCatch(fixest::coeftable(m), error = function(e) NULL)
  key <- intersect(keys, rownames(ct))
  if (!length(key)) return(NULL)
  ci <- tryCatch(stats::confint(m, parm = key[1], level = level), error = function(e) NULL)
  if (is.null(ci) || !all(is.finite(unlist(ci[1, 1:2])))) return(NULL)
  data.frame(beta = unname(ct[key[1], 1]), se = unname(ct[key[1], 2]), lo = unname(ci[1, 1]), hi = unname(ci[1, 2]),
             p = unname(ct[key[1], 4]), vcov_type = attr(ct, "vcov_type") %||% "", stringsAsFactors = FALSE)
}

# "Clustered (id)" -> "clustered (id)"; names such as "IID" or "Newey-West" stay.
se_words <- function(type) {
  if (!grepl("^(Clustered|Heteroskedasticity|Two-way|Three-way|Four-way)", type)) return(type)
  paste0(tolower(substr(type, 1, 1)), substring(type, 2))
}

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "p < 0.001", paste("p =", formatC(p, format = "f", digits = 3))))

# The results passed to plot_drops() / latex_drops(), checked.
check_drops <- function(drs, level, fun) {
  if (!length(drs) || !all(vapply(drs, inherits, logical(1), "fevar_drops")))
    stop(sprintf("Expected the result of drop_influential(), e.g. dr <- drop_influential(f, k = 5); %s(dr).", fun),
         call. = FALSE)
  if (length(drs) > 4) stop("At most 4 drop sequences fit in one ", if (fun == "plot_drops") "plot." else "table.",
                            call. = FALSE)
  if (!is.numeric(level) || length(level) != 1 || level <= 0 || level >= 1)
    stop("level must be a number between 0 and 1, e.g. 0.95.", call. = FALSE)
  drs
}
