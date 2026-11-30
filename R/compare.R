# Compare specifications ---------------------------------------------------------

# Rows (indices into data) that are in every spec's estimation sample, iterated
# until stable because shrinking the sample can create new singletons.
common_rows <- function(data, specs, drop_singletons = TRUE, max_iter = 20) {
  rows <- seq_len(nrow(data))
  for (it in seq_len(max_iter)) {
    new <- rows
    for (s in specs) {
      r <- estimation_sample(data[new, , drop = FALSE], s, drop_singletons)$rows
      new <- new[r]
    }
    if (length(new) == length(rows)) return(rows)
    rows <- new
  }
  rows
}

#' Compare specifications side by side
#'
#' Fits several specifications and tabulates, for each variable of interest, the share
#' of variance left, the effective sample and the coefficient. By default on the rows
#' common to all, so that differences come from the fixed effects, not the sample.
#'
#' @param data A data frame.
#' @param specs A named list of specifications from [fe_spec()].
#' @param common_sample Use only the rows in every specification's estimation sample.
#' @param drop_singletons Remove singletons, as in [fe_fit()].
#' @param level Confidence level of the intervals.
#' @return A list: `table` (one row per specification and variable: `spec`, `x`, `n`,
#'   `singletons`, `sd_raw`, `share_left_fe`, `share_left_identifying`,
#'   `sd_identifying`, `eff_n`, `eff_share`, `max_share`, `n_zero`, `beta`, `se`,
#'   `ci_lo`, `ci_hi`, `status`), `residuals` (the identifying residuals, for
#'   [plot_compare_density()]), `common_sample` and `n_common`.
#' @seealso [plot_compare()], [plot_compare_density()]
#' @examples
#' d <- demo_data("sim_concentrated")
#' cmp <- compare_specs(d, list(
#'   year = fe_spec(x = "fert", y = "yield", fe = "year"),
#'   twfe = fe_spec(x = "fert", y = "yield", fe = c("hh", "year"))))
#' cmp$table[, c("spec", "share_left_identifying", "eff_n", "beta")]
compare_specs <- function(data, specs, common_sample = TRUE, drop_singletons = TRUE, level = 0.95) {
  data <- as.data.frame(data)
  for (i in seq_along(specs)) {
    check_spec(specs[[i]], data)
    pr <- prepare_spec(data, specs[[i]])
    data <- pr$data
    specs[[i]] <- pr$spec
  }
  cols <- unique(unlist(lapply(specs, function(s) c(spec_vars(s, data), intersect(c(s$unit, s$time), names(data))))))
  data <- data[, cols, drop = FALSE]
  if (is.null(names(specs))) names(specs) <- vapply(specs, function(s) s$label, character(1))
  rows <- if (common_sample) common_rows(data, specs, drop_singletons) else seq_len(nrow(data))
  z <- stats::qnorm(1 - (1 - level) / 2)
  tabs <- list()
  dens <- list()
  for (nm in names(specs)) {
    s <- specs[[nm]]
    f <- fe_fit(data[rows, , drop = FALSE], s, drop_singletons)
    vt <- variance_table(f)
    for (x in s$x) {
      ws <- weight_summary(f, x)
      v <- vt[vt$variable == x, ]
      tabs[[length(tabs) + 1]] <- data.frame(
        spec = nm, x = x, n = nrow(f$data),
        singletons = f$sample$accounting$n[3],
        sd_raw = v$sd_raw, share_left_fe = v$share_left_fe,
        share_left_identifying = v$share_left_identifying, sd_identifying = v$sd_identifying,
        eff_n = ws$eff_n, eff_share = ws$eff_share, max_share = ws$max_share, n_zero = ws$n_zero,
        beta = v$beta, se = v$se, ci_lo = v$beta - z * v$se, ci_hi = v$beta + z * v$se,
        status = v$status, stringsAsFactors = FALSE)
      dens[[length(dens) + 1]] <- data.frame(spec = nm, x = x, xt = f$fwl[[x]]$xt)
    }
  }
  out <- do.call(rbind, tabs)
  out$spec <- factor(out$spec, levels = names(specs))
  dens <- do.call(rbind, dens)
  dens$spec <- factor(dens$spec, levels = names(specs))
  list(table = out, residuals = dens, common_sample = common_sample, n_common = length(rows))
}
