# Reproducible code ---------------------------------------------------------------

#' fixest code that reproduces the sample, the variation-left shares, the
#' identifying weights and the regression for a spec.
r_code <- function(spec, data_name = "df", drop_singletons = TRUE) {
  if (!isTRUE(spec$prepared) && any(grepl(":", spec$x, fixed = TRUE))) {
    stop("For interactions, pass the spec of a fit (fit$spec).", call. = FALSE)
  }
  q <- function(v) paste0('"', v, '"')
  fe <- if (length(spec$fe)) paste(" |", paste(spec$fe, collapse = " + ")) else ""
  ctrl <- spec$controls
  wt <- if (!is.null(spec$weights)) paste0(", weights = ~", bt(spec$weights)) else ""
  vc <- if (!is.null(spec$cluster)) paste0("~", bt(spec$cluster)) else '"hetero"'
  vars_needed <- spec_vars(spec)
  lhs_all <- unique(c(spec$y, spec$x))
  inter <- character()
  for (rec in spec$interactions) {
    inter <- c(inter, sprintf("# %s%s", rec$term,
                              if (!is.null(rec$reference)) sprintf("  (reference category: %s = %s)", rec$cat, rec$reference) else ""))
    for (j in seq_along(rec$columns)) {
      prod <- paste(sprintf('%s[["%s"]]', data_name, rec$nums), collapse = " * ")
      rhs <- if (is.null(rec$cat)) prod else
        sprintf('%s * (as.character(%s[["%s"]]) == "%s")', prod, data_name, rec$cat, rec$levels[j])
      inter <- c(inter, sprintf('%s[["%s"]] <- %s', data_name, rec$columns[j], rhs))
    }
  }
  if (length(inter)) inter <- c("# 0. Interactions among the variables of interest, as columns", inter, "")
  lines <- c(
    "library(fixest)",
    "",
    inter,
    "# 1. Estimation sample: complete rows, then singletons removed (iteratively)",
    sprintf("vars <- c(%s)", paste(q(vars_needed), collapse = ", ")),
    sprintf("d <- %s[stats::complete.cases(%s[, vars]), ]", data_name, data_name),
    if (length(spec$fe)) sprintf("m0 <- feols(%s ~ 1%s, d%s, fixef.rm = %s)", bt(spec$x[1]), fe, wt,
                                 q(if (drop_singletons) "singletons" else "none")),
    if (length(spec$fe)) "d <- d[obs(m0), ]",
    "",
    "# 2. Variation left after the FE only (share of variance)",
    sprintf("r_fe <- as.matrix(resid(feols(c(%s) ~ 1%s, d%s, fixef.tol = 1e-10)))",
            paste(bt(lhs_all), collapse = ", "), fe, wt),
    sprintf("share_left_fe <- colSums(r_fe^2) / sapply(d[, c(%s)], function(v) sum((v - mean(v))^2))",
            paste(q(lhs_all), collapse = ", ")),
    if (!is.null(spec$weights)) "# (with weights, use weighted sums of squares)",
    ""
  )
  for (x in spec$x) {
    rhs <- c(quote_term(ctrl, ctrl), bt(setdiff(spec$x, x)))
    rhs <- if (length(rhs)) paste(rhs, collapse = " + ") else "1"
    lhs <- unique(c(spec$y, x))
    lhs_s <- if (length(lhs) > 1) paste0("c(", paste(bt(lhs), collapse = ", "), ")") else bt(lhs)
    lines <- c(lines,
      sprintf("# 3. Identifying variation for %s: residualize on FE + controls + other x (FWL)", x),
      sprintf("r <- as.matrix(resid(feols(%s ~ %s%s, d%s, fixef.tol = 1e-10)))", lhs_s, rhs, fe, wt),
      sprintf("xt <- r[, %d]", length(lhs)),
      "w <- xt^2 / sum(xt^2)        # identifying weights (Aronow & Samii 2016)",
      "eff_n <- 1 / sum(w^2)        # effective number of observations",
      if (!is.null(spec$y)) "slope <- sum(xt * r[, 1]) / sum(xt^2)   # = coefficient below (FWL)",
      "")
  }
  if (!is.null(spec$y)) {
    rhs <- paste(c(bt(spec$x), ctrl), collapse = " + ")
    lines <- c(lines, "# 4. The regression",
               sprintf("m <- feols(%s ~ %s%s, d%s, vcov = %s)", bt(spec$y), rhs, fe, wt, vc),
               "summary(m)")
  }
  paste(Filter(Negate(is.null), lines), collapse = "\n")
}

#' One row per estimation-sample observation: ids, raw values, FE-only residuals,
#' identifying residuals and weights. For the CSV export.
export_table <- function(fit) {
  fit <- as_fit(fit)
  d <- fit$data
  spec <- fit$spec
  ids <- unique(c(spec$unit, spec$time, unlist(lapply(spec$fe, term_group_vars))))
  ids <- intersect(ids, names(d))
  out <- data.frame(row = fit$rows, d[, ids, drop = FALSE], check.names = FALSE)
  for (v in fit$inspect) {
    out[[v]] <- d[[v]]
    out[[paste0(v, "_resid_fe")]] <- fit$R_fe[, v]
  }
  for (x in spec$x) {
    out[[paste0(x, "_resid_identifying")]] <- fit$fwl[[x]]$xt
    out[[paste0(x, "_weight")]] <- id_weights(fit, x)
    if (!is.null(spec$y)) out[[paste0(spec$y, "_resid_identifying_", x)]] <- fit$fwl[[x]]$yt
  }
  out
}
