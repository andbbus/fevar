# Estimation sample --------------------------------------------------------------

#' The estimation sample of a specification
#'
#' Rows complete on every variable the specification uses (and with positive
#' weight), then singletons removed repeatedly. [fe_fit()] uses this one sample for
#' every number.
#'
#' @inheritParams fe_fit
#' @return A list: `rows` (row numbers in `data`), `accounting` (rows dropped at each
#'   step), `fe_sizes` (groups per fixed effect) and `drop_singletons`.
#' @examples
#' d <- demo_data("sim_concentrated")
#' estimation_sample(d, fe_spec(x = "fert", y = "yield", fe = c("hh", "year")))$accounting
estimation_sample <- function(data, spec, drop_singletons = TRUE) {
  data <- as.data.frame(data)
  check_spec(spec, data)
  pr <- prepare_spec(data, spec)
  data <- pr$data
  spec <- pr$spec
  n0 <- nrow(data)
  needed <- spec_vars(spec, data)
  ok <- rep(TRUE, n0)
  for (v in needed) {
    col <- data[[v]]
    ok <- ok & !is.na(col)
    if (is.numeric(col)) ok <- ok & is.finite(col)
  }
  if (!is.null(spec$weights)) ok <- ok & (data[[spec$weights]] > 0) %in% TRUE
  rows <- which(ok)
  n_complete <- length(rows)
  if (!n_complete) stop("No rows are complete on the chosen variables.", call. = FALSE)

  n_single <- 0L
  fe_sizes <- NULL
  if (length(spec$fe)) {
    d <- data[rows, needed, drop = FALSE]
    fe_q <- quote_term(spec$fe, names(d))
    m <- tryCatch(
      fit_feols(make_fml(spec$x[1], character(), fe_q), d, spec,
                fixef.rm = if (drop_singletons) "singletons" else "none", tol = 1e-6),
      error = function(e) stop("fixest could not build the sample: ", conditionMessage(e), call. = FALSE)
    )
    kept <- fixest::obs(m)
    n_single <- n_complete - length(kept)
    rows <- rows[kept]
    fe_sizes <- m$fixef_sizes
  }
  accounting <- data.frame(
    step = c("Rows in data", "Dropped: missing or non-finite values (or zero weight)",
             "Dropped: singletons (alone in a FE group)", "Estimation sample"),
    n = c(n0, n0 - n_complete, n_single, length(rows))
  )
  list(rows = rows, accounting = accounting, fe_sizes = fe_sizes,
       drop_singletons = drop_singletons)
}
