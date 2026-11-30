# Demo datasets ----------------------------------------------------------------

#' @rdname demo_data
demo_choices <- function() {
  c("Simulated: x varies within few units" = "sim_concentrated",
    "Simulated: staggered adoption (binary treatment)" = "sim_staggered",
    "fixest::base_did (unit-level treatment)" = "base_did",
    "fixest::trade (gravity, 4 FE)" = "trade")
}

#' Demo datasets
#'
#' Small datasets to try fevar: `"sim_concentrated"` (500 households over 10 years, in
#' which fertilizer use varies over time in only 25 households), `"sim_staggered"`
#' (staggered adoption of a binary treatment, with effects that grow over time), and
#' `"base_did"` and `"trade"` from fixest.
#'
#' @param name Name of the dataset; `demo_choices()` lists them.
#' @param seed Seed for the simulated datasets.
#' @return `demo_data()`: a data frame. `demo_choices()`: the names, labelled.
#' @examples
#' demo_choices()
#' head(demo_data("sim_staggered"))
demo_data <- function(name = "sim_concentrated", seed = 1) {
  switch(name,
    base_did = { e <- new.env(); utils::data("base_did", package = "fixest", envir = e); e$base_did },
    trade = { e <- new.env(); utils::data("trade", package = "fixest", envir = e); e$trade },
    sim_concentrated = withr::with_seed(seed, sim_concentrated()),
    sim_staggered = withr::with_seed(seed, sim_staggered()),
    stop("Unknown demo: ", name, call. = FALSE)
  )
}

# 500 households x 10 years in 50 villages. Fertilizer use x changes over time in
# only 25 households (the rest keep a constant level), so with household FE the
# identifying variation sits in 5% of the households.
sim_concentrated <- function(n_units = 500, n_t = 10, k_switch = 25) {
  unit <- rep(seq_len(n_units), each = n_t)
  year <- rep(2010 + seq_len(n_t) - 1, times = n_units)
  village <- (unit - 1) %/% 10 + 1
  a_i <- stats::rnorm(n_units)
  hh_size <- round(pmax(1, 4 + 1.5 * a_i + stats::rnorm(n_units)))
  switcher <- unit %in% sample(n_units, k_switch)
  level <- 2 + a_i + stats::rnorm(n_units, sd = 0.5)
  x <- level[unit] + ifelse(switcher, stats::rnorm(length(unit), sd = 1), 0)
  g_t <- stats::rnorm(n_t)
  y <- 1 + 0.5 * x + 2 * a_i[unit] + g_t[year - 2009] + stats::rnorm(length(unit))
  data.frame(hh = unit, village = village, year = year, fert = x, yield = y,
             hh_size = hh_size[unit], rain = stats::rnorm(length(unit)) + g_t[year - 2009],
             region = paste0("R", (village - 1) %/% 10 + 1))
}

# 200 units x 20 periods, adoption cohorts at t = 5, 10, 15 and never; effects
# grow with time since adoption (where TWFE puts negative weight on early adopters).
sim_staggered <- function(n_units = 200, n_t = 20) {
  unit <- rep(seq_len(n_units), each = n_t)
  t <- rep(seq_len(n_t), times = n_units)
  cohort_u <- sample(c(5, 10, 15, Inf), n_units, replace = TRUE)
  cohort <- cohort_u[unit]
  treat <- as.numeric(t >= cohort)
  effect <- ifelse(treat == 1, 0.3 * (t - cohort + 1), 0)
  y <- stats::rnorm(n_units)[unit] + 0.1 * t + effect + stats::rnorm(length(unit), sd = 0.5)
  data.frame(unit = unit, t = t, cohort = ifelse(is.finite(cohort), cohort, 0),
             treat = treat, y = y, z = stats::rnorm(length(unit)))
}
