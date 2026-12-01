# The change amip() uses for each group is, by definition, minus the derivative of
# beta with respect to that group's data weights: refit with the group's weights
# multiplied by 1 - eps and compare (beta(eps) - beta) / eps.
numeric_change <- function(refit, base_w, in_g, eps) {
  w <- base_w
  w[in_g] <- w[in_g] * (1 - eps)
  (refit(w) - refit(base_w)) / eps
}

test_that("amip changes are the derivative of beta with respect to the group's weights", {
  # OLS with two-way FE and a control, grouped by the unit FE.
  d <- base_did()
  m <- fixest::feols(y ~ x1 + treat:post | id + period, d, cluster = ~id)
  f <- suppressMessages(fevar(m, x = "treat:post"))
  ks <- resolve_group(f, "id")
  ch <- amip_changes(f, resolve_x(f, "treat:post"), ks)
  ols <- function(w) unname(stats::coef(fixest::feols(y ~ x1 + treat:post | id + period, d, weights = w))["treat:post"])
  for (g in utils::head(order(-abs(ch)), 3)) {
    expect_equal(ch[g], numeric_change(ols, rep(1, nrow(d)), as.character(d$id) == ks$labels[g], 1e-6),
                 tolerance = 1e-4)
  }
  expect_equal(sum(ch), 0, tolerance = 1e-8)

  # Prior weights.
  p <- small_panel()
  mw <- fixest::feols(y ~ x + z | a + b, p, weights = ~w)
  fw <- suppressMessages(fevar(mw))
  kw <- resolve_group(fw, "a")
  chw <- amip_changes(fw, "x", kw)
  wls <- function(w) unname(stats::coef(fixest::feols(y ~ x + z | a + b, p, weights = w))["x"])
  for (g in utils::head(order(-abs(chw)), 2)) {
    expect_equal(chw[g], numeric_change(wls, p$w, p$a == kw$labels[g], 1e-6), tolerance = 1e-4)
  }

  # Poisson: the changes use the working weights.
  d$n <- withr::with_seed(2, stats::rpois(nrow(d), exp(0.5 + 0.05 * d$x1)))
  mp <- fixest::fepois(n ~ x1 | id + period, d, glm.tol = 1e-11, fixef.tol = 1e-11)
  fp <- suppressMessages(fevar(mp))
  kp <- resolve_group(fp, "id")
  chp <- amip_changes(fp, "x1", kp)
  pois <- function(w) unname(stats::coef(fixest::fepois(n ~ x1 | id + period, d, weights = w,
                                                         glm.tol = 1e-11, fixef.tol = 1e-11))["x1"])
  for (g in utils::head(order(-abs(chp)), 2)) {
    expect_equal(chp[g], numeric_change(pois, rep(1, nrow(d)), as.character(d$id) == kp$labels[g], 1e-5),
                 tolerance = 1e-3)
  }
})

test_that("amip counts: the linear path crosses each threshold at the count, and the refit matches feols", {
  d <- demo_data("sim_concentrated")
  m <- fixest::feols(yield ~ fert + rain | hh + year, d, cluster = ~village)
  f <- suppressMessages(fevar(m, x = c("fert", "rain")))
  a <- amip(f, x = "rain", group = "hh")
  tb <- a$table
  path <- a$path$t0_k
  # rain is not significant on the full sample: nothing to drop for that threshold.
  expect_lt(abs(tb$t[1]), a$critical)
  expect_equal(tb$units[tb$threshold == "significance"], 0L)
  for (th in c("sign", "opposite")) {
    k <- tb$units[tb$threshold == th]
    target <- if (th == "sign") 0 else -a$critical
    expect_false(is.na(k))
    expect_lte(path[k + 1], target)
    expect_gt(path[k], target)
    expect_equal(tb$obs[tb$threshold == th], 10L * k)           # 10 years per household
    expect_equal(tb$units_share[tb$threshold == th], k / 500)
    # The refit without the set is feols on the remaining households.
    out <- a$sets$rain$label[seq_len(k)]
    m2 <- fixest::feols(yield ~ fert + rain | hh + year, d[!as.character(d$hh) %in% out, ], cluster = ~village)
    ct <- fixest::coeftable(m2)
    expect_equal(tb$refit_beta[tb$threshold == th], unname(ct["rain", 1]), tolerance = 1e-6)
    expect_equal(tb$refit_p[tb$threshold == th], unname(ct["rain", 4]), tolerance = 1e-6)
    expect_true(tb$reached[tb$threshold == th])
  }
  # The path is the full-sample estimate plus the sorted changes, in full-sample SEs.
  expect_equal(a$path$beta[1], tb$beta[1])
  expect_equal(diff(a$path$beta[1:4]), a$sets$rain$change[1:3])

  # fert: the households that pull it towards zero are not enough.
  b <- amip(f, x = "fert", group = "hh", refit = FALSE)
  expect_true(all(is.na(b$table$units)))
  expect_equal(nrow(b$sets$fert), 0L)
})

test_that("the critical value is the one behind the model's own p-values", {
  m <- fixest::feols(y ~ x1 | id + period, base_did(), cluster = ~id)
  ct <- fixest::coeftable(m)
  df <- fixest::degrees_freedom(m, "t")
  expect_equal(2 * stats::pt(-abs(ct[1, 3]), df), unname(ct[1, 4]))
  expect_equal(critical_value(m, 0.95), stats::qt(0.975, df))
  d <- base_did()
  d$n <- withr::with_seed(2, stats::rpois(nrow(d), exp(0.5 + 0.05 * d$x1)))
  mp <- fixest::fepois(n ~ x1 | id + period, d)
  expect_equal(colnames(fixest::coeftable(mp))[3], "z value")
  expect_equal(critical_value(mp, 0.9), stats::qnorm(0.95))
})

test_that("amip prints, plots, and takes a fixest model with several coefficients", {
  d <- demo_data("sim_concentrated")
  m <- fixest::feols(yield ~ fert + rain | hh + year, d, cluster = ~village)
  expect_message(a <- amip(m, x = c("fert", "rain"), group = "hh", refit = FALSE), "fixest model")
  expect_setequal(unique(a$table$coefficient), c("fert", "rain"))
  expect_equal(nrow(a$table), 6L)
  expect_output(print(a), "sign flips")
  expect_output(print(a), "not reached")
  f <- suppressMessages(fevar(m, x = c("fert", "rain")))
  v <- amip(f, group = "village", name = c("village", "villages"), refit = FALSE)
  p <- plot_amip(households = a, villages = v)
  b <- ggplot2::ggplot_build(p)
  expect_equal(length(unique(b$data[[3]]$PANEL)), 2L)
  expect_true(grepl("Standard error held", p$labels$subtitle))
  expect_s3_class(ggplot2::ggplot_build(plot(a, k_max = 15)), "ggplot_built")
  expect_error(plot_amip(f), "amip")
  expect_error(amip(f, level = 2), "level")
})
