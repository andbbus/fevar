test_that("x varying within k units: switchers = k, weight concentrated", {
  d <- demo_data("sim_concentrated")
  f <- fe_fit(d, fe_spec(x = "fert", y = "yield", fe = c("hh", "year"), unit = "hh", time = "year"))
  sw <- switcher_table(f, "fert")
  expect_equal(sw$groups_with_variation[sw$fe_term == "hh"], 25)
  expect_equal(sw$groups[sw$fe_term == "hh"], 500)
  ws <- weight_summary(f, "fert")
  expect_lt(ws$eff_share, 0.05)
  expect_lte(ws$n90, 25 * 10)
  # With hh + year FE, non-switchers get small weights (they pin down the year
  # effects); the 25 switching households still hold almost all of it.
  wg <- weight_by_group(f, "fert", "hh")
  expect_equal(attr(wg, "n_groups"), 500)
  expect_gt(sum(wg$weight[1:25]), 0.9)
  # With hh FE only, exactly the 25 switchers carry weight.
  f1 <- fe_fit(d, fe_spec(x = "fert", fe = "hh"))
  expect_equal(sum(weight_by_group(f1, "fert", "hh")$weight > 1e-12), 25)
})

test_that("balance table: implicit means use the identifying weights", {
  d <- demo_data("sim_concentrated")
  f <- fe_fit(d, fe_spec(x = "fert", fe = c("hh", "year")))
  bt <- balance_table(f, "fert", c("hh_size", "region"), term = "hh")
  w <- id_weights(f, "fert")
  hs <- fit_column(f, "hh_size")
  expect_false("hh_size" %in% names(f$data))  # not copied into the fit
  expect_equal(bt$implicit[bt$variable == "hh_size"], sum(w * hs), tolerance = 1e-10)
  expect_equal(bt$nominal[bt$variable == "hh_size"], mean(hs), tolerance = 1e-10)
  sw <- switcher_flag(f, "fert", "hh")
  expect_equal(bt$switchers[bt$variable == "hh_size"], mean(hs[sw]), tolerance = 1e-10)
  # switchers of a term that is not in the spec
  expect_equal(sum(switcher_flag(f, "fert", "village")), nrow(f$data))
  expect_true(all(c("region = R1", "region = R5") %in% bt$variable))
})

test_that("staggered adoption: TWFE puts negative weight on long-treated cells (Jakiela)", {
  d <- demo_data("sim_staggered")
  f <- fe_fit(d, fe_spec(x = "treat", y = "y", fe = c("unit", "t"), unit = "unit", time = "t"))
  nw <- negative_weight_share(f, "treat")
  expect_gt(nw$treated_negative, 0)
  neg <- f$data$treat == 1 & f$fwl$treat$xt < 0
  tr <- f$data$treat == 1
  expect_gt(mean(f$data$t[neg]), mean(f$data$t[tr]))
  expect_true(all(fit_column(f, "cohort")[neg] == 5))
  expect_null(negative_weight_share(fe_fit(d, fe_spec(x = "z", fe = "unit")), "z"))
})

test_that("compare_specs: common sample and shrinking variation", {
  d <- demo_data("sim_concentrated")
  d$rain[1:3] <- NA
  specs <- list(year = fe_spec(x = "fert", y = "yield", fe = "year"),
                hh_year = fe_spec(x = "fert", y = "yield", controls = "rain", fe = c("hh", "year")))
  cmp <- compare_specs(d, specs, common_sample = TRUE)
  expect_equal(length(unique(cmp$table$n)), 1)
  expect_equal(cmp$n_common, nrow(d) - 3)
  expect_lt(cmp$table$share_left_identifying[2], cmp$table$share_left_identifying[1])
  own <- compare_specs(d, specs, common_sample = FALSE)
  expect_equal(own$table$n, c(nrow(d), nrow(d) - 3))
})

test_that("contrib_threshold finds a contributing sample", {
  d <- demo_data("sim_concentrated")
  f <- fe_fit(d, fe_spec(x = "fert", y = "yield", fe = c("hh", "year")))
  ct <- contrib_threshold(f, "fert", tol = 0.05)
  expect_lte(ct$n_contributing, ct$n)
  expect_gte(ct$n_contributing, 25)
  ok <- ct$path[ct$path$k == ct$n_dropped, ]
  expect_true(all(abs(ok$rel_beta) < 0.05 & abs(ok$rel_se) < 0.05))
})
