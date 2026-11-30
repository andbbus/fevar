test_that("FWL: slope of y~ on x~ equals the feols coefficient for several FE types", {
  d <- small_panel()
  cases <- list(
    one_way = list(fe = "a", w = NULL),
    two_way = list(fe = c("a", "b"), w = NULL),
    interacted = list(fe = c("a", "b^t"), w = NULL),
    slopes = list(fe = c("a[t]", "b"), w = NULL),
    weighted = list(fe = c("a", "b"), w = "w"),
    no_fe = list(fe = character(), w = NULL)
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    f <- fe_fit(d, fe_spec(x = "x", y = "y", controls = "z", fe = cs$fe, weights = cs$w))
    b <- unname(stats::coef(f$model)["x"])
    expect_equal(fwl_slope(f, "x"), b, tolerance = 1e-8, label = nm)
  }
})

test_that("identifying residuals match lm with explicit dummies (independent of fixest)", {
  d <- small_panel()
  f <- fe_fit(d, fe_spec(x = "x", y = "y", controls = "z", fe = c("a", "b"), weights = "w"))
  dd <- d[f$rows, ]
  r_lm <- stats::resid(stats::lm(x ~ z + factor(a) + factor(b), data = dd, weights = w))
  expect_equal(unname(f$fwl$x$xt), unname(r_lm), tolerance = 1e-7)
  r_lm_fe <- stats::resid(stats::lm(x ~ factor(a) + factor(b), data = dd, weights = w))
  expect_equal(unname(f$R_fe[, "x"]), unname(r_lm_fe), tolerance = 1e-7)
})

test_that("one-way share left equals manual group demeaning and 1 - R2 of x on the FE", {
  d <- small_panel()
  f <- fe_fit(d, fe_spec(x = "x", fe = "a"))
  dd <- d[f$rows, ]
  dm <- dd$x - ave(dd$x, dd$a)
  manual <- sum(dm^2) / sum((dd$x - mean(dd$x))^2)
  vt <- variance_table(f)
  expect_equal(vt$share_left_fe[vt$variable == "x"], manual, tolerance = 1e-10)
  r2 <- fixest::r2(fixest::feols(x ~ 1 | a, dd, notes = FALSE), "r2")
  expect_equal(vt$share_left_fe[vt$variable == "x"], 1 - unname(r2), tolerance = 1e-10)
  expect_equal(vt$sd_within_fe / vt$sd_raw, sqrt(vt$share_left_fe), tolerance = 1e-12)
})

test_that("weights sum to one; equal residuals give effective N = N", {
  d <- small_panel()
  f <- fe_fit(d, fe_spec(x = "x", fe = c("a", "b")))
  expect_equal(sum(id_weights(f, "x")), 1, tolerance = 1e-12)
  e <- data.frame(x = rep(c(1, -1), 10))
  fe0 <- fe_fit(e, fe_spec(x = "x"))
  ws <- weight_summary(fe0, "x")
  expect_equal(ws$eff_n, 20, tolerance = 1e-10)
  expect_equal(ws$max_share, 1 / 20, tolerance = 1e-12)
})

test_that("Shapley contributions add up to the variance removed", {
  d <- small_panel()
  f <- fe_fit(d, fe_spec(x = "x", y = "y", controls = "z", fe = c("a", "b")))
  sh <- shapley_decomp(f, "x")
  vt <- variance_table(f)
  expect_equal(sum(sh$contribution), 1 - vt$share_left_identifying[vt$variable == "x"], tolerance = 1e-8)
  sq <- sequential_decomp(f, "x")
  expect_equal(utils::tail(sq$share_left, 1), vt$share_left_identifying[vt$variable == "x"], tolerance = 1e-8)
  expect_equal(sq$share_left[1], 1)
})
