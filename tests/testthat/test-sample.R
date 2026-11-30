test_that("singletons are removed iteratively, as in fixest", {
  d <- data.frame(a = c("A1", "A2", "A2", "A3", "A3", "A3", "A4", "A4"),
                  b = c("B1", "B1", "B2", "B2", "B3", "B3", "B3", "B3"))
  d$y <- withr::with_seed(1, rnorm(8))
  d$x <- withr::with_seed(2, rnorm(8))
  s <- estimation_sample(d, fe_spec(x = "x", y = "y", fe = c("a", "b")))
  expect_equal(s$rows, 5:8)
  expect_equal(s$accounting$n, c(8, 0, 4, 4))
  m <- fixest::feols(y ~ x | a + b, d, notes = FALSE)
  expect_equal(stats::nobs(m), length(s$rows))
  s0 <- estimation_sample(d, fe_spec(x = "x", y = "y", fe = c("a", "b")), drop_singletons = FALSE)
  expect_equal(s0$rows, 1:8)
})

test_that("rows missing in any used variable are dropped from every computation", {
  d <- small_panel()
  d$z[c(3, 10)] <- NA
  d$w[20] <- 0
  f <- fe_fit(d, fe_spec(x = "x", y = "y", controls = "z", fe = "a", weights = "w"))
  expect_false(any(c(3, 10, 20) %in% f$rows))
  expect_equal(nrow(f$R_fe), length(f$rows))
  expect_equal(length(f$fwl$x$xt), length(f$rows))
  expect_equal(stats::nobs(f$model), length(f$rows))
})

test_that("a variable absorbed by the FE is flagged, not an error", {
  f <- fe_fit(base_did(), fe_spec(x = c("x1", "treat"), y = "y", fe = c("id", "period")))
  vt <- variance_table(f)
  expect_equal(vt$share_left_fe[vt$variable == "treat"], 0, tolerance = 1e-12)
  expect_match(vt$status[vt$variable == "treat"], "absorbed")
  expect_true(weight_summary(f, "treat")$absorbed)
  expect_equal(fwl_slope(f, "x1"), unname(stats::coef(f$model)["x1"]), tolerance = 1e-8)
})

test_that("absorbed by controls (not by FE alone) is flagged too", {
  d <- small_panel()
  d$x2 <- 2 * d$z + as.numeric(factor(d$a))
  f <- fe_fit(d, fe_spec(x = "x2", controls = "z", fe = "a"))
  vt <- variance_table(f)
  expect_equal(vt$status[vt$variable == "x2"], "fully absorbed by FE + controls")
})

test_that("spec problems are reported in plain words", {
  d <- small_panel()
  p <- check_spec(fe_spec(x = "nope", fe = "a^zz"), d, stop_on_error = FALSE)
  expect_true(any(grepl("not in the data", p)))
  expect_true(any(grepl("unknown column", p)))
  expect_error(fe_fit(d, fe_spec(x = character())), "at least one")
})
