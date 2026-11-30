test_that("numeric x numeric interaction matches fixest's own a:b", {
  d <- base_did()
  f <- fe_fit(d, fe_spec(x = "treat:post", y = "y", controls = c("treat", "post"), fe = c("id", "period")))
  expect_equal(f$spec$x, "treat_x_post")
  expect_equal(unname(x_labels(f$spec)), "treat × post")
  native <- fixest::feols(y ~ treat:post | id + period, d, notes = FALSE)
  expect_equal(beta_se(f, "treat_x_post")[["beta"]], unname(stats::coef(native)[1]), tolerance = 1e-8)
  expect_equal(fwl_slope(f, "treat_x_post"), beta_se(f, "treat_x_post")[["beta"]], tolerance = 1e-8)
  vt <- variance_table(f)
  expect_equal(vt$status[vt$variable == "treat_x_post"], "ok")
  expect_lt(vt$share_left_identifying[vt$variable == "treat_x_post"], 1)
})

test_that("numeric x categorical: one term per category, reference dropped with the main effect", {
  d <- demo_data("sim_concentrated")
  f <- fe_fit(d, fe_spec(x = c("fert", "fert:region"), y = "yield", fe = c("hh", "year")))
  expect_equal(f$spec$x, c("fert", paste0("fert_x_region_R", 2:5)))
  expect_equal(f$spec$interactions[[1]]$reference, "R1")
  native <- fixest::feols(yield ~ fert + i(region, fert, ref = "R1") | hh + year, d, notes = FALSE)
  ours <- vapply(f$spec$x, function(x) beta_se(f, x)[["beta"]], numeric(1))
  expect_equal(unname(ours), unname(stats::coef(native)), tolerance = 1e-8)
  for (x in f$spec$x) expect_equal(fwl_slope(f, x), beta_se(f, x)[["beta"]], tolerance = 1e-8)
})

test_that("without the main effect every category is kept", {
  d <- demo_data("sim_concentrated")
  f <- fe_fit(d, fe_spec(x = "fert:region", y = "yield", fe = c("hh", "year")))
  expect_length(f$spec$x, 5)
  expect_null(f$spec$interactions[[1]]$reference)
  native <- fixest::feols(yield ~ i(region, fert) | hh + year, d, notes = FALSE)
  ours <- vapply(f$spec$x, function(x) beta_se(f, x)[["beta"]], numeric(1))
  expect_equal(unname(ours), unname(stats::coef(native)), tolerance = 1e-8)
})

test_that("i. treats a numeric code as categorical; c. forces numeric", {
  d <- demo_data("sim_concentrated")
  d$rcode <- as.integer(factor(d$region))
  expect_length(fe_fit(d, fe_spec(x = "fert:i.rcode", fe = "year"))$spec$x, 5)
  expect_equal(fe_fit(d, fe_spec(x = "fert:rcode", fe = "year"))$spec$x, "fert_x_rcode")
  expect_equal(fe_fit(d, fe_spec(x = "fert:c.rain", fe = "year"))$spec$x, "fert_x_rain")
})

test_that("interaction problems are reported in plain words", {
  d <- demo_data("sim_concentrated")
  d$g2 <- ifelse(d$hh %% 2 == 0, "a", "b")
  p <- function(t) check_spec(fe_spec(x = t), d, stop_on_error = FALSE)
  expect_match(p("fert:nope"), "unknown column")
  expect_match(p("region:g2"), "only categorical")
  expect_match(p("fert:region:g2"), "more than one categorical")
  expect_match(p("fert:i.village"), "at most 30")
  expect_error(fe_fit(d, fe_spec(x = "fert:nope")), "unknown column")
})

test_that("generated code, compare and export work with interactions", {
  d <- base_did()
  s <- fe_spec(x = c("x1", "x1:treat"), y = "y", fe = c("id", "period"))
  f <- fe_fit(d, s)
  env <- new.env()
  env$df <- d
  eval(parse(text = r_code(f$spec, "df")), envir = env)
  expect_equal(env$slope, beta_se(f, "x1_x_treat")[["beta"]], tolerance = 1e-8)
  expect_error(r_code(s, "df"), "pass the spec of a fit")
  cmp <- compare_specs(d, list(a = s, b = fe_spec(x = c("x1", "x1:treat"), y = "y", fe = "id")))
  expect_equal(sort(unique(as.character(cmp$table$x))), c("x1", "x1_x_treat"))
  e <- export_table(f)
  expect_true("x1_x_treat_weight" %in% names(e))
  expect_equal(export_table(f)$x1_x_treat, d$x1[f$rows] * d$treat[f$rows])
})

test_that("the sidebar builder adds interactions and main effects", {
  shiny::testServer(app_server, {
    session$setInputs(`data-source` = "demo", `data-demo` = "base_did")
    session$setInputs(`spec-x` = "x1", `spec-y` = "y", `spec-controls` = character(), `spec-fe` = c("id", "period"))
    session$setInputs(`spec-int_vars` = c("treat", "post"), `spec-int_target` = "x", `spec-int_main` = TRUE, `spec-int_add` = 1)
    # (testServer does not echo updateSelectizeInput back, so set what the browser would send)
    session$setInputs(`spec-x` = c("x1", "treat:post"), `spec-controls` = c("treat", "post"),
                      `spec-unit` = "", `spec-time` = "", `spec-cluster` = "", `spec-weights` = "",
                      `spec-drop_singletons` = TRUE, `spec-run` = 1)
    expect_equal(fit()$spec$x, c("x1", "treat_x_post"))
    session$setInputs(`fwl-x` = "treat_x_post", `fwl-display` = "points", `fwl-nbins` = 20, `fwl-means` = TRUE, `fwl-color` = FALSE)
    expect_no_error(output[["fwl-plot"]])
  })
})

test_that("the same interaction reuses its column; an unrelated column is never overwritten", {
  d <- base_did()
  p1 <- prepare_spec(d, fe_spec(x = "x1:treat"))
  p2 <- prepare_spec(p1$data, fe_spec(x = "treat:x1"))
  expect_equal(p2$spec$x, "x1_x_treat")
  d$x1_x_treat <- 0
  p3 <- prepare_spec(d, fe_spec(x = "x1:treat"))
  expect_equal(p3$spec$x, "x1_x_treat_1")
  expect_true(all(p3$data$x1_x_treat == 0))
})
