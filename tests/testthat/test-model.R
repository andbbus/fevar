# fevar(): a model from the user's own script -------------------------------------

did <- function() fixest::base_did

test_that("fevar() reproduces the model and matches fe_fit() on the same spec", {
  d <- did()
  m <- fixest::feols(y ~ x1 | id + period, d, cluster = ~id)
  f <- fevar(m)
  expect_s3_class(f, "fevar_fit")
  expect_equal(fwl_slope(f), unname(coef(m)["x1"]), tolerance = 1e-8)
  expect_equal(beta_se(f, "x1")[["se"]], unname(fixest::se(m)["x1"]), tolerance = 1e-6)
  g <- fe_fit(d, fe_spec(x = "x1", y = "y", fe = c("id", "period"), cluster = "id"))
  expect_equal(id_weights(f), id_weights(g), tolerance = 1e-10)
  expect_equal(weight_summary(f, "x1"), weight_summary(g, "x1"), tolerance = 1e-10)
  expect_equal(switcher_table(f), switcher_table(g))
  # Any column of the data is reachable (groups, balance), not only the model's.
  expect_equal(nrow(weight_by_group(f, group = "treat")), 2)
  expect_true(length(utils::capture.output(print(f))) < 10)
})

test_that("i(), log(y), weights, subset and an a:b coefficient carry over", {
  d <- did()
  m <- fixest::feols(log(abs(y) + 1) ~ x1:treat + x1 + i(period, ref = 1) | id, d,
                     weights = ~ I(abs(x1) + 1), subset = ~ period != 3, vcov = "hetero")
  f <- fevar(m, x = c("x1:treat", "x1"))
  expect_equal(nrow(f$data), stats::nobs(m))
  expect_equal(f$rows, fixest::obs(m))
  for (k in c("x1:treat", "x1")) {
    expect_equal(fwl_slope(f, k), unname(coef(m)[k]), tolerance = 1e-8)
    expect_equal(beta_se(f, k)[["se"]], unname(fixest::se(m)[k]), tolerance = 1e-6)
  }
  expect_equal(var_label(f, resolve_x(f, "x1:treat")), "x1:treat")
  expect_error(weight_summary(f, "period::2"), "not a variable of interest")
})

test_that("influence_table(): contributions sum to beta, refits are exact", {
  d <- did()
  m <- fixest::feols(y ~ x1 + i(period, ref = 1) | id, d, weights = ~ I(abs(x1) + 1), cluster = ~id)
  f <- fevar(m)
  inf <- influence_table(f, group = "id", refit = 3)
  expect_equal(sum(inf$contribution), unname(coef(m)["x1"]), tolerance = 1e-8)
  expect_equal(sum(inf$weight), 1, tolerance = 1e-12)
  expect_equal(sum(!is.na(inf$beta_without)), 3)
  g <- inf$group[1]
  m_g <- fixest::feols(y ~ x1 + i(period, ref = 1) | id, d[d$id != g, ], weights = ~ I(abs(x1) + 1), cluster = ~id)
  expect_equal(inf$beta_without[1], unname(coef(m_g)["x1"]), tolerance = 1e-6)
  expect_equal(inf$se_without[1], unname(fixest::se(m_g)["x1"]), tolerance = 1e-4)
  expect_equal(inf$change_se[1], (inf$beta_without[1] - coef(m)[["x1"]]) / fixest::se(m)[["x1"]], tolerance = 1e-5)
  # One row per observation: refit without that row.
  io <- influence_table(f, refit = 1)
  expect_equal(nrow(io), stats::nobs(m))
  r <- io$row[1]
  m_r <- fixest::feols(y ~ x1 + i(period, ref = 1) | id, d[-r, ], weights = ~ I(abs(x1) + 1), cluster = ~id)
  expect_equal(io$beta_without[1], unname(coef(m_r)["x1"]), tolerance = 1e-6)
  expect_s3_class(plot_influence(inf), "ggplot")
})

test_that("varying slopes and fixef.rm = 'none' keep the model's sample", {
  d <- did()
  d1 <- d[!(d$id == 1 & d$period > 1), ]               # id 1 becomes a singleton
  m <- fixest::feols(y ~ x1 | id + period, d1, fixef.rm = "none")
  f <- fevar(m)
  expect_equal(nrow(f$data), stats::nobs(m))
  expect_equal(fwl_slope(f), unname(coef(m)["x1"]), tolerance = 1e-8)
  ms <- fixest::feols(y ~ x1 | id[period], d)
  fs <- fevar(ms)
  expect_equal(fwl_slope(fs), unname(coef(ms)["x1"]), tolerance = 1e-8)
  expect_equal(beta_se(fs, "x1")[["se"]], unname(fixest::se(ms)["x1"]), tolerance = 1e-6)
})

test_that("data = works when the model's data is not reachable, and for a data.table", {
  d <- did()
  dd <- data.table::as.data.table(d)
  m <- fixest::feols(y ~ x1 | id + period, dd)
  rm(dd)                                    # the model's data is gone
  expect_error(fevar(m), "data =")
  f <- fevar(m, data = data.table::as.data.table(d))
  expect_equal(fwl_slope(f), unname(coef(m)["x1"]), tolerance = 1e-8)
  expect_error(fevar(m, data = d[1:10, ]), "rows")
})

test_that("functions take the feols() model directly too; other objects get a clear error", {
  d <- did()
  m <- fixest::feols(y ~ x1 + treat:post | id + period, d, cluster = ~id)
  f <- fevar(m)
  expect_message(ws <- weight_summary(m), "f <- fevar\\(model\\)")
  expect_equal(ws, weight_summary(f))
  expect_message(ws2 <- weight_summary(m, "treat:post"), "fevar")
  expect_equal(ws2, weight_summary(fevar(m, x = "treat:post")))
  expect_message(inf <- influence_table(m, group = "id", refit = 1), "fevar")
  expect_equal(sum(inf$contribution), unname(coef(m)["x1"]), tolerance = 1e-8)
  expect_error(weight_summary(d), "fevar\\(model\\)")
  expect_error(influence_table(d), "fevar\\(model\\)")
})

test_that("data changed after the model was estimated: a warning, not silence", {
  d <- did()
  m <- fixest::feols(y ~ x1 | id + period, d)
  d$y <- d$y + 2 * d$x1                      # same rows, different values
  expect_warning(fevar(m), "data changed")
})

test_that("unsupported models are refused with a clear message", {
  d <- did()
  expect_error(fevar(fixest::feols(c(y, x1) ~ post | id, d)), "multiple estimation")
  expect_error(fevar(fixest::feols(y ~ 1 | id | x1 ~ post, d)), "IV")
  expect_error(fevar(suppressWarnings(fixest::fenegbin(round(abs(y)) ~ x1 | id, d))), "Supported")
  expect_error(fevar(fixest::feols(y ~ x1 | id, d), x = "nope"), "Not a coefficient")
  expect_error(fevar(lm(y ~ x1, d)), "fixest")
})

test_that("influence_table(): refit = 'all' and the direction option", {
  d <- did()
  m <- fixest::feols(y ~ x1 + i(period, ref = 1) | id, d, cluster = ~id)
  f <- fevar(m)
  b <- unname(coef(m)["x1"])
  ia <- influence_table(f, group = "id", refit = "all")
  expect_false(anyNA(ia$beta_without))
  expect_equal(abs(ia$change[1]), max(abs(ia$change)))
  g <- ia$group[17]
  m_g <- fixest::feols(y ~ x1 + i(period, ref = 1) | id, d[d$id != g, ], cluster = ~id)
  expect_equal(ia$beta_without[17], unname(coef(m_g)["x1"]), tolerance = 1e-6)
  tz <- influence_table(f, group = "id", refit = "all", direction = "toward_zero")
  expect_equal(-sign(b) * tz$change[1], max(-sign(b) * tz$change))
  expect_true(sign(tz$change[1]) == -sign(b))
  expect_equal(attr(tz, "direction"), "toward_zero")
  expect_s3_class(plot_influence(tz), "ggplot")
})

test_that("refit = 'all' on thousands of observations asks for an explicit number", {
  set.seed(4)
  big <- data.frame(id = rep(1:700, each = 9), t = rep(1:9, 700))
  big$x <- rnorm(nrow(big)); big$y <- big$x + rnorm(nrow(big))
  f <- fevar(fixest::feols(y ~ x | id + t, big))
  expect_error(influence_table(f, refit = "all"), "Pass a number")
  expect_equal(sum(!is.na(influence_table(f, refit = 2)$beta_without)), 2)
})

test_that("drop_influential(): greedy joint drops match brute force, models for etable()", {
  d <- did()
  fml <- y ~ x1 + i(period, ref = 1) | id
  m <- fixest::feols(fml, d, cluster = ~id)
  f <- fevar(m)
  b <- unname(coef(m)["x1"])
  dr <- drop_influential(f, group = "id", k = 2, candidates = "all")
  expect_s3_class(dr, "fevar_drops")
  expect_equal(nrow(dr$steps), 3)
  # Step 1 = the single id whose removal moves beta most towards zero.
  tz <- influence_table(f, group = "id", refit = "all", direction = "toward_zero")
  expect_equal(dr$dropped[1], tz$group[1])
  # Step 2 = the best second id given the first, by brute force.
  ids <- setdiff(unique(d$id), as.numeric(dr$dropped[1]))
  b2 <- vapply(ids, function(g) unname(coef(fixest::feols(fml, d[!d$id %in% c(as.numeric(dr$dropped[1]), g), ]))["x1"]), 0)
  best <- if (b > 0) which.min(b2) else which.max(b2)
  expect_equal(as.numeric(dr$dropped[2]), ids[best])
  expect_equal(dr$steps$beta[3], b2[best], tolerance = 1e-6)
  # The models re-estimate the user's own call (names, clustering) on each subsample.
  expect_named(dr$models, c("Full sample", "Drop 1", "Drop 2"))
  expect_equal(unname(coef(dr$models[["Full sample"]])["x1"]), b, tolerance = 1e-8)
  expect_equal(unname(coef(dr$models[["Drop 2"]])["x1"]), dr$steps$beta[3], tolerance = 1e-6)
  expect_equal(unname(fixest::se(dr$models[["Drop 2"]])["x1"]), dr$steps$se[3], tolerance = 1e-5)
  expect_equal(stats::nobs(dr$models[["Drop 2"]]), nrow(d) - sum(d$id %in% as.numeric(dr$dropped)))
  expect_equal(sort(dr$rows), which(d$id %in% as.numeric(dr$dropped)))
  expect_no_error(fixest::etable(dr$models))
  expect_output(print(dr), "towards zero")
  # Either direction: drops move away from the full-sample estimate, never cancel.
  de <- drop_influential(f, group = "id", k = 2, direction = "either", candidates = "all")
  expect_gte(abs(de$steps$change[3]), abs(de$steps$change[2]) - 1e-12)
  # plot_drops(): the estimate and interval of each step's model, as confint()/etable() give them.
  p <- plot_drops(dr)
  expect_s3_class(p, "ggplot")
  pd <- p$data
  expect_equal(pd$step, 0:2)
  expect_equal(pd$beta, dr$steps$beta, tolerance = 1e-6)
  for (j in 1:3) {
    ci <- confint(dr$models[[j]], "x1")
    expect_equal(c(pd$lo[j], pd$hi[j]), unname(unlist(ci[1, ])), tolerance = 1e-10)
  }
  expect_equal(pd$p, dr$steps$p, tolerance = 1e-5)
  expect_equal(pd$dropped[2:3], paste("id", dr$dropped))
  ci90 <- confint(dr$models[[3]], "x1", level = 0.9)
  expect_equal(plot_drops(dr, level = 0.9)$data$lo[3], ci90[1, 1], tolerance = 1e-10)
  expect_no_error(ggplot2::ggplot_build(p))
  expect_s3_class(plot(dr), "ggplot")
  # Several sequences in one plot; the legend names come from the arguments or the direction.
  p2 <- plot_drops(`towards zero` = dr, either = de)
  expect_equal(levels(p2$data$series), c("towards zero", "either"))
  expect_equal(nrow(p2$data), 6)
  expect_no_error(ggplot2::ggplot_build(p2))
  expect_equal(levels(plot_drops(dr, de)$data$series), c("id groups (towards zero)", "id groups (either direction)"))
  expect_error(plot_drops(f), "drop_influential")
  expect_error(plot_drops(dr, level = 95), "between 0 and 1")
})

test_that("drop_influential() works on fe_fit() fits and on single observations", {
  d <- did()
  g <- fe_fit(d, fe_spec(x = "x1", y = "y", fe = c("id", "period"), cluster = "id"))
  dr <- drop_influential(g, k = 2, candidates = 5)
  expect_equal(nrow(dr$steps), 3)
  expect_true(all(grepl("^row ", dr$dropped)))
  pd <- plot_drops(dr)$data   # fevar's own models (internal names): still found
  expect_equal(pd$beta, dr$steps$beta, tolerance = 1e-8)
  expect_true(all(nzchar(pd$vcov_type)))
  expect_equal(stats::nobs(dr$models[["Drop 2"]]), nrow(d) - 2)
  expect_equal(unname(coef(dr$models[["Drop 2"]])["x1"]), dr$steps$beta[3], tolerance = 1e-8)
})

# Poisson and other GLMs ------------------------------------------------------------

pois_data <- function() {
  withr::with_seed(1, {
    d <- fixest::base_did
    d$area <- runif(nrow(d), 1, 3)
    d$age <- runif(nrow(d), 20, 60)
    d$pw <- runif(nrow(d), 0.5, 2)
    d$cnt <- rpois(nrow(d), d$area * exp(-0.5 + 0.25 * d$x1 / 3 + 0.3 * d$treat * d$post))
    d
  })
}

test_that("fepois(): offset, weights, clustering, x^2 - coefficient, SE and refits match fepois()", {
  d <- pois_data()
  fml <- cnt ~ treat:post + x1 + age^2 | id + period
  m <- fixest::fepois(fml, d, offset = ~log(area), weights = ~pw, cluster = ~id)
  expect_silent(f <- fevar(m, x = "treat:post"))
  b <- coef(m)[["treat:post"]]
  expect_equal(fwl_slope(f), b, tolerance = 1e-7)
  expect_equal(beta_se(f, "treat:post")[["se"]], fixest::se(m)[["treat:post"]], tolerance = 1e-6)
  expect_equal(sum(id_weights(f)), 1, tolerance = 1e-12)
  inf <- influence_table(f, group = "id", refit = 2)
  expect_equal(sum(inf$contribution), b, tolerance = 1e-7)
  g <- inf$group[1]
  m_g <- fixest::fepois(fml, d[d$id != g, ], offset = ~log(area), weights = ~pw, cluster = ~id)
  expect_equal(inf$beta_without[1], coef(m_g)[["treat:post"]], tolerance = 1e-6)
  expect_equal(inf$se_without[1], fixest::se(m_g)[["treat:post"]], tolerance = 1e-5)
  # Nominal means use the prior weights, not the working weights.
  bt <- balance_table(f, vars = "age")
  expect_equal(bt$nominal, weighted.mean(d$age[fixest::obs(m)], d$pw[fixest::obs(m)]), tolerance = 1e-10)
  # Joint drops: step 1 = the id whose removal pulls beta most towards zero, by brute force.
  dr <- drop_influential(f, group = "id", k = 2, candidates = "all")
  ids <- unique(d$id)
  b1 <- vapply(ids, function(i) coef(fixest::fepois(fml, d[d$id != i, ], offset = ~log(area),
                                                     weights = ~pw))[["treat:post"]], 0)
  expect_equal(as.numeric(dr$dropped[1]), ids[which.min(sign(b) * b1)])
  # The models are the user's own call: same names (no I(I(age^2))), same clustering.
  expect_equal(names(coef(dr$models[["Full sample"]])), names(coef(m)))
  expect_equal(coef(dr$models[["Drop 2"]])[["treat:post"]], dr$steps$beta[3], tolerance = 1e-6)
  expect_equal(fixest::se(dr$models[["Drop 2"]])[["treat:post"]], dr$steps$se[3], tolerance = 1e-5)
  # Poisson intervals are normal ones, as fixest reports them.
  pd <- plot_drops(dr)$data
  expect_equal(pd$lo[1], b - qnorm(0.975) * fixest::se(m)[["treat:post"]], tolerance = 1e-6)
  expect_equal(pd$hi[3], unname(unlist(confint(dr$models[[3]], "treat:post")))[2], tolerance = 1e-10)
})

test_that("a model taken from a csw0() list is analysed and re-estimated on its own", {
  d <- pois_data()
  mm <- fixest::fepois(cnt ~ x1 + csw0(treat:post, age^2) | id + period, d, offset = ~log(area), cluster = ~id)
  m <- mm[[3]]
  f <- fevar(m, x = "treat:post")
  expect_equal(fwl_slope(f), coef(m)[["treat:post"]], tolerance = 1e-7)
  dr <- drop_influential(f, group = "id", k = 1)
  expect_s3_class(dr$models[[1]], "fixest")
  expect_setequal(names(coef(dr$models[[1]])), names(coef(m)))
  expect_equal(coef(dr$models[[1]])[["treat:post"]], coef(m)[["treat:post"]], tolerance = 1e-6)
})

test_that("feglm() logit and models without fixed effects", {
  d <- pois_data()
  d$yb <- as.integer(d$y > stats::median(d$y))
  ml <- fixest::feglm(yb ~ x1 + treat:post | id, d, family = "logit")
  fl <- fevar(ml)
  expect_equal(fwl_slope(fl), coef(ml)[["x1"]], tolerance = 1e-7)
  inf <- influence_table(fl, group = "period", refit = 1)
  p1 <- inf$group[1]
  m_p <- fixest::feglm(yb ~ x1 + treat:post | id, d[d$period != p1, ], family = "logit")
  expect_equal(inf$beta_without[1], coef(m_p)[["x1"]], tolerance = 1e-6)
  m0 <- fixest::feols(y ~ x1 + treat, d)
  expect_equal(fwl_slope(fevar(m0)), coef(m0)[["x1"]], tolerance = 1e-8)
  mp <- fixest::fepois(cnt ~ x1 + treat, d, offset = ~log(area))
  expect_equal(fwl_slope(fevar(mp)), coef(mp)[["x1"]], tolerance = 1e-7)
})

test_that("csw0() quirks: a variable written twice, NAs in a later block with an offset", {
  d <- pois_data()
  d$male <- withr::with_seed(2, rbinom(nrow(d), 1, 0.5))
  # 'male' twice: fixest keeps its coefficient but model.matrix() drops the column.
  mm <- suppressMessages(fixest::fepois(cnt ~ x1 + male + csw0(male + age, area) | id + period, d,
                                        offset = ~log(area)))
  for (k in 2:3) {
    f <- fevar(mm[[k]], x = "male")
    expect_equal(fwl_slope(f), coef(mm[[k]])[["male"]], tolerance = 1e-7)
  }
  # NAs only in the last block: each model has its own sample, and the offset
  # stored in the model belongs to another one.
  d$age[withr::with_seed(3, sample(nrow(d), 200))] <- NA
  mm <- fixest::fepois(cnt ~ x1 + csw0(treat:post, age^2) | id + period, d, offset = ~log(area), cluster = ~id)
  m <- mm[[3]]
  expect_lt(stats::nobs(m), nrow(d))
  f <- fevar(m, x = "treat:post")
  expect_equal(f$data[[f$spec$glm$offset]], log(d$area[fixest::obs(m)]), tolerance = 1e-10)
  expect_equal(fwl_slope(f), coef(m)[["treat:post"]], tolerance = 1e-7)
  expect_equal(beta_se(f, "treat:post")[["se"]], fixest::se(m)[["treat:post"]], tolerance = 1e-4)
  dr <- drop_influential(f, group = "id", k = 1, candidates = 3)
  expect_true(same_estimate(f, resolve_x(f, "treat:post"), dr$models[[1]]))
  expect_equal(stats::nobs(dr$models[[1]]), stats::nobs(m))
})

# feols() with an offset --------------------------------------------------------------

test_that("feols() with an offset: coefficient, SE, influence and drops match feols()", {
  d <- pois_data()
  # An offset correlated with x1, so that ignoring it would change the coefficient.
  d$off <- 3 * log(d$area) + 0.5 * d$x1
  fml <- y ~ x1 + treat:post | id + period
  m <- fixest::feols(fml, d, offset = ~off, weights = ~pw, cluster = ~id)
  b <- coef(m)[["x1"]]
  expect_gt(abs(b - coef(fixest::feols(fml, d, weights = ~pw))[["x1"]]), 0.1)
  expect_silent(f <- fevar(m))
  expect_equal(fwl_slope(f), b, tolerance = 1e-8)
  expect_equal(beta_se(f, "x1")[["se"]], fixest::se(m)[["x1"]], tolerance = 1e-6)
  # The outcome is y - offset, and says so; the data's y is untouched.
  expect_equal(f$data[[f$spec$y]], d$y - d$off, tolerance = 1e-10)
  expect_equal(var_label(f, f$spec$y), "y minus offset")
  expect_equal(fit_column(f, "y"), d$y)

  inf <- influence_table(f, group = "id", refit = 2)
  expect_equal(sum(inf$contribution), b, tolerance = 1e-8)
  m_g <- fixest::feols(fml, d[d$id != inf$group[1], ], offset = ~off, weights = ~pw, cluster = ~id)
  expect_equal(inf$beta_without[1], coef(m_g)[["x1"]], tolerance = 1e-7)
  expect_equal(inf$se_without[1], fixest::se(m_g)[["x1"]], tolerance = 1e-6)

  expect_silent(dr <- drop_influential(f, group = "id", k = 2, candidates = 3))
  expect_equal(names(coef(dr$models[["Full sample"]])), names(coef(m)))
  expect_equal(coef(dr$models[["Drop 2"]])[["x1"]], dr$steps$beta[3], tolerance = 1e-7)
  expect_equal(fixest::se(dr$models[["Drop 2"]])[["x1"]], dr$steps$se[3], tolerance = 1e-6)
})

test_that("feols() offsets: a vector, no fixed effects, log(y), csw0() and split lists, a NULL offset", {
  d <- pois_data()
  d$off <- 3 * log(d$area) + 0.5 * d$x1
  d$y_pos <- exp(d$y / 10)
  ok <- function(m, x = "x1") {
    expect_silent(f <- fevar(m, x = x))
    expect_equal(fwl_slope(f), coef(m)[[x]], tolerance = 1e-7)
    f
  }
  ok(fixest::feols(y ~ x1 | id, d, offset = d$off))
  ok(fixest::feols(y ~ x1 + treat, d, offset = ~off))
  f <- ok(fixest::feols(log(y_pos) ~ x1 | id, d, offset = ~off))
  expect_equal(var_label(f, f$spec$y), "log(y_pos) minus offset")

  # One model of a list: its own sample, and the stored offset belongs to another.
  d$age[withr::with_seed(3, sample(nrow(d), 200))] <- NA
  m <- fixest::feols(y ~ x1 + csw0(treat:post, age) | id + period, d, offset = ~off)[[3]]
  expect_lt(stats::nobs(m), nrow(d))
  f <- ok(m)
  expect_equal(f$data[[f$spec$y]], (d$y - d$off)[fixest::obs(m)], tolerance = 1e-10)
  dr <- drop_influential(f, group = "id", k = 1, candidates = 3)
  expect_true(same_estimate(f, "x1", dr$models[[1]]))
  ok(fixest::feols(y ~ x1 | id + period, d, offset = ~off, split = ~treat)[[1]])

  # offset = o with o = NULL (a wrapper function) is no offset.
  est <- function(o = NULL) fixest::feols(y ~ x1 | id, d, offset = o)
  expect_equal(ok(est())$spec$y, "y")
})
