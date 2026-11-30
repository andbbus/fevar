# Groups: any column or combination of columns, whatever the data are ---------------

# Trade-style data: no villages, no households, not a panel of units.
trade_data <- function() {
  withr::with_seed(4, {
    d <- expand.grid(exporter = paste0("E", 1:12), product = paste0("P", 1:15), year = 2015:2018,
                     stringsAsFactors = FALSE)
    d$tariff <- stats::runif(nrow(d))
    d$dist <- stats::rnorm(nrow(d))
    d$trade <- 1 - 0.8 * d$tariff + stats::rnorm(nrow(d))
    d$trade[c(5, 77, 300)] <- NA          # the estimation sample (717) is smaller than the data (720)
    d$sector <- ifelse(d$product %in% paste0("P", 1:5), NA,
                       ifelse(d$product %in% paste0("P", 6:10), "manuf", "agri"))
    d$`trade bloc` <- ifelse(d$exporter %in% paste0("E", 1:6), "north", "south")
    d
  })
}
trade_fml <- trade ~ tariff + dist | exporter^year + product

test_that("every way of writing the same grouping gives the same groups", {
  d <- trade_data()
  m <- fixest::feols(trade_fml, notes = FALSE, data = d, cluster = ~exporter)
  f <- fevar(m)
  ref <- weight_by_group(f, group = "exporter^year")
  expect_equal(attr(ref, "n_groups"), 48)
  same <- function(wg) {
    expect_equal(attr(wg, "n_groups"), 48)
    expect_equal(sort(wg$weight), sort(ref$weight), tolerance = 1e-12)
  }
  same(weight_by_group(f, group = c("exporter", "year")))      # used to take only "exporter", silently
  same(weight_by_group(f, group = ~exporter^year))
  same(weight_by_group(f, group = paste(d$exporter, d$year)))                      # one value per data row
  same(weight_by_group(f, group = paste(d$exporter, d$year)[fixest::obs(m)]))      # one per observation
  same(weight_by_group(f, group = d[, c("exporter", "year")]))
  expect_true("E1 \u00d7 2015" %in% ref$group)
  # A FE term with a slope groups by its ids; column names with spaces work.
  expect_equal(sort(weight_by_group(f, group = "exporter[year]")$weight),
               sort(weight_by_group(f, group = "exporter")$weight))
  expect_equal(attr(weight_by_group(f, group = "trade bloc"), "n_groups"), 2)
  expect_equal(attr(weight_by_group(f, group = "`trade bloc`^year"), "n_groups"), 8)
  # The same for a fit from fe_fit().
  f2 <- fe_fit(d, fe_spec(x = "tariff", y = "trade", controls = "dist", fe = c("exporter^year", "product"),
                          cluster = "exporter"))
  expect_equal(sort(weight_by_group(f2, group = c("exporter", "year"))$weight), sort(ref$weight), tolerance = 1e-8)
  expect_equal(sort(weight_by_group(f2, group = paste(d$exporter, d$year))$weight), sort(ref$weight), tolerance = 1e-8)
})

test_that("what is not one grouping is refused with a message that helps", {
  d <- trade_data()
  m <- fixest::feols(trade_fml, notes = FALSE, data = d, cluster = ~exporter)
  f <- fevar(m)
  expect_error(weight_by_group(f, group = "exporter + year"), "two separate")
  expect_error(weight_by_group(f, group = ~exporter + year), "two separate")
  expect_error(weight_by_group(f, group = y ~ exporter), "one-sided")
  expect_error(weight_by_group(f, group = "exporter_id"),
               'Unknown column for group: exporter_id. Groupings from this model: "exporter^year", "product", "exporter".',
               fixed = TRUE)
  expect_error(weight_by_group(f, group = c("exporter", "yr")), "Unknown column for group: yr")
  expect_error(weight_by_group(f, group = 1:10), "10 values.*data \\(720\\).*sample \\(717")
  expect_error(weight_by_group(f), "group is needed")
  f2 <- fe_fit(d, fe_spec(x = "tariff", y = "trade", fe = c("exporter^year", "product"), cluster = "exporter"))
  expect_error(weight_by_group(f2, group = "nope"), '"exporter^year", "product", "exporter"', fixed = TRUE)
})

test_that("missing group values form '(missing)': counted in the weights, never refit or dropped unless asked", {
  d <- trade_data()
  m <- fixest::feols(trade_fml, notes = FALSE, data = d)
  f <- fevar(m)
  n_miss <- sum(is.na(d$sector[fixest::obs(m)]))
  wg <- weight_by_group(f, group = "sector")
  expect_equal(utils::tail(wg$group, 1), "(missing)")
  expect_equal(sum(wg$weight), 1)
  expect_equal(attr(wg, "n_groups"), 2)
  expect_equal(attr(wg, "n_missing"), n_miss)
  expect_equal(wg$n[wg$group == "(missing)"], n_miss)
  # A combination is missing when any of its parts is.
  wi <- weight_by_group(f, group = c("sector", "year"))
  expect_equal(attr(wi, "n_groups"), 8)
  expect_equal(attr(wi, "n_missing"), n_miss)
  expect_false(any(grepl("NA", wi$group)))
  expect_no_error(ggplot2::ggplot_build(plot_weight_by_group(wg)))

  expect_message(inf <- influence_table(f, group = "sector", refit = "all"), "not refit")
  expect_equal(inf$group[3], "(missing)")
  expect_true(is.na(inf$beta_without[3]))
  expect_false(anyNA(inf$beta_without[1:2]))
  expect_equal(sum(inf$contribution), unname(coef(m)["tariff"]), tolerance = 1e-8)

  expect_message(dr <- drop_influential(f, group = "sector", k = 5, candidates = "all"), "dropping at most 1")
  expect_false("(missing)" %in% dr$dropped)
  expect_output(print(dr), "never dropped")

  # Opt-in: the missing rows are one more group, chosen like the others.
  dm <- drop_influential(f, group = "sector", k = 1, candidates = "all", missing_as_group = TRUE)
  lab <- ifelse(is.na(d$sector), "(missing)", d$sector)
  b <- vapply(c("agri", "manuf", "(missing)"),
              function(g) unname(coef(fixest::feols(trade_fml, notes = FALSE, data = d[lab != g, ]))["tariff"]), 0)
  s0 <- sign(coef(m)[["tariff"]])
  expect_equal(dm$dropped, names(b)[which.min(s0 * b)])
  expect_output(print(dm), "most influential sector group,", fixed = TRUE)
})

test_that("output names the grouping in neutral words, or in the user's own", {
  d <- trade_data()
  m <- fixest::feols(trade_fml, notes = FALSE, data = d, cluster = ~exporter)
  f <- fevar(m)
  dr <- drop_influential(f, group = c("exporter", "year"), k = 2, candidates = 3)
  expect_output(print(dr), "2 most influential exporter \u00d7 year groups,", fixed = TRUE)
  expect_match(dr$display[1], "^exporter E[0-9]+, year 20[0-9]{2}$")
  expect_equal(drop_path(dr, "s", 0.95)$dropped[2:3], dr$display)
  expect_output(print(drop_influential(f, group = "product", k = 1, candidates = 3)),
                "1 most influential product group,", fixed = TRUE)

  dn <- drop_influential(f, group = "exporter", k = 2, candidates = 3, name = c("country", "countries"))
  expect_output(print(dn), "2 most influential countries,", fixed = TRUE)
  expect_match(dn$display, "^country E[0-9]+$")
  expect_equal(levels(plot_drops(dn, dr)$data$series), c("countries", "exporter \u00d7 year groups"))
  tex <- latex_drops(dn)
  expect_true(grepl("after dropping the most influential countries", tex, fixed = TRUE))
  expect_true(grepl("Dropping exporter $\\times$ year groups", latex_drops(dn, dr), fixed = TRUE))
  # One word for both singular and plural.
  expect_output(print(drop_influential(f, group = "product", k = 2, candidates = 2, name = "series")),
                "2 most influential series,", fixed = TRUE)
  inf <- influence_table(f, group = "exporter", refit = 1, name = c("country", "countries"))
  expect_equal(attr(inf, "group_name"), c("country", "countries"))
  expect_no_error(ggplot2::ggplot_build(plot_influence(inf)))
  expect_error(influence_table(f, group = "exporter", name = 1), "name must be")
  # A vector of values is "group(s)" unless named.
  expect_output(print(drop_influential(f, group = d$`trade bloc`, k = 1, candidates = 2)),
                "1 most influential group,", fixed = TRUE)
})

test_that("id = labels single observations; the drops themselves do not change", {
  d <- trade_data()
  m <- fixest::feols(trade_fml, notes = FALSE, data = d)
  f <- fevar(m)
  dr0 <- drop_influential(f, k = 2, candidates = 3)
  dr <- drop_influential(f, k = 2, candidates = 3, id = c("exporter", "product", "year"))
  expect_equal(dr$rows, dr0$rows)
  expect_setequal(dr$dropped, paste(d$exporter, d$product, d$year, sep = " \u00d7 ")[dr$rows])
  expect_match(drop_path(dr, "s", 0.95)$dropped[2], "^exporter E[0-9]+, product P[0-9]+, year 20[0-9]{2}$")
  # An id that does not identify observations gets the row number added.
  inf <- influence_table(f, refit = 0, id = "product")
  expect_true(all(grepl("^P[0-9]+ \\(row [0-9]+\\)$", inf$id_label)))
  expect_error(influence_table(f, group = "product", id = "exporter"), "id = labels single observations")
})

test_that("a unit column called id does not take over the observation labels", {
  f <- fe_fit(fixest::base_did, fe_spec(x = "x1", y = "y", fe = c("id", "period"), unit = "id", time = "period"))
  inf <- influence_table(f, refit = 3)
  expect_true("id" %in% names(inf))                      # the unit column, as before
  lab <- levels(plot_influence(inf)$data$label)
  expect_true(all(grepl("^row [0-9]+$", lab)))
  expect_false(anyDuplicated(lab) > 0)
  inf2 <- influence_table(f, refit = 3, id = "period")
  expect_equal(inf2$id, inf$id)                          # the unit column is untouched
  lab2 <- levels(plot_influence(inf2)$data$label)
  expect_true(all(grepl("^[0-9]+ \\(row [0-9]+\\)$", lab2)))
})

test_that("the LaTeX note uses the group's name, also when one candidate is refit per step", {
  m <- fixest::feols(y ~ x1 | id + period, fixest::base_did, cluster = ~id)
  f <- fevar(m)
  dr <- drop_influential(f, group = "id", k = 2, candidates = 5, name = c("household", "households"))
  tex <- latex_drops(dr)
  expect_true(grepl("Each step drops one more household:", tex, fixed = TRUE))
  expect_true(grepl("without each of the 5 highest-ranked in turn.", tex, fixed = TRUE))
  d1 <- drop_influential(f, group = "id", k = 2, candidates = 1, name = c("household", "households"))
  expect_true(grepl("re-estimated without the highest-ranked one.", latex_drops(d1), fixed = TRUE))
})
