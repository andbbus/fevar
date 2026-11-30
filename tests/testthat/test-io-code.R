test_that("read_data reads csv and labelled dta; labelled 0/1 stays numeric", {
  tmp <- withr::local_tempdir()
  d <- data.frame(id = rep(1:5, each = 2), t = rep(1:2, 5), x = c(0, 1, 0, 0, 1, 1, 0, 1, 0, 0))
  utils::write.csv(d, file.path(tmp, "d.csv"), row.names = FALSE)
  expect_equal(read_data(file.path(tmp, "d.csv"))$x, d$x)
  dl <- d
  dl$x <- haven::labelled(dl$x, c(no = 0, yes = 1), label = "Treated")
  haven::write_dta(dl, file.path(tmp, "d.dta"))
  r <- read_data(file.path(tmp, "d.dta"))
  expect_true(is.numeric(r$x))
  expect_false(inherits(r$x, "haven_labelled"))
  expect_equal(attr(r, "var_labels")[["x"]], "Treated")
})

test_that("paths inside a blocked folder are refused", {
  local_blocked()
  expect_error(refuse_blocked_path("/blocked/share/sub/x.dta"), "Refusing")
  expect_error(refuse_blocked_path("~/blocked_vault/a/b.dta"), "Refusing")
  expect_error(read_data("/blocked/share"), "Refusing")
  expect_silent(refuse_blocked_path(tempfile()))
})

test_that("blocked paths come from a file, an option and a variable, combined; bad ones fail closed", {
  file <- local_blocked(paths = "/from/option")
  expect_equal(blocked_paths(), "/from/option")
  dir.create(dirname(file), recursive = TRUE)
  writeLines(c("# a comment", "", "/from/file/", "~/from_home"), file)
  withr::local_envvar(FEVAR_BLOCKED_PATHS = "/from/env:/from/env2")
  expect_setequal(blocked_paths(), c("/from/file", clean_path("~/from_home"), "/from/option", "/from/env", "/from/env2"))
  # No source can remove what another adds.
  withr::local_options(fevar.blocked_paths = NULL)
  expect_true("/from/file" %in% blocked_paths())
  # A relative path, or a file that cannot be read, is an error, not "nothing blocked".
  writeLines("relative/dir", file)
  expect_error(blocked_paths(), "absolute or start with ~")
  unlink(file)
  dir.create(file)                              # exists, but cannot be read as a file
  expect_error(blocked_paths(), "Cannot read")
  expect_error(read_data(tempfile(fileext = ".csv")), "Cannot read")
  # With nothing set, nothing is blocked.
  unlink(file, recursive = TRUE)
  withr::local_envvar(FEVAR_BLOCKED_PATHS = "")
  expect_equal(blocked_paths(), character())
})

test_that("run_app() says which paths are blocked, or that none are", {
  local_blocked()
  testthat::local_mocked_bindings(runApp = function(...) invisible(NULL), .package = "shiny")
  expect_message(run_app(), "Blocked paths.*/blocked/share")
  withr::local_options(fevar.blocked_paths = NULL)
  expect_message(run_app(), "No blocked paths")
})

test_that("generated R code reproduces the app's numbers", {
  d <- small_panel()
  s <- fe_spec(x = "x", y = "y", controls = "z", fe = c("a", "b"))
  f <- fe_fit(d, s)
  env <- new.env()
  env$df <- d
  eval(parse(text = r_code(s, "df")), envir = env)
  expect_equal(env$eff_n, weight_summary(f, "x")$eff_n, tolerance = 1e-8)
  expect_equal(env$slope, unname(stats::coef(f$model)["x"]), tolerance = 1e-8)
  expect_equal(unname(env$share_left_fe["x"]), variance_table(f)$share_left_fe[2], tolerance = 1e-8)
})

test_that("export table has one row per estimation-sample observation", {
  d <- small_panel()
  f <- fe_fit(d, fe_spec(x = "x", y = "y", fe = "a", unit = "a", time = "t"))
  e <- export_table(f)
  expect_equal(nrow(e), length(f$rows))
  expect_true(all(c("x_resid_identifying", "x_weight", "y_resid_identifying_x", "x_resid_fe") %in% names(e)))
  expect_equal(sum(e$x_weight), 1, tolerance = 1e-12)
})

test_that("plots build without error", {
  d <- demo_data("sim_staggered")
  f <- fe_fit(d, fe_spec(x = "treat", y = "y", controls = "z", fe = c("unit", "t"), unit = "unit", time = "t"))
  ps <- list(plot_raw_vs_resid(f, "treat", "identifying"), plot_decomp(sequential_decomp(f, "treat")),
             plot_shapley(shapley_decomp(f, "treat")), plot_fwl(f, "treat"), plot_fwl(f, "treat", binned = TRUE),
             plot_lorenz(f, "treat"), plot_weight_by_group(weight_by_group(f, "treat", "cohort")),
             plot_heatmap(f, "treat"), plot_heatmap(f, "treat", "weight"), plot_negative_weights(f, "treat"))
  for (p in ps) expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("blocked paths are refused by string, before any filesystem lookup", {
  local_blocked()
  expect_equal(clean_path("/a//b/./c/../d/"), "/a/b/d")
  expect_true(is_blocked(clean_path("/blocked/share/../share/x")))
  expect_false(is_blocked(clean_path("/blocked/sharex/file.csv")))
  expect_true(is_blocked(clean_path("~/blocked_vault")))
  # normalizePath must not be reached for a blocked path (the list is read first:
  # finding the config folder calls normalizePath("~") itself).
  roots <- blocked_paths()
  testthat::local_mocked_bindings(normalizePath = function(...) stop("filesystem touched"), .package = "base")
  expect_error(refuse_blocked_path("~/blocked_vault/x.dta", roots), "Refusing")
  expect_error(refuse_blocked_path("/blocked/share/x.dta", roots), "Refusing")
})

test_that("the paths blocked on this machine are refused (string checks only)", {
  roots <- blocked_paths()
  skip_if(length(roots) == 0, "no blocked paths are set on this machine")
  # Any filesystem access would mean the string check let the path through.
  touched <- function(...) stop("filesystem touched")
  testthat::local_mocked_bindings(normalizePath = touched, file.exists = touched, dir.exists = touched,
                                  .package = "base")
  for (r in roots) {
    expect_true(is_blocked(r, roots))
    expect_true(is_blocked(clean_path(file.path(r, "sub", "x.dta")), roots))
    expect_error(refuse_blocked_path(file.path(r, "sub", "x.dta"), roots), "Refusing to read from a blocked path")
  }
})

test_that("heatmap aggregates several observations per unit x time cell", {
  d <- demo_data("sim_concentrated")
  f <- fe_fit(d, fe_spec(x = "fert", fe = c("hh", "year"), unit = "village", time = "year"))
  b <- ggplot2::ggplot_build(plot_heatmap(f, "fert", "weight", max_units = 1000))
  expect_equal(nrow(b$data[[1]]), 50 * 10)
  expect_equal(sum(b$plot$data$weight), 1, tolerance = 1e-10)
})

test_that("clean_data leaves untouched columns shared (no copy) and handles data.tables", {
  d <- data.table::data.table(a = 1:5, b = letters[1:5], c = as.Date("2020-01-01") + 0:4)
  attr(d$a, "label") <- "A label"
  r <- clean_data(d)
  expect_s3_class(r, "data.frame")
  expect_false(inherits(r, "data.table"))
  expect_equal(attr(r, "var_labels")[["a"]], "A label")
  expect_null(attr(r$a, "label"))
  expect_true(is.numeric(r$c))
  big <- data.frame(x = rnorm(10), y = rnorm(10))
  r2 <- clean_data(big)
  expect_identical(data.table::address(r2$x), data.table::address(big$x))
})

test_that("numbers with a class (zoo yearmon, difftime) become plain numerics", {
  df <- data.frame(id = 1:3)
  df$ym <- structure(c(2007, 2007 + 1 / 12, 2008), class = "yearmon")
  df$dt <- as.difftime(c(1, 2, 3), units = "days")
  df$f <- factor(c("a", "b", "a"))
  out <- clean_data(df)
  expect_identical(out$ym, c(2007, 2007 + 1 / 12, 2008))
  expect_identical(out$dt, c(1, 2, 3))
  expect_true(is.factor(out$f))
})

test_that("csv columns with Stata-style '.' missing are read as numbers; others are left alone", {
  f <- withr::local_tempfile(fileext = ".csv")
  writeLines(c("id,a,b,c,name", "1,1.5,.,\"1,234\",x", "2,.,3,\"5,678\",y", "3,2,N/A,,"), f)
  d <- read_data(f)
  expect_true(is.numeric(d$a))
  expect_equal(d$a, c(1.5, NA, 2))
  expect_equal(d$b, c(NA, 3, NA))
  expect_true(is.character(d$c))      # "1,234" is not guessed as a decimal
  expect_equal(d$name, c("x", "y", ""))  # an empty text cell stays a category
})
