# latex_drops(): LaTeX tables of drop_influential() results ------------------------

drops_fixture <- function() {
  d <- withr::with_seed(2, {
    d <- fixest::base_did
    d$x_1 <- d$x1
    d$y_neg <- -0.15 * d$y + rnorm(nrow(d), sd = 4)
    d$region <- d$id %% 7
    d
  })
  m <- fixest::feols(y_neg ~ x_1 + i(period, ref = 1) | id, d, cluster = ~id)
  f <- fevar(m)
  list(d = d, m = m, f = f,
       dr = drop_influential(f, k = 3, candidates = 5),
       dg = drop_influential(f, group = "region^post", k = 2, candidates = "all"))
}

test_that("text from the data is escaped; numbers use a real minus and fixed decimals", {
  expect_equal(tex_escape("a_b & 50% #1 $x$ {y} ~ ^ \\"),
               "a\\_b \\& 50\\% \\#1 \\$x\\$ \\{y\\} \\textasciitilde{} \\textasciicircum{} \\textbackslash{}")
  expect_equal(tex_escape("2 × 0"), "2 $\\times$ 0")
  expect_equal(tex_num(c(-0.1234, 0.1, -0.00001, NA), 3), c("$-$0.123", "0.100", "0.000", ""))
  expect_equal(tex_p(c(0.0004, 0.0412)), c("$<$0.001", "0.041"))
  expect_equal(star_marks(c(0.2, 0.08, 0.02, 0.001), c(0.1, 0.05, 0.01)), c("", "$^{*}$", "$^{**}$", "$^{***}$"))
})

test_that("rows layout: the numbers of each step's model, as confint() gives them", {
  fx <- drops_fixture()
  dr <- fx$dr
  tex <- latex_drops(dr, stars = TRUE, label = "tab:drops")
  expect_s3_class(tex, "fevar_latex")
  for (s in c("\\toprule", "\\midrule", "\\bottomrule", "\\begin{threeparttable}", "\\label{tab:drops}",
              "\\caption{Coefficient on x\\_1 after dropping the most influential observations}",
              "\\textit{Notes:}", "clustered by id", "$^{***}$ $p<0.01$"))
    expect_true(grepl(s, tex, fixed = TRUE), info = s)
  for (j in 1:4) {
    ci <- unlist(confint(dr$models[[j]], "x_1")[1, ])
    expect_true(grepl(sprintf("[%s, %s]", tex_num(ci[1], 3), tex_num(ci[2], 3)), tex, fixed = TRUE))
    expect_true(grepl(tex_num(fixest::se(dr$models[[j]])[["x_1"]], 3), tex, fixed = TRUE))
  }
  expect_true(grepl(paste0("Step 3 +& ", dr$dropped[3]), tex))   # cells padded into aligned source columns
  lines <- strsplit(tex, "\n")[[1]]
  body <- lines[grepl("\\\\\\\\$", lines)]
  expect_true(all(lengths(regmatches(body, gregexpr(" & ", body, fixed = TRUE))) == 6))   # 7 columns
  expect_output(print(tex), "\\begin{tabular}", fixed = TRUE)
})

test_that("options: title, caption, stats, labels, columns layout, panels", {
  fx <- drops_fixture()
  dr <- fx$dr
  tex <- latex_drops(dr, title = FALSE, caption = FALSE)
  expect_false(grepl("\\caption", tex, fixed = TRUE))
  expect_false(grepl("tablenotes", tex, fixed = TRUE))
  tex <- latex_drops(dr, title = "Robustness", caption = "My note.", auto_note = TRUE, font_size = "small")
  expect_true(grepl("\\caption{Robustness}", tex, fixed = TRUE))
  expect_true(grepl("\\item \\textit{Notes:} My note. Each step drops", tex, fixed = TRUE))
  expect_true(grepl("\\small", tex, fixed = TRUE))
  tex <- latex_drops(dr, caption = "Only mine.")
  expect_false(grepl("Each step drops", tex, fixed = TRUE))
  tex <- latex_drops(dr, stats = c("n", "p"), coef_label = "Village chief", dropped_labels = c("A", "B", "C"))
  expect_true(grepl("& Dropped & Coefficient & $p$", tex, fixed = TRUE))
  expect_true(grepl("Step 2 +& B +&", tex))
  expect_true(grepl("Village chief", tex, fixed = TRUE))
  expect_error(latex_drops(dr, dropped_labels = c("A", "B")), "2 labels for 3 steps")
  expect_true(grepl("Standard errors: clustered by id.", tex, fixed = TRUE))
  th <- latex_drops(dr, placement = "H", standalone = TRUE)
  expect_true(grepl("\\usepackage{booktabs, threeparttable, float}", th, fixed = TRUE))
  expect_true(grepl("\\begin{table}[H]", th, fixed = TRUE))
  expect_error(latex_drops(dr, stats = "bogus"))

  tc <- latex_drops(dr, layout = "columns", stats = DROP_STATS)
  expect_true(grepl("\\cmidrule(l{3pt}r{3pt}){3-5}", tc, fixed = TRUE))
  expect_true(grepl("Observations & 1,080 & 1,079 & 1,078 & 1,077", tc, fixed = TRUE))
  expect_true(grepl("Obs.\\ dropped & 0 & 1 & 2 & 3", tc, fixed = TRUE))
  se1 <- tex_num(fixest::se(dr$models[[2]])[["x_1"]], 3)
  expect_true(grepl(paste0("(", se1, ")"), tc, fixed = TRUE))

  # Interacted groups get readable labels; several results become panels.
  expect_equal(drop_path(fx$dg, "g", 0.95)$dropped[2], paste0("region ", sub(" .*", "", fx$dg$dropped[1]),
                                                              ", post ", sub(".* ", "", fx$dg$dropped[1])))
  tp <- latex_drops(Plots = dr, fx$dg)
  expect_true(grepl("\\textit{Panel A: Plots}", tp, fixed = TRUE))
  expect_true(grepl("\\textit{Panel B: Dropping region $\\times$ post groups}", tp, fixed = TRUE))
  expect_equal(lengths(regmatches(tp, gregexpr("Full sample", tp, fixed = TRUE))), 1)   # shared baseline, once
  tcol <- latex_drops(Plots = dr, Regions = fx$dg, layout = "columns")
  expect_true(grepl("\\multicolumn{3}{c}{Plots} & \\multicolumn{2}{c}{Regions}", tcol, fixed = TRUE))
  # Results from different models: rows give each its own baseline; columns refuse.
  m2 <- fixest::feols(y_neg ~ x_1 | id, fx$d, cluster = ~id)
  dr2 <- drop_influential(fevar(m2), k = 1, candidates = 3)
  t2 <- latex_drops(dr, dr2)
  expect_equal(lengths(regmatches(t2, gregexpr("Full sample", t2, fixed = TRUE))), 2)
  expect_error(latex_drops(dr, dr2, layout = "columns"), "different full-sample")
})

test_that("file: written and overwritten; blocked and missing folders are refused", {
  fx <- drops_fixture()
  out <- tempfile(fileext = ".tex")
  expect_message(res <- latex_drops(fx$dr, file = out), "Wrote")
  expect_true(file.exists(out))
  expect_equal(paste(readLines(out), collapse = "\n"), unclass(res))
  expect_message(latex_drops(fx$dr, file = out, title = "Again"), "Wrote")
  expect_true(any(grepl("\\caption{Again}", readLines(out), fixed = TRUE)))
  local_blocked()
  for (root in blocked_paths()) expect_error(latex_drops(fx$dr, file = file.path(root, "t.tex")), "Refusing to write")
  expect_error(latex_drops(fx$dr, file = file.path(tempdir(), "no_such_dir", "t.tex")), "does not exist")
  expect_error(latex_drops(fx$f), "drop_influential")
})

test_that("the standalone tables compile with pdflatex", {
  skip_if(Sys.which("pdflatex") == "", "pdflatex not installed")
  fx <- drops_fixture()
  dir <- withr::local_tempdir()
  tabs <- list(rows = list(fx$dr, stars = TRUE),
               panels = list(Plots = fx$dr, fx$dg, stats = DROP_STATS),
               columns = list(fx$dr, layout = "columns", stats = DROP_STATS, font_size = "small"),
               here = list(fx$dr, placement = "H"))
  for (nm in names(tabs)) {
    f <- file.path(dir, paste0(nm, ".tex"))
    suppressMessages(do.call(latex_drops, c(tabs[[nm]], file = f, standalone = TRUE)))
    status <- withr::with_dir(dir, system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", basename(f)),
                                           stdout = FALSE, stderr = FALSE))
    expect_equal(status, 0, info = nm)
  }
})
