test_that("the app runs end to end on a demo (testServer)", {
  shiny::testServer(app_server, {
    session$setInputs(`data-source` = "demo", `data-demo` = "sim_concentrated")
    session$setInputs(`spec-x` = "fert", `spec-y` = "yield", `spec-fe` = c("hh", "year"), `spec-controls` = "rain",
                      `spec-unit` = "hh", `spec-time` = "year", `spec-cluster` = "", `spec-weights` = "",
                      `spec-drop_singletons` = TRUE, `spec-run` = 1)
    expect_s3_class(fit(), "fevar_fit")
    session$setInputs(`variation-var` = "fert", `variation-mode` = "identifying", `variation-order` = c("year", "hh"),
                      `variation-shapley` = TRUE)
    session$setInputs(`fwl-x` = "fert", `fwl-display` = "binned", `fwl-nbins` = 10, `fwl-means` = FALSE, `fwl-color` = FALSE)
    session$setInputs(`where-x` = "fert", `where-group` = "village^year", `where-top` = 10, `where-bal_vars` = "hh_size",
                      `where-bal_term` = "hh", `where-grid_value` = "weight", `where-grid_units` = 50)
    for (o in c("overview-boxes", "overview-switchers", "variation-table", "variation-hist", "variation-decomp",
                "fwl-plot", "where-boxes", "where-lorenz", "where-bygroup", "where-grid", "where-balance",
                "export-code_text")) {
      expect_no_error(output[[o]])
    }
    session$setInputs(`compare-label` = "A", `compare-common` = TRUE, `compare-add` = 1)
    session$setInputs(`spec-fe` = "year", `compare-label` = "B", `compare-add` = 2)
    session$setInputs(`compare-metric` = "beta", `compare-x` = "fert")
    expect_no_error(output[["compare-table"]])
    expect_no_error(output[["compare-metric_plot"]])
  })
})

test_that("a bad specification shows a message instead of crashing", {
  shiny::testServer(app_server, {
    session$setInputs(`data-source` = "demo", `data-demo` = "base_did")
    session$setInputs(`spec-x` = "x1", `spec-y` = "x1", `spec-fe` = "id", `spec-controls` = character(),
                      `spec-unit` = "", `spec-time` = "", `spec-cluster` = "", `spec-weights` = "",
                      `spec-drop_singletons` = TRUE, `spec-run` = 1)
    expect_s3_class(fit_raw(), "fevar_error")
    expect_match(output$status$html, "outcome cannot also be")
  })
})

# Renders an output; returns "ok", "message: <text>" (validate) or "error: <text>".
render_state <- function(output, o) {
  tryCatch({ output[[o]]; "ok" }, error = function(e) {
    if (inherits(e, c("validation", "shiny.output.error.validation"))) paste("message:", conditionMessage(e))
    else if (inherits(e, "shiny.silent.error")) "blank"
    else paste("error:", conditionMessage(e))
  })
}

test_that("a specification without fixed effects shows messages, not errors", {
  shiny::testServer(app_server, {
    session$setInputs(`data-source` = "demo", `data-demo` = "base_did")
    session$setInputs(`spec-x` = "x1", `spec-y` = "y", `spec-fe` = character(), `spec-controls` = character(),
                      `spec-unit` = "", `spec-time` = "", `spec-cluster` = "", `spec-weights` = "",
                      `spec-drop_singletons` = TRUE, `spec-run` = 1)
    expect_s3_class(fit(), "fevar_fit")
    session$setInputs(`where-x` = "x1", `where-group` = "", `where-top` = 25, `where-bal_vars` = character(),
                      `where-bal_term` = "")
    expect_match(render_state(output, "overview-switchers"), "^message: No fixed effects")
    expect_match(render_state(output, "where-bygroup"), "^message: Pick a column")
    # A typed grouping: what is not one grouping, or an unknown column, is explained.
    session$setInputs(`where-group` = "id + period")
    expect_match(render_state(output, "where-bygroup"), "^message: .*two separate groupings")
    session$setInputs(`where-group` = "idx")
    expect_match(render_state(output, "where-bygroup"), "^message: Unknown column for group: idx")
    session$setInputs(`where-group` = "id^period")
    expect_equal(render_state(output, "where-bygroup"), "ok")
    expect_match(render_state(output, "where-balance"), "^message: Choose variables")
    session$setInputs(`where-bal_vars` = "period")
    expect_equal(render_state(output, "where-balance"), "ok")
    expect_equal(render_state(output, "overview-model"), "ok")
  })
})

test_that("an absorbed x prints a plain message in the regression box", {
  shiny::testServer(app_server, {
    session$setInputs(`data-source` = "demo", `data-demo` = "base_did")
    session$setInputs(`spec-x` = "treat", `spec-y` = "y", `spec-fe` = c("id", "period"), `spec-controls` = character(),
                      `spec-unit` = "", `spec-time` = "", `spec-cluster` = "", `spec-weights` = "",
                      `spec-drop_singletons` = TRUE, `spec-run` = 1)
    expect_match(output[["overview-model"]], "No coefficient can be estimated")
    expect_no_match(output[["overview-model"]], "attr\\(")
  })
})

test_that("loading other data hides the old results until Run", {
  shiny::testServer(app_server, {
    session$setInputs(`data-source` = "demo", `data-demo` = "base_did")
    session$setInputs(`spec-x` = "x1", `spec-y` = "y", `spec-fe` = "id", `spec-controls` = character(),
                      `spec-unit` = "", `spec-time` = "", `spec-cluster` = "", `spec-weights` = "",
                      `spec-drop_singletons` = TRUE, `spec-run` = 1)
    expect_s3_class(fit(), "fevar_fit")
    expect_null(output$status)
    session$setInputs(`spec-fe` = c("id", "period"))
    expect_match(output$status$html, "changed since the last run")
    session$setInputs(`data-demo` = "sim_concentrated")
    expect_match(render_state(output, "overview-boxes"), "^message: New data loaded")
    expect_match(output$status$html, "Loaded <b>sim_concentrated</b>")
  })
})

test_that("the sidebar says how many columns can be x", {
  shiny::testServer(app_server, {
    session$setInputs(`data-source` = "demo", `data-demo` = "trade")
    expect_match(output[["spec-x_note"]]$html, "of 6 columns are numeric|All")
  })
})
