# App ---------------------------------------------------------------------------

#' The app's UI.
app_ui <- function() {
  bslib::page_navbar(
    title = "FE variation viewer",
    theme = bslib::bs_theme(version = 5, primary = "#257de0",
                            base_font = bslib::font_collection("system-ui", "-apple-system", "Segoe UI", "sans-serif")),
    fillable = FALSE,
    sidebar = bslib::sidebar(width = 330, mod_data_ui("data"), hr(class = "my-2"), mod_spec_ui("spec")),
    bslib::nav_panel("Overview", uiOutput("status"), conditionalPanel("output.has_fit", mod_overview_ui("overview"))),
    bslib::nav_panel("Variation left", mod_variation_ui("variation")),
    bslib::nav_panel("FWL plot", mod_fwl_ui("fwl")),
    bslib::nav_panel("Where it lives", mod_where_ui("where")),
    bslib::nav_panel("Compare specs", mod_compare_ui("compare")),
    bslib::nav_panel("Export", mod_export_ui("export")),
    bslib::nav_spacer(),
    bslib::nav_item(tags$a(href = "https://lrberge.github.io/fixest/", target = "_blank", "fixest"))
  )
}

#' The app's server.
app_server <- function(input, output, session) {
  data <- mod_data_server("data")
  sp <- mod_spec_server("spec", data)

  # The fit remembers which data and which sidebar settings it was run on, so the
  # tabs never show results of a dataset that is no longer loaded.
  run_settings <- function() list(spec = sp$spec(), drop_singletons = sp$drop_singletons())
  fit_raw <- reactive({
    req(data())
    d <- data()
    s <- sp$spec()
    f <- if (!length(s$x)) {
      structure(list(msg = "Choose at least one variable of interest (x) in the sidebar."), class = "fevar_error")
    } else {
      withProgress(message = "Residualizing", value = 0.4, safe_fit(d$df, s, sp$drop_singletons()))
    }
    attr(f, "data_hash") <- d$hash
    attr(f, "settings") <- run_settings()
    f
  }) |>
    bindEvent(sp$run())

  fit <- reactive({
    f <- fit_raw()
    validate(need(identical(attr(f, "data_hash"), data()$hash),
                  "New data loaded: choose the variables in the sidebar and click Run."))
    validate(need(!inherits(f, "fevar_error"), f$msg))
    f
  })

  output$has_fit <- reactive(inherits(tryCatch(fit(), error = function(e) NULL), "fevar_fit"))
  outputOptions(output, "has_fit", suspendWhenHidden = FALSE)
  output$status <- renderUI({
    d <- data()
    if (!isTruthy(sp$run()) || sp$run() == 0) {
      msg <- if (!is.null(d$demo)) {
        "A demo dataset with a suggested specification is loaded: click <b>Run</b> to try it, or load your own data in the sidebar."
      } else {
        "Pick the variables of interest (x), the outcome and the fixed effects in the sidebar, then click <b>Run</b>."
      }
      return(callout(msg, "info"))
    }
    f <- tryCatch(fit_raw(), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    if (!identical(attr(f, "data_hash"), d$hash)) {
      return(callout(sprintf("Loaded <b>%s</b>. Choose the variables in the sidebar and click <b>Run</b>.",
                             htmltools::htmlEscape(d$name)), "info"))
    }
    if (inherits(f, "fevar_error")) return(callout(htmltools::htmlEscape(f$msg), "danger"))
    if (!identical(attr(f, "settings"), run_settings())) {
      return(callout("The sidebar has changed since the last run: click <b>Run</b> to update the results.", "info"))
    }
    NULL
  })

  mod_overview_server("overview", fit)
  mod_variation_server("variation", fit)
  mod_fwl_server("fwl", fit)
  mod_where_server("where", fit)
  mod_compare_server("compare", data, sp$spec)
  mod_export_server("export", fit, data)
}

#' Start the app. It listens on this machine only (127.0.0.1); open it through an
#' SSH or VS Code port forward of `port`. `start_dir` is the folder the VM file
#' browser opens in.
run_app <- function(port = 8765, host = "127.0.0.1", launch.browser = FALSE, max_upload_mb = 2000,
                    start_dir = "~") {
  if (!host %in% c("127.0.0.1", "localhost", "::1")) {
    stop("run_app() only listens on this machine (127.0.0.1). Use a port forward to reach it.", call. = FALSE)
  }
  roots <- blocked_paths()
  message(if (length(roots)) paste("Blocked paths (never listed or read):", paste(roots, collapse = ", "))
          else "No blocked paths are set (see the README, \"Blocked paths\").")
  op <- options(shiny.maxRequestSize = max_upload_mb * 1024^2, fevar.start_dir = start_dir)
  on.exit(options(op), add = TRUE)
  shiny::runApp(shiny::shinyApp(app_ui(), app_server), port = port, host = host, launch.browser = launch.browser)
}
