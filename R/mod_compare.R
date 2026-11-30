# Compare-specifications tab ---------------------------------------------------------

mod_compare_ui <- function(id) {
  ns <- NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(width = 300,
      textInput(ns("label"), "Name for the current specification", placeholder = "e.g. id + year FE"),
      actionButton(ns("add"), "Add current specification", class = "btn-primary w-100 mb-2", icon = icon("plus")),
      uiOutput(ns("list")),
      selectInput(ns("remove_which"), NULL, NULL),
      div(class = "d-flex gap-2",
          actionButton(ns("remove"), "Remove", class = "btn-sm btn-outline-secondary"),
          actionButton(ns("clear"), "Clear all", class = "btn-sm btn-outline-secondary")),
      hr(),
      checkboxInput(ns("common"), "Use the sample common to all specifications", TRUE),
      p(class = "small text-muted",
        "With a common sample, differences come from the FE and controls, not from rows dropped as missing or singletons.")
    ),
    uiOutput(ns("hint")),
    DT::DTOutput(ns("table")),
    bslib::layout_columns(col_widths = c(6, 6),
      bslib::card(full_screen = TRUE,
        bslib::card_header(selectInput(ns("metric"), NULL, width = "320px",
          c("Share of variance left (identifying)" = "share_left_identifying",
            "Share of variance left (FE only)" = "share_left_fe",
            "Effective number of observations" = "eff_n",
            "SD of identifying variation" = "sd_identifying",
            "Largest single weight" = "max_share",
            "Coefficient (95% CI)" = "beta", "Observations" = "n"))),
        plotOutput(ns("metric_plot"), height = "420px")),
      bslib::card(full_screen = TRUE,
        bslib::card_header(selectInput(ns("x"), NULL, NULL, width = "220px")),
        plotOutput(ns("density"), height = "420px"))
    )
  )
}

mod_compare_server <- function(id, data, spec) {
  moduleServer(id, function(input, output, session) {
    specs <- reactiveVal(list())
    observeEvent(data()$hash, specs(list()), ignoreInit = TRUE)
    observeEvent(input$add, {
      s <- spec()
      p <- check_spec(s, data()$df, stop_on_error = FALSE)
      if (length(p)) {
        showNotification(paste(p, collapse = " "), type = "error")
        return()
      }
      nm <- trimws(input$label %||% "")
      if (!nzchar(nm)) nm <- s$label
      l <- specs()
      if (nm %in% names(l)) nm <- paste0(nm, " (", length(l) + 1, ")")
      l[[nm]] <- s
      specs(l)
      updateTextInput(session, "label", value = "")
    })
    observeEvent(input$remove, {
      l <- specs()
      l[[input$remove_which]] <- NULL
      specs(l)
    })
    observeEvent(input$clear, specs(list()))
    observe(updateSelectInput(session, "remove_which", choices = names(specs())))
    output$list <- renderUI({
      l <- specs()
      if (!length(l)) return(p(class = "small text-muted", "No specifications yet."))
      tags$ol(class = "small ps-3", lapply(names(l), function(n) tags$li(tags$b(n), br(), span(class = "text-muted", l[[n]]$label))))
    })
    output$hint <- renderUI({
      if (length(specs()) >= 2) return(NULL)
      callout("Set a specification in the sidebar and click <b>Add current specification</b>; repeat with other FE sets (e.g. id, id + year, id + region^year).", "info")
    })
    cmp <- reactive({
      l <- specs()
      req(length(l) >= 1)
      withProgress(message = "Fitting specifications", value = 0.5,
                   tryCatch(compare_specs(data()$df, l, common_sample = input$common),
                            error = function(e) structure(list(msg = conditionMessage(e)), class = "fevar_error")))
    }) |> bindCache(data()$hash, specs(), input$common)
    cmp_ok <- reactive({
      r <- cmp()
      validate(need(!inherits(r, "fevar_error"), r$msg))
      r
    })
    observe({
      r <- cmp_ok()
      updateSelectInput(session, "x", choices = unique(r$table$x))
    })
    output$table <- DT::renderDT({
      t <- cmp_ok()$table
      fv_table(t, pct_cols = c("share_left_fe", "share_left_identifying", "eff_share", "max_share"),
               round_cols = c("sd_raw", "sd_identifying", "eff_n", "beta", "se", "ci_lo", "ci_hi"))
    })
    output$metric_plot <- renderPlot({
      r <- cmp_ok()
      if (input$metric == "beta") validate(need(any(!is.na(r$table$beta)), "The specifications have no outcome."))
      plot_compare(r, input$metric)
    }, res = 96)
    output$density <- renderPlot({
      r <- cmp_ok()
      req(input$x %in% r$table$x)
      plot_compare_density(r, input$x)
    }, res = 96)
  })
}
