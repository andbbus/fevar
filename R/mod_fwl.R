# FWL tab -------------------------------------------------------------------------

mod_fwl_ui <- function(id) {
  ns <- NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(width = 260, position = "right",
      selectInput(ns("x"), "Variable of interest", NULL),
      radioButtons(ns("display"), "Show", c("Automatic" = "auto", "Points" = "points", "Binned means" = "binned")),
      sliderInput(ns("nbins"), "Bins", min = 5, max = 100, value = 20, step = 5),
      checkboxInput(ns("means"), "Add back the means (original units)", TRUE),
      checkboxInput(ns("color"), "Colour points by identifying weight", FALSE),
      p(class = "small text-muted", "Automatic switches to binned means above 20,000 observations. Points are sampled to 5,000.")
    ),
    bslib::card(full_screen = TRUE, plotly::plotlyOutput(ns("plot"), height = "560px")),
    uiOutput(ns("readout"))
  )
}

mod_fwl_server <- function(id, fit) {
  moduleServer(id, function(input, output, session) {
    observeEvent(fit(), updateSelectInput(session, "x", choices = inspect_choices(fit(), fit()$spec$x)))
    output$plot <- plotly::renderPlotly({
      f <- fit()
      validate(need(!is.null(f$spec$y), "Choose an outcome in the sidebar to see the FWL plot."))
      req(input$x %in% f$spec$x)
      vt <- variance_table(f)
      validate(need(vt$status[vt$variable == input$x] == "ok", paste(input$x, "has no identifying variation left.")))
      binned <- switch(input$display, auto = NULL, points = FALSE, binned = TRUE)
      to_plotly(plot_fwl(f, input$x, add_means = input$means, binned = binned, nbins = input$nbins,
                         color_by_weight = input$color))
    })
    output$readout <- renderUI({
      f <- fit()
      req(!is.null(f$spec$y), input$x %in% f$spec$x)
      v <- variance_table(f)
      v <- v[v$variable == input$x, ]
      req(v$status == "ok")
      lab <- x_labels(f$spec)
      nm <- htmltools::htmlEscape(if (input$x %in% names(lab)) lab[[input$x]] else input$x)
      # One <p> per sentence: a card body is a flex column, so bare inline HTML
      # would be split into one line per tag.
      bslib::card(bslib::card_body(class = "small",
        p(class = "mb-1", HTML(sprintf(
          "Coefficient on <b>%s</b>: %s (SE %s, %s). The slope of the plot is %s: they match (Frisch–Waugh–Lovell).",
          nm, fmt_num(v$beta, 4), fmt_num(v$se, 3), f$vcov_label, fmt_num(fwl_slope(f, input$x), 4)))),
        p(class = "mb-0", HTML(sprintf(paste0(
          "A one-SD change in the <i>raw</i> %s (%s) would move %s by %s; a one-SD change in the variation that ",
          "actually identifies it (%s) moves it by <b>%s</b>."),
          nm, fmt_num(v$sd_raw), htmltools::htmlEscape(f$spec$y), fmt_num(v$effect_sd_raw), fmt_num(v$sd_identifying),
          fmt_num(v$effect_sd_identifying))))))
    })
  })
}
