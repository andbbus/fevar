# Where-the-variation-lives tab -----------------------------------------------------

mod_where_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "d-flex gap-3 align-items-end flex-wrap",
        selectInput(ns("x"), "Variable of interest", NULL, width = "220px")),
    uiOutput(ns("boxes")),
    bslib::layout_columns(col_widths = c(5, 7),
      bslib::card(full_screen = TRUE, plotOutput(ns("lorenz"), height = "430px"),
        bslib::card_footer(class = "small text-muted",
          "Weights w = x̃² / Σx̃², where x̃ is x after FE, controls and other x. ",
          "The coefficient is the w-weighted average of the slopes ỹ/x̃ (Aronow & Samii 2016). ",
          "Effective N = 1/Σw².")),
      bslib::card(full_screen = TRUE,
        bslib::card_header(div(class = "d-flex gap-3 align-items-center flex-wrap",
          selectizeInput(ns("group"), "Group by", NULL, width = "220px", options = list(create = TRUE)),
          numericInput(ns("top"), "Show top", 25, min = 5, max = 200, step = 5, width = "110px"))),
        plotly::plotlyOutput(ns("bygroup"), height = "430px"))
    ),
    uiOutput(ns("grid_card")),
    uiOutput(ns("negative_card")),
    bslib::card(
      bslib::card_header(div(class = "d-flex gap-3 align-items-center flex-wrap",
        span("Who identifies the coefficient?"),
        selectizeInput(ns("bal_vars"), NULL, NULL, multiple = TRUE, width = "360px",
                       options = list(plugins = list("remove_button"), placeholder = "Variables to compare")),
        selectInput(ns("bal_term"), "Split by switchers of", NULL, width = "200px"))),
      div(DT::DTOutput(ns("balance"))),
      bslib::card_footer(class = "small text-muted",
        HTML("<b>nominal</b>: mean in the estimation sample. <b>implicit</b>: mean under the identifying weights, ",
             "the sample the coefficient actually speaks for. <b>std_diff</b>: (implicit − nominal) / SD. ",
             "<b>switchers / non_switchers</b>: groups of the chosen FE term with / without variation in x."))),
    bslib::card(
      bslib::card_header(div(class = "d-flex gap-3 align-items-center flex-wrap",
        span("How many observations really contribute?"),
        numericInput(ns("tol"), "Tolerance", 0.05, min = 0.01, max = 0.5, step = 0.01, width = "110px"),
        actionButton(ns("drop"), "Drop low-weight observations and refit", class = "btn-sm btn-outline-primary"))),
      plotOutput(ns("drop_plot"), height = "380px"),
      bslib::card_footer(class = "small text-muted",
        "Drops observations in increasing order of weight and refits, to find the largest set whose removal moves ",
        "the coefficient and its SE by less than the tolerance (as in ididvar). Needs an outcome. ",
        "Takes about 15–25 refits."))
  )
}

mod_where_server <- function(id, fit) {
  moduleServer(id, function(input, output, session) {
    observeEvent(fit(), {
      f <- fit()
      updateSelectInput(session, "x", choices = inspect_choices(f, f$spec$x))
      cols <- names(f$source)
      grp <- unique(c(f$spec$fe, f$spec$unit, f$spec$time, f$spec$cluster))
      # (x[1] of an empty vector is NA, not NULL, so `%||%` cannot supply a default.)
      updateSelectizeInput(session, "group", choices = unique(c(grp, cols)),
                           selected = if (length(grp)) grp[1] else character(), server = TRUE)
      # Default comparison variables: the controls that are columns (the first
      # columns of a file are usually ids, which say nothing here).
      bal_default <- intersect(unlist(lapply(f$spec$controls, term_vars)), cols)
      updateSelectizeInput(session, "bal_vars", choices = cols, selected = head(bal_default, 8), server = TRUE)
      updateSelectInput(session, "bal_term", choices = c("(none)" = "", f$spec$fe),
                        selected = if (length(f$spec$fe)) f$spec$fe[1] else "")
    })
    x_ok <- reactive({
      f <- fit()
      req(input$x %in% f$spec$x)
      ws <- weight_summary(f, input$x)
      validate(need(!ws$absorbed, paste(input$x, "has no identifying variation left: nothing to locate.")))
      input$x
    })
    output$boxes <- renderUI({
      f <- fit()
      ws <- weight_summary(f, x_ok())
      bslib::layout_columns(fill = FALSE,
        bslib::value_box("Effective N", fmt_int(ws$eff_n), p(sprintf("%s of %s observations", fmt_pct(ws$eff_share), fmt_int(ws$n)))),
        bslib::value_box("50% of the weight in", fmt_int(ws$n50), p(sprintf("observations (%s)", fmt_pct(ws$n50 / ws$n)))),
        bslib::value_box("90% of the weight in", fmt_int(ws$n90), p(sprintf("observations (%s)", fmt_pct(ws$n90 / ws$n)))),
        bslib::value_box("Largest single weight", fmt_pct(ws$max_share), p(sprintf("%s obs. with no variation at all", fmt_int(ws$n_zero))))
      )
    })
    output$lorenz <- renderPlot(plot_lorenz(fit(), x_ok()), res = 96)
    output$bygroup <- plotly::renderPlotly({
      f <- fit()
      g <- input$group %||% ""
      validate(need(nzchar(g), "Pick a column above (or type a^b) to see how the weight splits across its groups."))
      wg <- tryCatch(weight_by_group(f, x_ok(), g), error = function(e) conditionMessage(e))
      validate(need(is.data.frame(wg), wg))
      to_plotly(plot_weight_by_group(wg, top = input$top %||% 25))
    })
    output$grid_card <- renderUI({
      f <- fit()
      ns <- session$ns
      if (is.null(f$spec$unit) || is.null(f$spec$time)) {
        return(bslib::card(class = "text-muted small", bslib::card_body(
          "Set the unit and time ids (sidebar → Panel ids) to see the unit × time grid.")))
      }
      bslib::card(full_screen = TRUE,
        bslib::card_header(div(class = "d-flex gap-3 align-items-center flex-wrap",
          radioButtons(ns("grid_value"), NULL, c("Residual (sign)" = "residual", "Weight" = "weight"), inline = TRUE),
          numericInput(ns("grid_units"), "Units shown", 100, min = 10, max = 1000, step = 10, width = "120px"))),
        plotly::plotlyOutput(ns("grid"), height = "560px"),
        bslib::card_footer(class = "small text-muted",
          "Each cell is one observation, coloured by its identifying residual x̃ or its weight. ",
          "Units are sorted by total weight. Gray cells add nothing to the estimate."))
    })
    output$grid <- plotly::renderPlotly({
      f <- fit()
      req(f$spec$unit, f$spec$time, input$grid_value)
      to_plotly(plot_heatmap(f, x_ok(), input$grid_value, max_units = input$grid_units %||% 100))
    })
    output$negative_card <- renderUI({
      f <- fit()
      req(input$x %in% f$spec$x)
      nw <- negative_weight_share(f, input$x)
      if (is.null(nw)) return(NULL)
      ns <- session$ns
      bslib::card(full_screen = TRUE,
        bslib::card_header("Binary x: treated observations with negative weight (Jakiela 2021)"),
        bslib::layout_columns(col_widths = c(4, 8),
          tableOutput(ns("negative_tab")),
          plotly::plotlyOutput(ns("negative_plot"), height = "400px")))
    })
    output$negative_tab <- renderTable({
      nw <- negative_weight_share(fit(), x_ok())
      req(nw)
      data.frame(` ` = c("Treated observations", "with negative weight", "share", "Untreated with positive weight"),
                 N = c(fmt_int(nw$treated_obs), fmt_int(nw$treated_negative), fmt_pct(nw$share_treated_negative),
                       fmt_int(nw$control_positive)), check.names = FALSE)
    })
    output$negative_plot <- plotly::renderPlotly({
      f <- fit()
      req(is_binary01(f$data[[x_ok()]]))
      to_plotly(plot_negative_weights(f, x_ok()))
    })
    output$balance <- DT::renderDT({
      f <- fit()
      vars <- intersect(input$bal_vars, names(f$source))
      validate(need(length(vars) > 0, "Choose variables to compare (any columns of the data)."))
      term <- if (nzchar(input$bal_term %||% "")) input$bal_term else NULL
      fv_table(balance_table(f, x_ok(), vars, term), round_cols = c("nominal", "implicit", "std_diff", "switchers", "non_switchers"))
    })
    drop_res <- reactiveVal(NULL)
    observeEvent(list(fit(), input$x), drop_res(NULL))
    observeEvent(input$drop, {
      f <- fit()
      if (is.null(f$spec$y)) {
        showNotification("Choose an outcome to run this check.", type = "warning")
        return()
      }
      res <- withProgress(message = "Refitting", value = 0.3,
                          tryCatch(contrib_threshold(f, x_ok(), tol = input$tol),
                                   error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL }))
      drop_res(res)
    })
    output$drop_plot <- renderPlot({
      validate(need(!is.null(drop_res()), "Click the button to run the check (needs an outcome)."))
      plot_drop_path(drop_res())
    }, res = 96)
  })
}
