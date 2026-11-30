# Specification module (sidebar) ---------------------------------------------------

mod_spec_ui <- function(id) {
  ns <- NS(id)
  multi <- list(plugins = list("remove_button"))
  creatable <- list(plugins = list("remove_button"), create = TRUE, persist = FALSE)
  tagList(
    selectizeInput(ns("x"), "Variables of interest (x)", NULL, multiple = TRUE,
                   options = c(creatable, list(placeholder = "Click, then type to search"))),
    uiOutput(ns("x_note")),
    selectizeInput(ns("y"), "Outcome (optional)", NULL, options = list(allowEmptyOption = TRUE)),
    selectizeInput(ns("fe"), "Fixed effects", NULL, multiple = TRUE, options = creatable),
    div(class = "small text-muted mb-2",
        "Pick columns, or type fixest terms: ", code("region^year"), " (interaction), ", code("id[year]"),
        " (a slope for each id)."),
    selectizeInput(ns("controls"), "Controls", NULL, multiple = TRUE, options = creatable),
    div(class = "small text-muted mb-2",
        "Interactions: type ", code("a:b"), " in x or controls, or use the builder below."),
    bslib::accordion(open = FALSE, class = "mb-2",
      bslib::accordion_panel("Interactions",
        selectizeInput(ns("int_vars"), "Interact", NULL, multiple = TRUE,
                       options = list(maxItems = 3, plugins = list("remove_button"))),
        radioButtons(ns("int_target"), NULL,
                     c("as a variable of interest (a:b)" = "x", "as a control (a:b)" = "controls",
                       "as a fixed effect (a^b)" = "fe")),
        checkboxInput(ns("int_main"), "Also add the main effects as controls", TRUE),
        actionButton(ns("int_add"), "Add interaction", class = "btn-sm btn-outline-primary w-100"),
        div(class = "small text-muted mt-2",
            "a:b is the product a \u00d7 b. With a categorical variable (e.g. region) you get one term per ",
            "category; when the main effect is in the model the first category is the reference. ",
            "Write ", code("a:i.code"), " to treat a numeric code as categorical.")
      ),
      bslib::accordion_panel("Panel ids, weights, clusters",
        selectizeInput(ns("unit"), "Unit id (for the unit × time grid)", NULL),
        selectizeInput(ns("time"), "Time id", NULL),
        selectizeInput(ns("weights"), "Regression weights", NULL),
        selectizeInput(ns("cluster"), "Cluster standard errors by", NULL),
        checkboxInput(ns("drop_singletons"), "Drop singletons", TRUE)
      )
    ),
    uiOutput(ns("problems")),
    actionButton(ns("run"), "Run", class = "btn-primary w-100", icon = icon("play"))
  )
}

mod_spec_server <- function(id, data) {
  moduleServer(id, function(input, output, session) {
    base <- reactiveValues(num = NULL, all = NULL)
    extra <- reactiveValues(x = character(), controls = character(), fe = character())
    observeEvent(data(), {
      d <- data()
      df <- d$df
      num <- col_choices(df, numeric_cols(df))
      all <- col_choices(df)
      base$num <- num
      base$all <- all
      extra$x <- character()
      extra$controls <- character()
      extra$fe <- character()
      updateSelectizeInput(session, "int_vars", choices = all, selected = character(), server = TRUE)
      def <- if (!is.null(d$demo)) demo_defaults(d$demo) else NULL
      none <- c("(none)" = "")
      updateSelectizeInput(session, "x", choices = num, selected = def$x %||% character(), server = TRUE)
      updateSelectizeInput(session, "y", choices = c(none, num), selected = def$y %||% "", server = TRUE)
      updateSelectizeInput(session, "fe", choices = all, selected = def$fe %||% character(), server = TRUE)
      updateSelectizeInput(session, "controls", choices = all, selected = def$controls %||% character(), server = TRUE)
      updateSelectizeInput(session, "unit", choices = c(none, all), selected = def$unit %||% "", server = TRUE)
      updateSelectizeInput(session, "time", choices = c(none, all), selected = def$time %||% "", server = TRUE)
      updateSelectizeInput(session, "weights", choices = c(none, num), selected = "", server = TRUE)
      updateSelectizeInput(session, "cluster", choices = c(none, all), selected = def$cluster %||% "", server = TRUE)
    })
    # Interaction builder: adds "a:b" to x or controls, or "a^b" to the FE.
    add_terms <- function(target, terms, keep) {
      extra[[target]] <- unique(c(extra[[target]], terms))
      pool <- if (target == "x") base$num else base$all
      choices <- c(pool, stats::setNames(extra[[target]], extra[[target]]))
      updateSelectizeInput(session, target, choices = choices, selected = unique(c(keep, terms)), server = TRUE)
    }
    observeEvent(input$int_add, {
      v <- input$int_vars
      if (length(v) < 2) {
        showNotification("Pick two or three variables to interact.", type = "warning")
        return()
      }
      target <- input$int_target
      term <- paste(v, collapse = if (target == "fe") "^" else ":")
      if (target != "fe") {
        p <- interaction_problems(term, data()$df)
        if (length(p)) {
          showNotification(paste(p, collapse = " "), type = "error", duration = 8)
          return()
        }
      }
      mains <- if (target != "fe" && isTRUE(input$int_main)) setdiff(v, c(input$x, input$controls, input$y)) else character()
      if (target == "controls") {
        add_terms("controls", c(term, mains), input$controls)
      } else {
        add_terms(target, term, input[[target]])
        if (length(mains)) add_terms("controls", mains, input$controls)
      }
      updateSelectizeInput(session, "int_vars", selected = character())
    })

    # Say how many columns the x list offers, so a short list is not a mystery.
    output$x_note <- renderUI({
      d <- data()
      req(d)
      n_num <- length(numeric_cols(d$df))
      n_all <- ncol(d$df)
      div(class = "small text-muted mb-2", if (n_num == n_all) {
        sprintf("All %s columns are numeric and listed (scroll, or type to search).", fmt_int(n_all))
      } else {
        sprintf("%s of %s columns are numeric and listed here (scroll, or type to search). The other %s (text or factor) can be fixed effects, controls or groups.",
                fmt_int(n_num), fmt_int(n_all), fmt_int(n_all - n_num))
      })
    })

    spec <- reactive({
      fe_spec(x = input$x %||% character(), y = input$y, controls = input$controls %||% character(),
              fe = input$fe %||% character(), weights = input$weights, cluster = input$cluster,
              unit = input$unit, time = input$time)
    })
    problems <- reactive({
      req(data())
      check_spec(spec(), data()$df, stop_on_error = FALSE)
    })
    output$problems <- renderUI({
      p <- problems()
      if (!length(p)) return(NULL)
      tagList(lapply(p, function(m) callout(htmltools::htmlEscape(m), "warning")))
    })
    list(spec = spec, run = reactive(input$run), drop_singletons = reactive(isTRUE(input$drop_singletons)))
  })
}
