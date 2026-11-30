# Variation-left tab ------------------------------------------------------------

mod_variation_ui <- function(id) {
  ns <- NS(id)
  tagList(
    bslib::card(bslib::card_header("How much variation is left, per variable"), div(DT::DTOutput(ns("table"))),
      bslib::card_footer(class = "small text-muted",
        HTML("<b>share_left_fe</b>: variance left after the fixed effects only. ",
             "<b>share_left_identifying</b> (variables of interest): left after FE, controls and the other x, ",
             "i.e. what identifies the coefficient (Frisch–Waugh–Lovell). ",
             "<b>effect_sd_*</b>: coefficient × the matching SD. Mummolo & Peterson (2018) suggest reading the ",
             "coefficient against a within-SD shift, not a raw-SD shift."))),
    bslib::layout_columns(col_widths = c(6, 6),
      bslib::card(full_screen = TRUE,
        bslib::card_header(div(class = "d-flex gap-3 align-items-center flex-wrap",
          selectInput(ns("var"), NULL, NULL, width = "180px"),
          radioButtons(ns("mode"), NULL, c("After FE only" = "fe", "Identifying (FE + controls)" = "identifying"), inline = TRUE))),
        plotOutput(ns("hist"), height = "430px")),
      bslib::card(full_screen = TRUE,
        bslib::card_header(div(class = "d-flex gap-3 align-items-center flex-wrap",
          selectizeInput(ns("order"), NULL, NULL, multiple = TRUE, width = "320px",
                         options = list(plugins = list("remove_button"), placeholder = "Order of FE terms")),
          checkboxInput(ns("shapley"), "Order-free split (Shapley)", FALSE))),
        plotOutput(ns("decomp"), height = "430px"),
        bslib::card_footer(class = "small text-muted",
          "Remove and re-add terms to change the order. The Shapley split averages over every order (up to 6 blocks)."))
    )
  )
}

mod_variation_server <- function(id, fit) {
  moduleServer(id, function(input, output, session) {
    observeEvent(fit(), {
      f <- fit()
      updateSelectInput(session, "var", choices = inspect_choices(f), selected = f$spec$x[1])
      updateSelectizeInput(session, "order", choices = f$spec$fe, selected = f$spec$fe)
    })
    output$table <- DT::renderDT({
      vt <- variance_table(fit())
      fv_table(vt, pct_cols = c("share_left_fe", "share_left_identifying"),
               round_cols = c("mean", "sd_raw", "sd_within_fe", "sd_identifying", "beta", "se",
                              "effect_sd_raw", "effect_sd_within", "effect_sd_identifying"))
    })
    output$hist <- renderPlot({
      f <- fit()
      req(input$var %in% f$inspect)
      plot_raw_vs_resid(f, input$var, input$mode)
    }, res = 96)
    output$decomp <- renderPlot({
      f <- fit()
      req(input$var %in% f$inspect)
      if (isTRUE(input$shapley)) {
        validate(need(length(f$spec$fe) + 1 <= 6, "The Shapley split handles at most 6 blocks."))
        plot_shapley(shapley_decomp(f, input$var), input$var)
      } else {
        ord <- input$order
        validate(need(length(ord) || !length(f$spec$fe), "Select at least one FE term."))
        plot_decomp(sequential_decomp(f, input$var, order = ord), input$var)
      }
    }, res = 96)
  })
}
