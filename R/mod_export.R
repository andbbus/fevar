# Export tab -------------------------------------------------------------------

mod_export_ui <- function(id) {
  ns <- NS(id)
  tagList(
    bslib::card(bslib::card_header("Download"),
      bslib::card_body(
        div(class = "d-flex gap-2 flex-wrap",
            downloadButton(ns("csv"), "Residuals and weights (CSV)", class = "btn-outline-primary"),
            downloadButton(ns("code"), "R code (.R)", class = "btn-outline-primary")),
        p(class = "small text-muted mt-2",
          "The CSV has one row per observation in the estimation sample: row number in the loaded data, ids, ",
          "raw values, residuals after the FE, identifying residuals and weights. ",
          "Every interactive chart has a camera icon (top right) that saves a PNG."))),
    bslib::card(bslib::card_header("fixest code that reproduces these numbers"), verbatimTextOutput(ns("code_text")))
  )
}

mod_export_server <- function(id, fit, data) {
  moduleServer(id, function(input, output, session) {
    base_name <- reactive(tools::file_path_sans_ext(data()$name %||% "data"))
    output$csv <- downloadHandler(
      filename = function() paste0(base_name(), "_fe_variation.csv"),
      content = function(file) data.table::fwrite(export_table(fit()), file)
    )
    output$code <- downloadHandler(
      filename = function() paste0(base_name(), "_fe_variation.R"),
      content = function(file) writeLines(r_code(fit()$spec, "df", fit()$sample$drop_singletons), file)
    )
    output$code_text <- renderText(r_code(fit()$spec, "df", fit()$sample$drop_singletons))
  })
}
