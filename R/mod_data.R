# Data source module -------------------------------------------------------------
#
# "File on the VM" browses and reads files on the machine running the app.
# "Upload" goes through the browser, so it shows the files of the computer the
# browser runs on (e.g. your laptop).

mod_data_ui <- function(id) {
  ns <- NS(id)
  tagList(
    radioButtons(ns("source"), "Data",
                 c("Demo" = "demo", "File on the VM" = "vm", "Upload from this computer" = "upload")),
    conditionalPanel(sprintf("input['%s'] == 'demo'", ns("source")),
                     selectInput(ns("demo"), NULL, demo_choices())),
    conditionalPanel(sprintf("input['%s'] == 'vm'", ns("source")),
      div(class = "input-group input-group-sm mb-1",
          tags$input(id = ns("dir"), type = "text", class = "form-control",
                     placeholder = "Folder on the VM"),
          actionButton(ns("go"), "Go", class = "btn-outline-secondary")),
      selectInput(ns("entry"), NULL, choices = NULL, selectize = FALSE, size = 7, width = "100%"),
      # Double-click an entry = "Open folder / load file".
      tags$script(HTML(sprintf("$(document).on('dblclick', '#%s', function(){ $('#%s').click(); });",
                               ns("entry"), ns("open")))),
      div(class = "d-flex gap-2 mb-2",
          actionButton(ns("up"), "Up", icon = icon("arrow-up"), class = "btn-sm btn-outline-secondary"),
          actionButton(ns("open"), "Open folder / load file", class = "btn-sm btn-primary")),
      div(class = "small text-muted mb-2",
          "Shows folders and data files (csv, dta, sav, xlsx, parquet, rds, …). ",
          "Double-click to open. You can also type or paste a folder or a file path above and click Go.")),
    conditionalPanel(sprintf("input['%s'] == 'upload'", ns("source")),
                     fileInput(ns("file"), NULL, placeholder = "csv, dta, sav, xlsx, parquet, rds",
                               accept = paste0(".", DATA_EXT)),
                     div(class = "small text-muted mb-2",
                         "Upload picks files on the computer your browser runs on. For files on the VM, use 'File on the VM'.")),
    uiOutput(ns("info"))
  )
}

mod_data_server <- function(id, start_dir = getOption("fevar.start_dir", "~")) {
  moduleServer(id, function(input, output, session) {
    current <- reactiveVal(NULL)
    set_data <- function(df, name, demo = NULL) {
      current(list(df = df, name = name, demo = demo, hash = rlang::hash(df)))
    }
    load <- function(expr, name, demo = NULL) {
      df <- tryCatch(withProgress(message = "Reading data", value = 0.5, expr), error = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = 8)
        NULL
      })
      if (!is.null(df)) set_data(df, name, demo)
    }
    observeEvent(list(input$source, input$demo), {
      if (identical(input$source, "demo")) load(clean_data(demo_data(input$demo)), input$demo, demo = input$demo)
    })
    observeEvent(input$file, {
      f <- input$file
      load(read_data(f$datapath, ext = tools::file_ext(f$name)), f$name)
    })

    # --- browsing the VM -------------------------------------------------------
    cwd <- reactiveVal(clean_path(start_dir))
    listing <- reactive({
      tryCatch(list_dir(cwd()), error = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = 8)
        NULL
      })
    })
    # Never let a display problem in the file list end the session.
    observe({
      updateTextInput(session, "dir", value = cwd())
      l <- listing()
      choices <- tryCatch({
        if (is.null(l) || !nrow(l)) c("(no folders or data files here)" = "")
        else stats::setNames(l$path, ifelse(l$is_dir, paste0("\U0001F4C1 ", l$name, "/"),
                                              paste0(l$name, "   (", human_size(l$size), ")")))
      }, error = function(e) {
        showNotification(paste("Could not list this folder:", conditionMessage(e)), type = "error")
        c("(could not list this folder)" = "")
      })
      updateSelectInput(session, "entry", choices = choices)
    })
    go_to <- function(p) {
      p <- clean_path(p)
      if (is_blocked(p)) {
        showNotification("That path is blocked (see blocked_paths()) and cannot be opened here.", type = "error")
      } else if (dir.exists(p)) {
        cwd(p)
      } else if (file.exists(p)) {
        cwd(dirname(p))
        load(read_data(p), basename(p))
      } else {
        showNotification(paste("Not found:", p), type = "error")
      }
    }
    observeEvent(input$up, cwd(clean_path(dirname(cwd()))))
    observeEvent(input$go, { req(nzchar(input$dir %||% "")); go_to(input$dir) })
    observeEvent(input$open, { req(nzchar(input$entry %||% "")); go_to(input$entry) })

    output$info <- renderUI({
      d <- current()
      req(d)
      p(class = "text-muted small mb-1",
        sprintf("%s: %s rows × %s columns", d$name, fmt_int(nrow(d$df)), fmt_int(ncol(d$df))))
    })
    current
  })
}
