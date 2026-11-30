# Overview tab ------------------------------------------------------------------

mod_overview_ui <- function(id) {
  ns <- NS(id)
  tagList(
    uiOutput(ns("boxes")),
    uiOutput(ns("warnings")),
    bslib::layout_columns(col_widths = c(5, 7),
      bslib::card(bslib::card_header("Estimation sample"), tableOutput(ns("accounting")),
                  bslib::card_footer(class = "small text-muted",
                    "Every number in the app uses this one sample. Singletons are removed repeatedly, ",
                    "as fixest and reghdfe do, because they carry no variation.")),
      bslib::card(bslib::card_header("Regression"), verbatimTextOutput(ns("model")))
    ),
    bslib::card(bslib::card_header("Fixed-effect groups and groups with variation in x"), div(DT::DTOutput(ns("switchers"))),
                bslib::card_footer(class = "small text-muted",
                  "A group identifies the coefficient only if x varies inside it ('switchers'; ",
                  "Miller, Shenhav & Grosz 2023). Groups without variation drop out of the identification ",
                  "even though their rows stay in the sample."))
  )
}

overview_warnings <- function(fit, sw_list) {
  out <- list()
  vt <- variance_table(fit)
  for (x in fit$spec$x) {
    v <- vt[vt$variable == x, ]
    if (v$status != "ok") {
      out[[length(out) + 1]] <- callout(sprintf("<b>%s</b>: %s. No variation is left to identify its coefficient.", x, v$status), "danger")
      next
    }
    ws <- weight_summary(fit, x)
    if (v$share_left_identifying < 0.05)
      out[[length(out) + 1]] <- callout(sprintf("<b>%s</b>: only %s of its variance is left after the FE and controls.",
                                                x, fmt_pct(v$share_left_identifying)))
    if (ws$eff_share < 0.05 || ws$eff_n < 50)
      out[[length(out) + 1]] <- callout(sprintf("<b>%s</b>: effective number of observations is %s (%s of N); half of the weight sits in %s observations.",
                                                x, fmt_int(ws$eff_n), fmt_pct(ws$eff_share), fmt_int(ws$n50)))
    sw <- sw_list[[x]]
    if (!is.null(sw)) for (i in seq_len(nrow(sw))) {
      g <- sw$groups[i]
      k <- sw$groups_with_variation[i]
      # Many groups (ids, regions): worry when few of them, or few of the
      # observations, have variation. Few groups (years, regions): only when
      # x varies in at most two of them.
      few <- if (g >= 20) k < 30 || sw$share_obs[i] < 0.25 else k <= 2 && k < g
      if (few)
        out[[length(out) + 1]] <- callout(sprintf("<b>%s</b>: x varies within only %s of %s <code>%s</code> groups (%s of the observations).",
                                                  x, fmt_int(k), fmt_int(g), htmltools::htmlEscape(sw$fe_term[i]),
                                                  fmt_pct(sw$share_obs[i])))
    }
  }
  out
}

mod_overview_server <- function(id, fit) {
  moduleServer(id, function(input, output, session) {
    sw_list <- reactive({
      f <- fit()
      stats::setNames(lapply(f$spec$x, function(x) {
        if (variance_table(f)$status[variance_table(f)$variable == x] == "constant in sample") return(NULL)
        switcher_table(f, x)
      }), f$spec$x)
    })
    output$boxes <- renderUI({
      f <- fit()
      acc <- f$sample$accounting
      x1 <- f$spec$x[1]
      vt <- variance_table(f)
      ws <- weight_summary(f, x1)
      share <- vt$share_left_identifying[vt$variable == x1]
      bslib::layout_columns(fill = FALSE,
        bslib::value_box("Estimation sample", fmt_int(acc$n[4]),
                         p(sprintf("of %s rows; %s singletons dropped", fmt_int(acc$n[1]), fmt_int(acc$n[3])))),
        bslib::value_box(paste("Variance left in", x1), fmt_pct(share), p("after FE, controls and other x")),
        bslib::value_box(paste("Effective N for", x1), fmt_int(ws$eff_n), p(sprintf("%s of the sample", fmt_pct(ws$eff_share)))),
        bslib::value_box("Half the weight sits in", if (is.na(ws$n50)) "—" else fmt_int(ws$n50), p("observations"))
      )
    })
    output$warnings <- renderUI(tagList(overview_warnings(fit(), sw_list())))
    output$accounting <- renderTable({
      a <- fit()$sample$accounting
      a$n <- fmt_int(a$n)
      fs <- fit()$sample$fe_sizes
      if (length(fs)) a <- rbind(a, data.frame(step = paste("Groups:", names(fs)), n = fmt_int(fs)))
      names(a) <- c("", "N")
      a
    }, striped = TRUE, spacing = "s")
    output$model <- renderPrint({
      f <- fit()
      if (is.null(f$model)) {
        cat("No outcome chosen: only the variation in x is analysed.\n")
      } else {
        if (!length(stats::coef(f$model))) {
          cat("No coefficient can be estimated: the variables of interest are fully absorbed",
              "by the fixed effects and controls.\n")
          return(invisible())
        }
        # Plain numeric matrix: coeftable() carries attributes that print() would show.
        ct <- as.matrix(as.data.frame(fixest::coeftable(f$model)))
        stats::printCoefmat(ct, digits = 4, signif.legend = FALSE)
        cat("\nStandard errors:", f$vcov_label, "\nN =", fmt_int(stats::nobs(f$model)), "\n")
      }
    })
    output$switchers <- DT::renderDT({
      l <- sw_list()
      tabs <- Filter(Negate(is.null), lapply(names(l), function(x) if (!is.null(l[[x]])) cbind(x = x, l[[x]])))
      # need() treats 0 as TRUE: compare explicitly.
      validate(need(length(tabs) > 0, "No fixed effects in the specification."))
      fv_table(do.call(rbind, tabs), pct_cols = c("share_groups", "share_obs"))
    })
  })
}
