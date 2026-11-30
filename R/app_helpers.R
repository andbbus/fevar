# Helpers shared by the Shiny modules ---------------------------------------------

# Choices with Stata/SPSS variable labels shown next to names.
col_choices <- function(df, cols = names(df)) {
  labs <- attr(df, "var_labels")
  nm <- cols
  if (!is.null(labs)) {
    l <- labs[cols]
    has <- !is.na(l) & nzchar(l)
    nm[has] <- paste0(cols[has], " — ", l[has])
  }
  stats::setNames(cols, nm)
}

# Variables of a fit for a select input, interaction terms shown by their label.
inspect_choices <- function(fit, vars = fit$inspect) {
  lab <- x_labels(fit$spec)
  shown <- ifelse(vars %in% names(lab) & vars != lab[vars], paste0(lab[vars], "  [", vars, "]"), vars)
  stats::setNames(vars, shown)
}

numeric_cols <- function(df) names(df)[vapply(df, function(v) is.numeric(v) || is.logical(v), logical(1))]

# Suggested specification for each demo dataset.
demo_defaults <- function(name) {
  switch(name,
    sim_concentrated = list(y = "yield", x = "fert", controls = "rain", fe = c("hh", "year"),
                            unit = "hh", time = "year", cluster = "hh"),
    sim_staggered = list(y = "y", x = "treat", controls = character(), fe = c("unit", "t"),
                         unit = "unit", time = "t", cluster = "unit"),
    base_did = list(y = "y", x = c("x1", "treat"), controls = character(), fe = c("id", "period"),
                    unit = "id", time = "period", cluster = "id"),
    trade = list(y = "Euros", x = "dist_km", controls = character(),
                 fe = c("Origin", "Destination", "Product", "Year"), unit = NULL, time = "Year", cluster = NULL),
    NULL)
}

# ggplot -> plotly, keeping the subtitle and caption that ggplotly would drop.
to_plotly <- function(p, height = NULL) {
  force(p)  # evaluate req()/validate() in the plot before anything else
  labs <- ggplot2::get_labs(p)
  title <- labs$title %||% ""
  sub <- labs$subtitle
  cap <- labs$caption
  p <- p + ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL)
  pl <- plotly::ggplotly(p, tooltip = "text", height = height)
  # plotly does not wrap titles: wrap the subtitle by hand and make room for it.
  sub_lines <- if (is.null(sub)) character() else strwrap(gsub("\n", " ", sub), 80)
  ttl <- paste0("<b>", title, "</b>")
  if (length(sub_lines)) {
    ttl <- paste0(ttl, "<br><span style='font-size:12px;color:#666666'>", paste(sub_lines, collapse = "<br>"), "</span>")
  }
  pl <- plotly::layout(pl,
    title = list(text = ttl, x = 0, xanchor = "left", font = list(size = 15)),
    margin = list(t = 50 + 16 * length(sub_lines), b = 115),
    # Legend in a row under the x-axis title, not on top of it.
    legend = list(orientation = "h", x = 0, xanchor = "left", y = -0.3, yanchor = "top", title = list(text = "")))
  if (!is.null(cap)) {
    pl <- plotly::layout(pl, annotations = list(list(text = cap, x = 1, y = -0.3, xref = "paper", yref = "paper",
                                                     xanchor = "right", yanchor = "top", showarrow = FALSE,
                                                     font = list(size = 11, color = "#666666"))))
  }
  plotly::config(pl, displaylogo = FALSE, toImageButtonOptions = list(format = "png", scale = 2))
}

# Formatted DT table: percent columns and rounded numerics.
fv_table <- function(df, pct_cols = character(), round_cols = character(), digits = 3, page = 15, dom = "tip") {
  dt <- DT::datatable(df, rownames = FALSE, class = "compact stripe",
                      options = list(dom = if (nrow(df) <= page) "t" else dom, pageLength = page, scrollX = TRUE))
  pc <- intersect(pct_cols, names(df))
  rc <- intersect(round_cols, names(df))
  if (length(pc)) dt <- DT::formatPercentage(dt, pc, 1)
  if (length(rc)) dt <- DT::formatSignif(dt, rc, digits)
  dt
}

# Wrap fe_fit errors so the UI can show them instead of crashing.
safe_fit <- function(df, spec, drop_singletons) {
  tryCatch(fe_fit(df, spec, drop_singletons = drop_singletons),
           error = function(e) structure(list(msg = conditionMessage(e)), class = "fevar_error"))
}

callout <- function(text, kind = c("warning", "danger", "info")) {
  kind <- match.arg(kind)
  icon <- c(warning = "⚠️", danger = "⛔", info = "ℹ️")[[kind]]
  div(class = paste0("alert alert-", kind, " py-2 mb-2"), role = "alert", HTML(paste(icon, text)))
}

fmt_int <- function(v) format(round(v), big.mark = ",", scientific = FALSE, trim = TRUE)
fmt_pct <- function(v) if (is.na(v)) "—" else paste0(formatC(100 * v, format = "f", digits = 1), "%")
