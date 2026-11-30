# Specification object ---------------------------------------------------------

#' Split FE input into fixest terms: c("id + year", "region^year") ->
#' c("id", "year", "region^year").
parse_fe_terms <- function(fe) {
  if (is.null(fe) || !length(fe)) return(character())
  out <- unlist(lapply(fe, function(s) strsplit(s, "+", fixed = TRUE)[[1]]))
  out <- trimws(out)
  unique(out[nzchar(out)])
}

#' Define what to analyse.
#' @param x variables of interest (numeric; their identifying variation is shown)
#' @param y optional outcome
#' @param controls control terms (column names or fixest RHS terms such as i(year))
#' @param fe fixed-effect terms in fixest syntax ("id", "region^year", "id[year]")
#' @param weights optional regression-weight column
#' @param cluster optional cluster column for standard errors
#' @param unit,time optional panel ids (used only for the unit-by-time views)
fe_spec <- function(x, y = NULL, controls = character(), fe = character(), weights = NULL,
                    cluster = NULL, unit = NULL, time = NULL, label = NULL) {
  nz <- function(v) if (is.null(v) || !length(v) || identical(v, "")) NULL else v
  spec <- list(
    x = unique(as.character(x)),
    y = nz(y),
    controls = setdiff(unique(as.character(controls %||% character())), ""),
    fe = parse_fe_terms(fe),
    weights = nz(weights),
    cluster = nz(cluster),
    unit = nz(unit),
    time = nz(time)
  )
  spec$label <- label %||% spec_label(spec)
  class(spec) <- "fevar_spec"
  spec
}

#' Short human-readable label of a spec.
spec_label <- function(spec) {
  fe <- if (length(spec$fe)) paste(spec$fe, collapse = " + ") else "no FE"
  ctrl <- if (length(spec$controls)) paste0(" | controls: ", paste(spec$controls, collapse = ", ")) else ""
  paste0("FE: ", fe, ctrl)
}

print.fevar_spec <- function(x, ...) {
  cat("<fevar spec>", x$label, "\n")
  cat("  x:", paste(x$x, collapse = ", "), if (!is.null(x$y)) paste(" | y:", x$y), "\n")
  invisible(x)
}

# All columns the estimation needs (rows with NA in any of them are dropped).
spec_vars <- function(spec, data = NULL) {
  ctrl <- unlist(lapply(spec$controls, term_vars))
  fe <- unlist(lapply(spec$fe, term_vars))
  cols <- if (!is.null(data)) names(data) else character()
  xv <- unlist(lapply(spec$x, function(t) if (is_interaction(t, cols)) interaction_parts(t, cols)$var else t))
  v <- unique(c(spec$y, xv, ctrl, fe, spec$weights, spec$cluster))
  if (!is.null(data)) v <- intersect(v, names(data))
  v
}

# Problems with a spec for a given dataset ("" vector when fine).
check_spec <- function(spec, data, stop_on_error = TRUE) {
  cols <- names(data)
  p <- character()
  if (!length(spec$x)) p <- c(p, "Choose at least one variable of interest (x).")
  x_int <- spec$x[is_interaction(spec$x, cols)]
  for (t in x_int) p <- c(p, interaction_problems(t, data))
  x_plain <- setdiff(spec$x, x_int)
  named <- c(spec$y, x_plain, spec$weights, spec$cluster, spec$unit, spec$time)
  miss <- setdiff(named, cols)
  if (length(miss)) p <- c(p, paste0("Column(s) not in the data: ", paste(miss, collapse = ", "), "."))
  for (t in c(spec$controls, spec$fe)) {
    if (t %in% cols) next
    parsed <- tryCatch(str2lang(t), error = function(e) NULL)
    if (is.null(parsed)) {
      p <- c(p, paste0("Cannot parse term '", t, "'."))
      next
    }
    m <- setdiff(term_vars(t), c(cols, "i", "poly", "log", "I", "sw", "csw"))
    if (length(m)) p <- c(p, paste0("Term '", t, "' uses unknown column(s): ", paste(m, collapse = ", "), "."))
  }
  num_ok <- function(v) is.numeric(data[[v]]) || is.logical(data[[v]])
  for (v in intersect(c(x_plain, spec$y), cols)) {
    if (!num_ok(v)) p <- c(p, paste0("'", v, "' must be numeric (or 0/1)."))
  }
  if (!is.null(spec$y) && spec$y %in% spec$x) p <- c(p, "The outcome cannot also be a variable of interest.")
  both <- intersect(spec$x, spec$controls)
  if (length(both)) p <- c(p, paste0("Variable(s) both of interest and control: ", paste(both, collapse = ", "), "."))
  if (!is.null(spec$weights) && spec$weights %in% cols) {
    wv <- data[[spec$weights]]
    if (!is.numeric(wv)) p <- c(p, "Weights must be numeric.")
    else if (any(wv < 0, na.rm = TRUE)) p <- c(p, "Weights must be non-negative.")
  }
  if (length(p) && stop_on_error) stop(paste(p, collapse = "\n"), call. = FALSE)
  p
}
