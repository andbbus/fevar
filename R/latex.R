# LaTeX table of drop_influential() results -----------------------------------------
#
# booktabs rules and a threeparttable, so the notes under the table take its width.
# The numbers are those of plot_drops(): each step's model, as confint() and
# etable() report it.

DROP_STATS <- c("se", "ci", "p", "change_se", "obs_dropped", "n")

#' LaTeX table of one or more drop_influential() results.
#'
#' @param ... results of drop_influential(). Several go in one table: as panels
#'   (layout "rows") or column blocks ("columns"); their argument names, if given,
#'   name the panels: latex_drops(Observations = dr1, Firms = dr2).
#' @param file path of the .tex file to write (overwritten if it exists). NULL:
#'   return the LaTeX, which prints in the console.
#' @param title the table's title, set with \\caption{} above the table. NULL: a
#'   default title; FALSE: none.
#' @param caption the text under the table (its notes). NULL: a default note that
#'   says how the drops were chosen, the standard errors and the interval level.
#'   Your own text replaces it; with auto_note = TRUE the default follows yours.
#'   FALSE: no note.
#' @param label \\label{} for cross-references, e.g. "tab:drops".
#' @param layout "rows": one row per step (best for many steps); "columns": one
#'   column per step, like a regression table, standard errors in parentheses and
#'   intervals in brackets under the estimate. With intervals, about 4 to 5 columns
#'   fit a page: for more steps use "rows", leave "ci" out of `stats`, or set a
#'   smaller font_size.
#' @param stats what to show besides the estimate, any of "se", "ci", "p",
#'   "change_se" (change from the full sample, in full-sample SEs), "obs_dropped"
#'   (observations dropped so far), "n".
#' @param coef_label name of the coefficient in the table (LaTeX), e.g.
#'   "Minimum wage". Default: its name in the model, escaped.
#' @param dropped_labels names for what each step dropped (LaTeX), e.g. firm names
#'   instead of row numbers (or use id = in drop_influential()): a character vector of length k, or a list of them
#'   with several results. Default: "row 835", "product P3", "exporter E1, year 2016".
#' @param level confidence level of the intervals.
#' @param digits decimals of the estimates, SEs and intervals.
#' @param stars FALSE, TRUE (* p < 0.1, ** p < 0.05, *** p < 0.01) or three
#'   decreasing thresholds.
#' @param font_size e.g. "small" or "footnotesize"; NULL keeps the document's.
#' @param placement float placement, e.g. "htbp", or "H" (needs \\usepackage{float}).
#' @param standalone TRUE: a complete document that compiles on its own; FALSE: the
#'   table only, for \\input{} (needs \\usepackage{booktabs, threeparttable}).
#' @return the LaTeX code (class fevar_latex), invisibly when written to `file`.
#'
#' Title, caption, coef_label, dropped_labels and panel names are used as LaTeX,
#' as you write them (so "$\\beta$" works, and a literal _ or % needs a backslash).
#' Everything taken from the data or the model is escaped.
latex_drops <- function(..., file = NULL, title = NULL, caption = NULL, label = NULL,
                        layout = c("rows", "columns"), stats = c("se", "ci", "p", "n"),
                        coef_label = NULL, dropped_labels = NULL, auto_note = is.null(caption),
                        level = 0.95, digits = 3, stars = FALSE, font_size = NULL,
                        placement = "htbp", standalone = FALSE) {
  drs <- check_drops(list(...), level, "latex_drops")
  layout <- match.arg(layout)
  stats <- if (length(stats)) match.arg(stats, DROP_STATS, several.ok = TRUE) else character()
  stats <- DROP_STATS[DROP_STATS %in% stats]
  if (!is.numeric(digits) || length(digits) != 1 || digits < 0) stop("digits must be a number, e.g. 3.", call. = FALSE)
  thr <- star_thresholds(stars)
  out_path <- if (!is.null(file)) check_write_path(file)

  # Panels: names given by the user (LaTeX), otherwise what was dropped.
  nm <- names(drs) %||% rep("", length(drs))
  dirs <- vapply(drs, function(dr) dr$direction, "")
  auto <- vapply(drs, function(dr) paste("Dropping", drop_words(dr)[2]), "")
  if (length(unique(dirs)) > 1) auto <- paste0(auto, ", ", ifelse(dirs == "toward_zero", "towards zero", "either direction"))
  nm[nm == ""] <- auto[nm == ""]

  if (!is.null(dropped_labels) && !is.list(dropped_labels)) dropped_labels <- list(dropped_labels)
  d <- lapply(seq_along(drs), function(i) {
    p <- drop_path(drs[[i]], nm[i], level)
    p$label <- tex_escape(p$dropped)
    own <- if (length(dropped_labels) >= i) dropped_labels[[i]]
    if (!is.null(own)) {
      if (length(own) != nrow(p) - 1)
        stop(sprintf("dropped_labels: %d labels for %d steps.", length(own), nrow(p) - 1), call. = FALSE)
      p$label[-1] <- own
    }
    p$change_se <- (p$beta - p$beta[1]) / p$se[1]
    p
  })
  b0 <- vapply(d, function(p) p$beta[1], 0)
  s0 <- vapply(d, function(p) p$se[1], 0)
  same_start <- all(abs(b0 - b0[1]) <= 1e-8 * max(1, abs(b0[1]))) && all(abs(s0 - s0[1]) <= 1e-8 * max(1, s0[1]))
  if (layout == "columns" && length(d) > 1 && !same_start)
    stop("These results start from different full-sample estimates; use layout = \"rows\".", call. = FALSE)

  xs <- unique(vapply(drs, function(dr) dr$x, ""))
  coef_tex <- coef_label %||% (if (length(xs) == 1) tex_escape(xs) else "Coefficient")
  types <- unique(unlist(lapply(d, function(p) p$vcov_type[nzchar(p$vcov_type)])))
  lev <- paste0(formatC(100 * level, format = "fg"), "\\%")

  f <- list(
    coef = function(p) paste0(tex_num(p$beta, digits), star_marks(p$p, thr)),
    se = function(p) tex_num(p$se, digits),
    ci = function(p) ifelse(is.na(p$lo), "", sprintf("[%s, %s]", tex_num(p$lo, digits), tex_num(p$hi, digits))),
    p = function(p) tex_p(p$p),
    change_se = function(p) ifelse(p$step == 0, "", tex_num(p$change_se, 2)),
    obs_dropped = function(p) tex_int(p$obs_dropped),
    n = function(p) tex_int(p$n)
  )
  body <- if (layout == "rows") rows_body(d, nm, stats, f, lev, same_start)
          else columns_body(d, nm, stats, f, coef_tex, same_start)

  # Title and notes.
  units <- unique(lapply(drs, drop_words))
  words <- if (length(units) == 1) units[[1]] else c("observation or group", "observations or groups")
  title_tex <- if (isFALSE(title) || identical(title, "")) NULL
               else title %||% sprintf("Coefficient on %s after dropping the most influential %s", coef_tex, words[2])
  note <- c(if (is.character(caption)) caption,
            if (isTRUE(auto_note) && !isFALSE(caption)) default_note(drs, words, coef_tex, types, stats, layout, lev),
            if (length(thr)) sprintf("$^{*}$ $p<%s$, $^{**}$ $p<%s$, $^{***}$ $p<%s$.", thr[1], thr[2], thr[3]))
  note <- paste(note, collapse = " ")

  size <- if (!is.null(font_size)) if (startsWith(font_size, "\\")) font_size else paste0("\\", font_size)
  pkgs <- paste0("booktabs, threeparttable", if (grepl("H", placement, fixed = TRUE)) ", float")
  tex <- c(
    sprintf("%% Made with fevar::latex_drops(). Needs \\usepackage{%s}.", pkgs),
    sprintf("\\begin{table}[%s]", placement),
    "\\centering",
    size,
    "\\begin{threeparttable}",
    if (!is.null(title_tex)) sprintf("\\caption{%s}", title_tex),
    if (!is.null(label)) sprintf("\\label{%s}", label),
    sprintf("\\begin{tabular}{%s}", body$align),
    "\\toprule",
    body$lines,
    "\\bottomrule",
    "\\end{tabular}",
    if (nzchar(note)) c("\\begin{tablenotes}[flushleft]", "\\footnotesize",
                        paste0("\\item \\textit{Notes:} ", note), "\\end{tablenotes}"),
    "\\end{threeparttable}",
    "\\end{table}"
  )
  if (isTRUE(standalone))
    tex <- c("\\documentclass{article}", "\\usepackage[T1]{fontenc}", sprintf("\\usepackage{%s}", pkgs),
             "\\begin{document}", tex[-1], "\\end{document}")
  tex <- structure(paste(tex, collapse = "\n"), class = "fevar_latex")
  if (!is.null(out_path)) {
    writeLines(tex, out_path, useBytes = TRUE)
    message("Wrote ", out_path)
    return(invisible(tex))
  }
  tex
}

print.fevar_latex <- function(x, ...) {
  cat(x, "\n", sep = "")
  invisible(x)
}

# One row per step; several results as panels. Columns: what was dropped, the
# estimate, then the chosen stats.
rows_body <- function(d, nm, stats, f, lev, same_start) {
  heads <- c(se = "SE", ci = paste(lev, "CI"), p = "$p$", change_se = "Change (SEs)",
             obs_dropped = "Obs.\\ dropped", n = "$N$")
  align <- c(se = "r", ci = "c", p = "r", change_se = "r", obs_dropped = "r", n = "r")
  cells <- function(p, rows) {
    m <- cbind(ifelse(p$step == 0, "Full sample", paste("Step", p$step)), ifelse(p$step == 0, "", p$label),
               f$coef(p), do.call(cbind, lapply(stats, function(s) f[[s]](p))))
    m[rows, , drop = FALSE]
  }
  nc <- 3 + length(stats)
  blocks <- list(c("", "Dropped", "Coefficient", heads[stats]))
  kind <- "head"
  several <- length(d) > 1
  if (several && same_start) { blocks <- c(blocks, list(cells(d[[1]], 1))); kind <- c(kind, "row") }
  for (i in seq_along(d)) {
    if (several) {
      blocks <- c(blocks, list(sprintf("\\multicolumn{%d}{@{}l}{\\textit{Panel %s: %s}}", nc, LETTERS[i], nm[i])))
      kind <- c(kind, "panel")
    }
    rows <- if (several && same_start) which(d[[i]]$step > 0) else seq_len(nrow(d[[i]]))
    blocks <- c(blocks, list(cells(d[[i]], rows)))
    kind <- c(kind, "row")
  }
  # Pad the table cells into aligned columns of the .tex source.
  tab <- do.call(rbind, blocks[kind != "panel"])
  w <- apply(tab, 2, function(v) max(nchar(v)))
  fmt <- function(m) {
    m <- vapply(seq_len(ncol(m)), function(j) formatC(m[, j], width = -w[j]), character(nrow(m)))
    m <- matrix(m, ncol = length(w))
    paste0(apply(m, 1, paste, collapse = " & "), " \\\\")
  }
  lines <- character()
  for (j in seq_along(blocks)) {
    lines <- c(lines, switch(kind[j],
      head = c(fmt(matrix(blocks[[j]], nrow = 1)), "\\midrule"),
      panel = c(if (j > 2) "\\addlinespace", paste0(blocks[[j]], " \\\\")),
      row = fmt(blocks[[j]])))
  }
  list(align = paste0("@{}ll", "r", paste(align[stats], collapse = ""), "@{}"), lines = lines)
}

# One column per step (the full sample first, once), like a regression table.
columns_body <- function(d, nm, stats, f, coef_tex, same_start) {
  cols <- c(list(d[[1]][1, , drop = FALSE]), lapply(d, function(p) p[p$step > 0, , drop = FALSE]))
  all_p <- do.call(rbind, cols)
  k <- vapply(cols[-1], nrow, 0L)
  nc <- nrow(all_p)
  row <- function(lab, v) paste0(paste(c(lab, v), collapse = " & "), " \\\\")
  starts <- 2 + cumsum(c(0, k[-length(k)]))
  spans <- paste(sprintf("\\multicolumn{%d}{c}{%s}", k, nm), collapse = " & ")
  rules <- paste(sprintf("\\cmidrule(l{3pt}r{3pt}){%d-%d}", starts + 1, starts + k), collapse = " ")
  head <- c(row("", c("Full", spans)), rules,
            row("", c("sample", unlist(lapply(k, seq_len)))), "\\midrule")
  coef_lines <- c(row(coef_tex, f$coef(all_p)),
                  if ("se" %in% stats) row("", ifelse(nzchar(f$se(all_p)), paste0("(", f$se(all_p), ")"), "")),
                  if ("ci" %in% stats) row("", f$ci(all_p)))
  info <- c(row("Dropped", ifelse(all_p$step == 0, "", all_p$label)),
            if ("p" %in% stats) row("$p$-value", f$p(all_p)),
            if ("change_se" %in% stats) row("Change (SEs)", f$change_se(all_p)),
            if ("obs_dropped" %in% stats) row("Obs.\\ dropped", f$obs_dropped(all_p)),
            if ("n" %in% stats) row("Observations", f$n(all_p)))
  list(align = paste0("@{}l", strrep("c", nc), "@{}"), lines = c(head, coef_lines, "\\midrule", info))
}

default_note <- function(drs, words, coef_tex, types, stats, layout, lev) {
  dirs <- unique(vapply(drs, function(dr) dr$direction, ""))
  how <- if (length(dirs) > 1) "furthest in the direction given for its panel"
         else if (dirs == "toward_zero") "furthest towards zero"
         else "furthest from the full-sample estimate"
  all_refit <- all(vapply(drs, function(dr) !is.null(dr$n_groups) && dr$candidates >= dr$n_groups, logical(1)))
  cands <- unique(vapply(drs, function(dr) dr$candidates, 0))
  # How each drop is chosen: k is how many are dropped, `candidates` how many are tried per step.
  ranked <- sprintf("To find it, the remaining %s are ranked by an approximation of their influence, and the model is re-estimated without ",
                    words[2])
  choose <- if (all_refit) sprintf("It is found by re-estimating the model without each remaining %s in turn.", words[1])
            else if (length(cands) == 1 && cands == 1) paste0(ranked, "the highest-ranked one.")
            else paste0(ranked, sprintf("each of the %s highest-ranked in turn.",
                                        if (length(cands) == 1) format(cands, big.mark = ",") else "few"))
  se <- if (length(types) == 1) se_phrase(types) else "standard errors as in each model"
  c(sprintf("Each step drops one more %s: the one whose removal, given those already dropped, moves the coefficient on %s %s. %s",
            words[1], coef_tex, how, choose),
    if (layout == "columns") {
      paste0(cap1(se), if ("se" %in% stats) " in parentheses", if ("ci" %in% stats) paste0("; ", lev, " confidence intervals in brackets"), ".")
    } else paste0("Standard errors: ", trimws(sub(" ?standard errors", "", se)), ".",
                  if ("ci" %in% stats) paste0(" CI: ", lev, " confidence interval.")),
    if ("change_se" %in% stats) "Change: change in the coefficient from the full sample, in full-sample standard errors.")
}

# What a result dropped, singular and plural, escaped: "observation(s)",
# "exporter $\times$ year group(s)", or the words given with name =.
drop_words <- function(dr) tex_escape(drops_name(dr))

# fixest's vcov type, as words: "Clustered (id)" -> "standard errors clustered by id".
se_phrase <- function(type) {
  t <- tex_escape(type)
  if (grepl("^Clustered \\(", type)) return(paste("standard errors clustered by", tex_escape(sub("^Clustered \\((.*)\\)$", "\\1", type))))
  if (grepl("^(Two|Three|Four)-way \\(", type)) {
    v <- strsplit(sub("^[^(]*\\((.*)\\)$", "\\1", type), " & ", fixed = TRUE)[[1]]
    return(paste(tolower(sub(" .*", "", type)), "clustered standard errors, by", paste(tex_escape(v), collapse = " and ")))
  }
  paste(se_words(t), "standard errors")
}

cap1 <- function(s) paste0(toupper(substr(s, 1, 1)), substring(s, 2))

star_thresholds <- function(stars) {
  if (isFALSE(stars) || is.null(stars)) return(numeric())
  thr <- if (isTRUE(stars)) c(0.1, 0.05, 0.01) else stars
  if (!is.numeric(thr) || length(thr) != 3 || is.unsorted(rev(thr)) || any(thr <= 0 | thr >= 1))
    stop("stars: TRUE, FALSE or three decreasing thresholds such as c(0.1, 0.05, 0.01).", call. = FALSE)
  thr
}

star_marks <- function(p, thr) {
  if (!length(thr)) return(rep("", length(p)))
  n <- ifelse(is.na(p), 0L, (p < thr[1]) + (p < thr[2]) + (p < thr[3]))
  ifelse(n > 0, sprintf("$^{%s}$", strrep("*", n)), "")
}

# Fixed decimals, a real minus sign, no "-0.000".
tex_num <- function(x, digits) {
  r <- round(x, digits)
  r[!is.na(r) & r == 0] <- 0
  ifelse(is.na(x), "", paste0(ifelse(!is.na(r) & r < 0, "$-$", ""), formatC(abs(r), format = "f", digits = digits)))
}

tex_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "$<$0.001", formatC(p, format = "f", digits = 3)))

tex_int <- function(v) ifelse(is.na(v), "", format(round(v), big.mark = ",", scientific = FALSE, trim = TRUE))

# Text from the data or the model, made safe for LaTeX.
tex_escape <- function(s) {
  s <- as.character(s)
  s <- gsub("\\", "\001", s, fixed = TRUE)
  for (ch in c("&", "%", "$", "#", "_", "{", "}")) s <- gsub(ch, paste0("\\", ch), s, fixed = TRUE)
  s <- gsub("~", "\\textasciitilde{}", s, fixed = TRUE)
  s <- gsub("^", "\\textasciicircum{}", s, fixed = TRUE)
  s <- gsub("\001", "\\textbackslash{}", s, fixed = TRUE)
  s <- gsub("\u00d7", "$\\times$", s, fixed = TRUE)
  s <- gsub("\u2212", "$-$", s, fixed = TRUE)
  s
}

# The .tex file's path, checked: its folder exists and is not blocked (blocked_paths()).
check_write_path <- function(file) {
  if (!is.character(file) || length(file) != 1 || !nzchar(file)) stop("file must be a path, e.g. \"tables/drops.tex\".", call. = FALSE)
  p <- clean_path(file)
  roots <- blocked_paths()
  refuse <- function(x) stop("Refusing to write into a blocked path (", x, ").", call. = FALSE)
  if (is_blocked(p, roots)) refuse(p)
  dir <- dirname(p)
  if (!dir.exists(dir)) stop("The folder ", dir, " does not exist.", call. = FALSE)
  real <- file.path(normalizePath(dir), basename(p))
  if (is_blocked(real, roots)) refuse(real)
  real
}
