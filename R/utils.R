# Small internal helpers ------------------------------------------------------

.datatable.aware <- TRUE

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || identical(a, "")) b else a

# Backtick-quote names that are not syntactic R names.
bt <- function(v) {
  if (!length(v)) return(character())
  ifelse(make.names(v) == v, v, paste0("`", v, "`"))
}

# Quote a term only when it is exactly a column name (leave fixest syntax alone).
quote_term <- function(term, cols) ifelse(term %in% cols, bt(term), term)

# Weighted helpers. `w = NULL` means equal weights. Population denominators are
# used throughout so that SD(within) / SD(raw) = sqrt(share of variance left).
wmean <- function(v, w = NULL) if (is.null(w)) mean(v) else sum(w * v) / sum(w)
wsum_sq <- function(r, w = NULL) if (is.null(w)) sum(r^2) else sum(w * r^2)
wss_centered <- function(v, w = NULL) wsum_sq(v - wmean(v, w), w)
wtotal <- function(n, w = NULL) if (is.null(w)) n else sum(w)
wsd <- function(v, w = NULL) sqrt(wss_centered(v, w) / wtotal(length(v), w))

# Build a fixest formula from character pieces.
make_fml <- function(lhs, rhs = character(), fe = character()) {
  l <- if (length(lhs) > 1) paste0("c(", paste(bt(lhs), collapse = ", "), ")") else bt(lhs)
  r <- if (length(rhs)) paste(rhs, collapse = " + ") else "1"
  f <- paste(l, "~", r)
  if (length(fe)) f <- paste(f, "|", paste(fe, collapse = " + "))
  stats::as.formula(f, env = globalenv())
}

one_sided <- function(v) if (is.null(v)) NULL else stats::as.formula(paste("~", bt(v)), env = globalenv())

# One place for every feols call, so tolerance and sample handling never drift.
fit_feols <- function(fml, data, spec, fixef.rm = "none", tol = 1e-10, vcov = NULL, ...) {
  args <- list(fml = fml, data = data, fixef.rm = fixef.rm, fixef.tol = tol,
               fixef.iter = 20000, notes = FALSE, warn = FALSE, ...)
  if (!is.null(spec$weights)) args$weights <- one_sided(spec$weights)
  if (!is.null(vcov)) args$vcov <- vcov
  if (!is.null(spec[["ssc"]])) args$ssc <- spec[["ssc"]]
  do.call(fixest::feols, args)
}

# Residual matrix with known column names (works for single and multi LHS).
resid_mat <- function(m, lhs) {
  if (inherits(m, "fixest_multi")) {
    r <- do.call(cbind, lapply(seq_along(lhs), function(i) stats::resid(m[[i]])))
  } else {
    r <- stats::resid(m)
  }
  r <- as.matrix(r)
  colnames(r) <- lhs
  r
}

# Columns of a term such as "a", "a^b", "id[year]", "`my var`^b".
term_vars <- function(term) {
  vars <- tryCatch(all.vars(str2lang(term)), error = function(e) character())
  unique(vars)
}

# The grouping part of a FE term: "id[year]" -> c("id"); "a^b" -> c("a", "b").
term_group_vars <- function(term) {
  g <- sub("\\[.*$", "", term)
  parts <- strsplit(g, "^", fixed = TRUE)[[1]]
  gsub("`", "", trimws(parts))
}

# Integer group id for a FE term (or a plain column), computed with data.table.
group_key <- function(d, term) {
  vars <- term_group_vars(term)
  dt <- data.table::as.data.table(stats::setNames(lapply(vars, function(v) d[[v]]),
                                                   paste0("v", seq_along(vars))))
  dt[, .fevar_g := .GRP, by = c(names(dt))]
  dt[[".fevar_g"]]
}

# Threshold under which a residual counts as zero (scale-relative).
zero_tol <- function(v, w = NULL) {
  s <- wsd(v, w)
  if (!is.finite(s) || s == 0) return(0)
  1e-7 * s
}

is_binary01 <- function(v) {
  u <- unique(v[!is.na(v)])
  length(u) <= 2 && all(u %in% c(0, 1))
}

fmt_num <- function(v, digits = 3) formatC(v, digits = digits, format = "fg", flag = "#")
fmt_int <- function(v) format(round(v), big.mark = ",", scientific = FALSE, trim = TRUE)

# Residuals of `lhs` on `rhs` + `fe`. When every RHS term is collinear with the FE,
# fixest returns a void model without residuals; the residuals then equal those
# on the FE alone, so refit without the RHS.
resid_fit <- function(lhs, rhs, fe, d, spec, tol = 1e-10) {
  m <- fit_feols(make_fml(lhs, rhs, fe), d, spec, tol = tol)
  void <- function(mm) is.null(mm$residuals)
  any_void <- if (inherits(m, "fixest_multi")) any(vapply(seq_along(lhs), function(i) void(m[[i]]), logical(1))) else void(m)
  if (any_void && length(rhs)) m <- fit_feols(make_fml(lhs, character(), fe), d, spec, tol = tol)
  resid_mat(m, lhs)
}
