# Interactions among variables of interest ------------------------------------------
#
# A variable of interest written "a:b" (or "a:b:c") is the product of its parts.
# A categorical part g gives one term per category, a * (g == level). When the main
# effect of the numeric part is also in the model (as x or control), the first
# category is the reference and is left out, as in fixest's i(g, a, ref = first).
# Prefix "i." forces a numeric code to be treated as categorical (a:i.region),
# "c." forces a part to be numeric. At most one categorical part per interaction.
#
# The terms become ordinary columns with safe names - fixest misreads ":" inside
# column names - e.g. "treat_x_post", "fert_x_region_R2"; their labels read
# "treat × post", "fert × region = R2".

MAX_LEVELS <- 30

is_interaction <- function(term, cols) {
  grepl(":", term, fixed = TRUE) & !grepl("(", term, fixed = TRUE) & !(term %in% cols)
}

# Parts of "a:i.g" -> list(var = c("a", "g"), cat = c(FALSE, TRUE) or NA = decide from data)
interaction_parts <- function(term, cols = character()) {
  raw <- gsub("`", "", trimws(strsplit(term, ":", fixed = TRUE)[[1]]))
  forced <- rep(NA, length(raw))
  var <- raw
  for (i in seq_along(raw)) {
    if (raw[i] %in% cols) next
    if (startsWith(raw[i], "i.")) { forced[i] <- TRUE; var[i] <- substring(raw[i], 3) }
    else if (startsWith(raw[i], "c.")) { forced[i] <- FALSE; var[i] <- substring(raw[i], 3) }
  }
  list(var = var, forced_cat = forced)
}

part_is_categorical <- function(data, var, forced) {
  if (!is.na(forced)) return(forced)
  v <- data[[var]]
  !(is.numeric(v) || is.logical(v))
}

# Same term regardless of the order of its parts (to spot main effects).
norm_term <- function(t) {
  if (!grepl(":", t, fixed = TRUE)) return(sub("^[ic]\\.", "", t))
  paste(sort(sub("^[ic]\\.", "", gsub("`", "", trimws(strsplit(t, ":", fixed = TRUE)[[1]])))), collapse = ":")
}

#' Problems with an interaction term for a dataset (empty when fine).
interaction_problems <- function(term, data) {
  pp <- interaction_parts(term, names(data))
  parts <- pp$var
  if (length(parts) < 2 || any(!nzchar(parts))) return(paste0("Cannot read the interaction '", term, "'. Write it as a:b."))
  if (length(parts) > 3) return(paste0("Interaction '", term, "' has more than three parts."))
  miss <- setdiff(parts, names(data))
  if (length(miss)) return(paste0("Interaction '", term, "' uses unknown column(s): ", paste(miss, collapse = ", "), "."))
  is_cat <- vapply(seq_along(parts), function(i) part_is_categorical(data, parts[i], pp$forced_cat[i]), logical(1))
  p <- character()
  if (all(is_cat)) {
    p <- c(p, paste0("Interaction '", term, "' has only categorical parts; use the fixed effect ",
                     paste(parts, collapse = "^"), " instead."))
  } else if (sum(is_cat) > 1) {
    p <- c(p, paste0("Interaction '", term, "' has more than one categorical part; use at most one."))
  }
  for (g in parts[is_cat]) {
    nl <- length(unique(stats::na.omit(data[[g]])))
    if (nl > MAX_LEVELS) p <- c(p, sprintf("'%s' has %d categories; an interaction allows at most %d.", g, nl, MAX_LEVELS))
  }
  p
}

# Build the recipe for one interaction term.
build_interaction <- function(data, term, in_model, taken, generated = character()) {
  pp <- interaction_parts(term, names(data))
  parts <- pp$var
  is_cat <- vapply(seq_along(parts), function(i) part_is_categorical(data, parts[i], pp$forced_cat[i]), logical(1))
  nums <- parts[!is_cat]
  g <- if (any(is_cat)) parts[is_cat] else NULL
  safe <- function(s) gsub("[^A-Za-z0-9_.]", "_", s)
  if (is.null(g)) {
    columns <- paste(safe(parts), collapse = "_x_")
    labels <- paste(parts, collapse = " × ")
    levels <- NULL
    reference <- NULL
  } else {
    gv <- data[[g]]
    levels <- if (is.factor(gv)) levels(droplevels(gv)) else sort(unique(as.character(stats::na.omit(gv))))
    main <- norm_term(paste(nums, collapse = ":"))
    reference <- if (main %in% vapply(in_model, norm_term, character(1))) levels[1] else NULL
    kept <- setdiff(levels, reference)
    columns <- vapply(kept, function(l) {
      paste(vapply(parts, function(p) if (p == g) paste0(safe(g), "_", safe(l)) else safe(p), character(1)), collapse = "_x_")
    }, character(1), USE.NAMES = FALSE)
    labels <- vapply(kept, function(l) {
      paste(vapply(parts, function(p) if (p == g) paste0(g, " = ", l) else p, character(1)), collapse = " × ")
    }, character(1), USE.NAMES = FALSE)
    levels <- kept
  }
  columns <- make.names(columns)
  # Signature of each column: the same interaction (any order of its parts) and
  # category reuses its column; any other existing column is never overwritten.
  sigs <- paste0(norm_term(paste(parts, collapse = ":")), "#", if (is.null(levels)) "" else levels)
  for (i in seq_along(columns)) {
    hit <- names(generated)[generated == sigs[i]]
    if (length(hit) && hit[1] %in% taken) { columns[i] <- hit[1]; next }
    base <- columns[i]
    k <- 1
    while (columns[i] %in% c(taken, columns[-i]) && !identical(unname(generated[columns[i]]), sigs[i])) {
      columns[i] <- paste0(base, "_", k)
      k <- k + 1
    }
  }
  list(term = term, nums = nums, cat = g, levels = levels, reference = reference,
       columns = columns, labels = labels, sigs = sigs)
}

interaction_values <- function(data, rec, j) {
  prod <- Reduce(`*`, lapply(rec$nums, function(v) as.numeric(data[[v]])))
  if (is.null(rec$cat)) return(prod)
  prod * as.numeric(as.character(data[[rec$cat]]) == rec$levels[j])
}

#' Turn interaction terms among the variables of interest into columns. Returns
#' list(data, spec): the data with the new columns, the spec with x replaced by
#' them (spec$x_terms keeps what was typed, spec$interactions the recipes).
prepare_spec <- function(data, spec) {
  if (isTRUE(spec$prepared)) {
    for (rec in spec$interactions) for (j in seq_along(rec$columns)) {
      if (!rec$columns[j] %in% names(data)) data[[rec$columns[j]]] <- interaction_values(data, rec, j)
    }
    return(list(data = data, spec = spec))
  }
  cols <- names(data)
  generated <- attr(data, "fevar_generated") %||% character()
  in_model <- c(spec$x, spec$controls)
  recipes <- list()
  new_x <- character()
  for (term in spec$x) {
    if (!is_interaction(term, cols)) { new_x <- c(new_x, term); next }
    pr <- interaction_problems(term, data)
    if (length(pr)) stop(paste(pr, collapse = "\n"), call. = FALSE)
    rec <- build_interaction(data, term, in_model, taken = c(cols, unlist(lapply(recipes, `[[`, "columns"))),
                             generated = generated)
    recipes[[length(recipes) + 1]] <- rec
    new_x <- c(new_x, rec$columns)
  }
  spec$x_terms <- spec$x
  spec$prepared <- TRUE
  spec$interactions <- recipes
  if (!length(recipes)) return(list(data = data, spec = spec))
  labs <- attr(data, "var_labels")
  for (rec in recipes) for (j in seq_along(rec$columns)) data[[rec$columns[j]]] <- interaction_values(data, rec, j)
  new_labs <- stats::setNames(unlist(lapply(recipes, `[[`, "labels")), unlist(lapply(recipes, `[[`, "columns")))
  labs[names(new_labs)] <- new_labs
  attr(data, "var_labels") <- labs
  new_sigs <- stats::setNames(unlist(lapply(recipes, `[[`, "sigs")), unlist(lapply(recipes, `[[`, "columns")))
  generated[names(new_sigs)] <- new_sigs
  attr(data, "fevar_generated") <- generated
  spec$x <- unique(new_x)
  list(data = data, spec = spec)
}

#' Readable names for the variables of interest of a (prepared) spec.
x_labels <- function(spec) {
  lab <- stats::setNames(spec$x, spec$x)
  for (rec in spec$interactions) lab[rec$columns] <- rec$labels
  k <- intersect(names(lab), names(spec$labels))   # fevar(): coefficient names
  lab[k] <- spec$labels[k]
  lab
}

# Choices for a select input: value = column, shown = label.
x_choices <- function(spec) {
  lab <- x_labels(spec)
  stats::setNames(names(lab), ifelse(names(lab) == lab, lab, paste0(lab, "  [", names(lab), "]")))
}
