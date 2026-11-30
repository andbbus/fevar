# Groups ------------------------------------------------------------------------------
#
# Every function that takes `group` (weight_by_group(), influence_table(),
# drop_influential()) reads it here, so a group means the same thing everywhere.
# Nothing assumes what the groups are (villages, firms, products, countries...).
#
#   NULL                          each observation;
#   "product"                     a column of the data (also one not in the model);
#   c("exporter", "year")         several columns: one group per combination;
#   "exporter^year", "id[t]"      a fixest FE term (for id[t] the groups are the ids);
#   ~exporter, ~exporter^year     the same, as a one-sided formula;
#   a vector, or a data.frame     values, one per row of the data or one per
#                                 observation of the estimation sample.
#
# Rows whose group value is missing (in any of its columns) form one extra group,
# "(missing)", placed last: it keeps its share of the weight, so weights still sum
# to one, but it is not a group of anything, so it is never refit or dropped
# unless missing_as_group = TRUE.

MISSING_GROUP <- "(missing)"

# Resolve `group` on the fit's estimation sample.
#   key       group of each observation, 1..G (the missing group, if any, is G);
#   labels    raw label of each group: its value, or values joined by " x ";
#   display   readable label: "product P3", "exporter E1, year 2016", "row 12";
#   cand      groups that may be refit or dropped (not the missing group, by default);
#   term      short description of the grouping: "observation", "exporter^year", "group";
#   name      c(singular, plural) used in messages, tables and plots;
#   title     the grouping, for a plot title: "exporter x year";
#   n_missing rows in the missing group.
resolve_group <- function(fit, group = NULL, name = NULL, id = NULL, missing_as_group = FALSE) {
  n <- nrow(fit$data)
  if (is.null(group)) return(resolve_observations(fit, id, name))
  if (!is.null(id)) stop("id = labels single observations; with group = the groups label themselves.", call. = FALSE)
  g <- group_values(fit, group, "group")
  miss <- Reduce(`|`, lapply(g$values, is.na))
  lab <- join_values(g$values)
  u <- unique(lab[!miss])
  has_miss <- any(miss)
  labels <- c(u, if (has_miss) MISSING_GROUP)
  key <- match(lab, u)
  key[miss] <- length(labels)
  nm <- group_name(name, if (!is.null(g$vars)) paste(paste(g$vars, collapse = " \u00d7 "), c("group", "groups"))
                         else c("group", "groups"))
  display <- if (!is.null(name)) paste(nm[1], u)
             else if (!is.null(g$vars)) column_display(g$vars, u)
             else paste(nm[1], u)
  list(key = key, labels = labels, display = c(display, if (has_miss) MISSING_GROUP), G = length(labels),
       cand = c(rep(TRUE, length(u)), if (has_miss) isTRUE(missing_as_group)),
       term = g$term, name = nm, title = if (!is.null(name)) nm[1] else g$title, vars = g$vars,
       n_missing = sum(miss))
}

# Each observation its own group, labelled by its data row or by `id`.
resolve_observations <- function(fit, id, name) {
  n <- nrow(fit$data)
  nm <- group_name(name, c("observation", "observations"))
  if (is.null(id)) {
    labels <- paste("row", fit$rows)
    display <- labels
    vars <- NULL
  } else {
    g <- group_values(fit, id, "id")
    labels <- join_values(g$values, missing = MISSING_GROUP)
    display <- if (!is.null(g$vars)) column_display(g$vars, labels) else labels
    # An id that does not identify observations gets the row number added.
    dup <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
    labels[dup] <- paste0(labels[dup], " (row ", fit$rows[dup], ")")
    display[dup] <- paste0(display[dup], " (row ", fit$rows[dup], ")")
    vars <- g$vars
  }
  list(key = seq_len(n), labels = labels, display = display, G = n, cand = rep(TRUE, n),
       term = "observation", name = nm, title = nm[1], vars = vars, n_missing = 0L, id = !is.null(id))
}

# The values of a group (or id) argument on the estimation sample: a list of
# vectors of length nrow(fit$data), the columns they came from (NULL for values
# passed directly), a short description and a title.
group_values <- function(fit, group, arg) {
  n <- nrow(fit$data)
  n_data <- if (is.data.frame(fit$source)) nrow(fit$source) else n
  cols <- unique(c(names(fit$source), names(fit$data)))
  from_columns <- function(vars) {
    bad <- setdiff(vars, cols)
    if (length(bad)) unknown_group_column(fit, bad, arg)
    list(values = lapply(vars, function(v) fit_column(fit, v)), vars = vars,
         term = paste(vars, collapse = "^"), title = paste(vars, collapse = " \u00d7 "))
  }
  on_sample <- function(v, what) {
    if (length(v) == n_data && length(v) != n) return(v[fit$rows])
    if (length(v) == n) return(v)
    stop(sprintf(paste0("%s has %s values; it needs one per row of the data (%s) or one per observation ",
                        "of the estimation sample (%s, in the order of obs(model))."),
                 what, fmt_int(length(v)), fmt_int(n_data), fmt_int(n)), call. = FALSE)
  }

  if (inherits(group, "formula")) {
    if (length(group) != 2) stop(arg, " must be a one-sided formula, e.g. ~exporter^year.", call. = FALSE)
    return(from_columns(term_columns(deparse1(group[[2]]), arg)))
  }
  if (is.data.frame(group)) {
    if (!ncol(group)) stop(arg, " has no columns.", call. = FALSE)
    vals <- lapply(group, function(v) on_sample(v, arg))
    return(list(values = vals, vars = names(group), term = paste(names(group), collapse = "^"),
                title = paste(names(group), collapse = " \u00d7 ")))
  }
  if (is.character(group) && length(group) == 1 && !is.na(group)) {
    if (group %in% cols) return(from_columns(group))
    return(from_columns(term_columns(group, arg)))
  }
  if (is.character(group) && length(group) > 1 && !anyNA(group) && all(gsub("`", "", group) %in% cols)) {
    return(from_columns(unique(gsub("`", "", group))))
  }
  if (is.atomic(group) || is.factor(group)) {
    if (length(group) %in% c(n, n_data) && (n > 1 || length(group) == 1)) {
      return(list(values = list(on_sample(group, arg)), vars = NULL, term = "group", title = "group"))
    }
    if (is.character(group)) unknown_group_column(fit, setdiff(gsub("`", "", group), cols), arg)
    on_sample(group, arg)
  }
  stop(arg, " must be column name(s), a FE term such as \"a^b\", a one-sided formula, or a vector of values.",
       call. = FALSE)
}

# Columns of a grouping term: "a", "a^b", "`my var`^b", "id[t]" (the ids). Anything
# else, such as "a + b", is refused: in fixest's cluster = ~a + b that means two
# separate groupings, not one.
term_columns <- function(term, arg) {
  g <- sub("\\[.*\\]\\s*$", "", trimws(term))
  e <- tryCatch(str2lang(g), error = function(e) NULL)
  ok <- function(e) is.name(e) || (is.call(e) && identical(e[[1]], as.name("^")) && length(e) == 3 &&
                                     ok(e[[2]]) && ok(e[[3]]))
  if (is.null(e) || !ok(e)) {
    stop(sprintf(paste0("%s = \"%s\" is not a grouping. Use a column, several columns c(\"a\", \"b\") or \"a^b\" ",
                        "for their combinations, or a vector of values. (In fixest, a + b means two separate ",
                        "groupings: pass them one at a time.)"), arg, term), call. = FALSE)
  }
  unique(all.vars(e))
}

unknown_group_column <- function(fit, bad, arg) {
  sug <- group_suggestions(fit)
  stop(sprintf("Unknown column%s for %s: %s.%s", if (length(bad) > 1) "s" else "", arg,
               paste(utils::head(bad, 5), collapse = ", "),
               if (length(sug)) paste0(" Groupings from this model: ", paste0("\"", sug, "\"", collapse = ", "), ".") else ""),
       call. = FALSE)
}

# The groupings that come with the model: its FE terms and its cluster variables.
group_suggestions <- function(fit) {
  sp <- fit$spec
  vc <- sp[["vcov"]]
  cl <- c(sp$cluster, if (inherits(vc, "formula")) all.vars(vc[[length(vc)]]))
  unique(c(sp$fe, cl))
}

# One label per row: the value, or the values joined by " x " (NA stays NA unless
# `missing` gives a label for it).
join_values <- function(values, missing = NULL) {
  ch <- lapply(values, as.character)
  lab <- if (length(ch) == 1) ch[[1]] else do.call(paste, c(ch, sep = " \u00d7 "))
  if (!is.null(missing)) lab[Reduce(`|`, lapply(values, is.na))] <- missing
  lab
}

# "product" + "P3" -> "product P3"; c("exporter", "year") + "E1 x 2016" -> "exporter E1, year 2016".
column_display <- function(vars, labels) {
  if (length(vars) == 1) return(paste(vars, labels))
  vapply(strsplit(labels, " \u00d7 ", fixed = TRUE), function(v) {
    if (length(v) != length(vars)) return(paste(paste(vars, collapse = " \u00d7 "), paste(v, collapse = " \u00d7 ")))
    paste(vars, v, collapse = ", ")
  }, "")
}

# name = "firm" (the same word for one and several) or c("firm", "firms").
group_name <- function(name, default) {
  if (is.null(name)) return(default)
  if (!is.character(name) || !length(name) %in% 1:2 || anyNA(name) || !all(nzchar(name)))
    stop("name must be one word for the groups, e.g. \"firm\", or c(singular, plural), e.g. c(\"firm\", \"firms\").",
         call. = FALSE)
  rep_len(name, 2)
}

# Names of a drop_influential() result (also for results made before `name` existed).
drops_name <- function(dr) {
  dr$name %||% (if (dr$group == "observation") c("observation", "observations")
                else paste(paste(term_group_vars(dr$group), collapse = " \u00d7 "), c("group", "groups")))
}
