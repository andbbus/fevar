# Reading data -----------------------------------------------------------------

# Blocked paths ----------------------------------------------------------------
#
# Folders fevar must never read, list or write (a confidential data share, say).
# The package names none: they are set on each machine, outside the code, in
#   - the file "blocked_paths" in tools::R_user_dir("fevar", "config")
#     (on Linux ~/.config/R/fevar/blocked_paths), one path per line, # for comments;
#   - the option fevar.blocked_paths (a character vector);
#   - the environment variable FEVAR_BLOCKED_PATHS (paths separated by ":").
# All three are combined: any of them can add a path, none can remove one. A path
# must be absolute or start with ~. A file that exists but cannot be read, or holds
# a relative path, is an error: the guard fails closed. Paths are checked as
# strings first, so a blocked path is refused without touching the filesystem;
# only paths already outside are resolved (symlinks).

#' The folders fevar refuses to read, list or write on this machine (see the
#' README, "Blocked paths").
blocked_paths <- function() {
  file <- file.path(tools::R_user_dir("fevar", "config"), "blocked_paths")
  from_file <- character()
  if (file.exists(file)) {
    fail <- function(e) stop("Cannot read fevar's blocked-paths file ", file, ": ", conditionMessage(e), call. = FALSE)
    from_file <- tryCatch(readLines(file, warn = FALSE), warning = fail, error = fail)
  }
  env <- Sys.getenv("FEVAR_BLOCKED_PATHS")
  p <- trimws(c(from_file, as.character(getOption("fevar.blocked_paths")),
                if (nzchar(env)) strsplit(env, ":", fixed = TRUE)[[1]]))
  p <- p[nzchar(p) & !startsWith(p, "#")]
  bad <- p[!startsWith(p, "/") & !startsWith(p, "~")]
  if (length(bad)) {
    stop("Blocked paths must be absolute or start with ~: ", paste(bad, collapse = ", "),
         " (check ", file, ", the option fevar.blocked_paths and FEVAR_BLOCKED_PATHS).", call. = FALSE)
  }
  unique(vapply(p, clean_path, "", USE.NAMES = FALSE))
}

# Absolute, "." / ".." / "//" resolved, no trailing slash - by string only.
clean_path <- function(p) {
  p <- path.expand(p)
  if (!startsWith(p, "/")) p <- paste0(getwd(), "/", p)
  parts <- strsplit(p, "/", fixed = TRUE)[[1]]
  out <- character()
  for (x in parts) {
    if (x == "" || x == ".") next
    if (x == "..") out <- utils::head(out, -1) else out <- c(out, x)
  }
  paste0("/", paste(out, collapse = "/"))
}

# Is the (clean) path `p` one of the blocked folders or inside one? Pass `roots`
# when checking many paths, to read the list once.
is_blocked <- function(p, roots = blocked_paths()) {
  any(vapply(roots, function(b) identical(p, b) || startsWith(p, paste0(b, "/")), logical(1)))
}

#' Stop if `path` is in a blocked folder (see blocked_paths()); otherwise return
#' it resolved (symlinks followed), invisibly.
refuse_blocked_path <- function(path, roots = blocked_paths()) {
  p <- clean_path(path)
  if (is_blocked(p, roots)) stop("Refusing to read from a blocked path (", p, ").", call. = FALSE)
  real <- normalizePath(p, mustWork = FALSE)
  if (is_blocked(real, roots)) stop("Refusing to read from a blocked path (", real, ").", call. = FALSE)
  invisible(real)
}

#' Read a dataset from disk. Supported: csv, tsv, txt, dta, sav, por, sas7bdat,
#' xlsx, xls, parquet, feather, rds.
read_data <- function(path, ext = NULL) {
  refuse_blocked_path(path)
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  ext <- tolower(ext %||% tools::file_ext(path))
  df <- switch(ext,
    # "." is how Stata writes a missing value in an exported csv.
    csv = , tsv = , txt = data.table::fread(path, data.table = FALSE, showProgress = FALSE,
                                            na.strings = c("NA", ".")),
    dta = haven::read_dta(path),
    sav = , por = haven::read_spss(path),
    sas7bdat = haven::read_sas(path),
    # Guess column types from all rows, not the first 1000 (a column empty at
    # the top would otherwise be read as all missing).
    xlsx = , xls = readxl::read_excel(path, guess_max = 1e6),
    parquet = { need_arrow(); arrow::read_parquet(path) },
    feather = , arrow = { need_arrow(); arrow::read_feather(path) },
    rds = readRDS(path),
    stop("Unsupported file type: .", ext, call. = FALSE)
  )
  if (ext %in% c("csv", "tsv", "txt", "xlsx", "xls")) df <- numbers_from_text(df)
  clean_data(df)
}

MISSING_CODES <- c("", ".", "NA", "N/A", "NaN", "na", "n/a", "-", "NULL", "null")

# Text columns whose every non-missing entry is a number become numeric, so they
# can be used as x. Missing codes such as "." or "N/A" become NA.
numbers_from_text <- function(df) {
  for (j in which(vapply(df, is.character, logical(1)))) {
    v <- trimws(df[[j]])
    miss <- is.na(v) | v %in% MISSING_CODES
    if (all(miss)) next
    # No decimal-comma guessing: "1,234" could be a thousands separator. fread
    # already reads ";"-separated files with decimal commas (dec = "auto").
    num <- suppressWarnings(as.numeric(v[!miss]))
    if (anyNA(num)) next
    out <- rep(NA_real_, length(v))
    out[!miss] <- num
    df[[j]] <- out
  }
  df
}

need_arrow <- function() {
  if (!requireNamespace("arrow", quietly = TRUE)) stop("Package 'arrow' is needed for this file type.", call. = FALSE)
}

# Plain data.frame; labelled numerics become plain numerics (a 0/1 treatment with
# value labels stays usable as x); variable labels are kept in attr "var_labels".
# Only columns that need a change are touched: the others are shared, not copied
# (this matters for wide files of several GB).
clean_data <- function(df) {
  if (!is.data.frame(df)) stop("The file does not contain a data frame.", call. = FALSE)
  nm <- names(df)
  labs <- vapply(df, function(col) {
    l <- attr(col, "label", exact = TRUE)
    if (is.null(l)) NA_character_ else as.character(l)[1]
  }, character(1))
  cols <- lapply(seq_along(nm), function(i) df[[i]])
  for (i in seq_along(cols)) {
    col <- cols[[i]]
    changed <- FALSE
    if (inherits(col, c("haven_labelled", "haven_labelled_spss"))) { col <- haven::zap_labels(col); changed <- TRUE }
    if (inherits(col, "integer64")) { col <- as.numeric(col); changed <- TRUE }
    if (inherits(col, c("Date", "POSIXt"))) { col <- as.numeric(col); changed <- TRUE }
    # Other numbers carrying a class (zoo yearmon/yearqtr, difftime, hms, units...):
    # fixest formats such columns to text on every fit, which takes tens of seconds
    # on a large file. A yearmon becomes year + (month - 1) / 12.
    if (!is.null(oldClass(col)) && !is.factor(col) && is.numeric(unclass(col))) {
      col <- as.numeric(unclass(col))
      changed <- TRUE
    }
    if (!is.null(attr(col, "label", exact = TRUE)) || !is.null(attr(col, "format.stata", exact = TRUE)) ||
        !is.null(attr(col, "format.spss", exact = TRUE))) {
      attr(col, "label") <- NULL
      attr(col, "format.stata") <- NULL
      attr(col, "format.spss") <- NULL
      changed <- TRUE
    }
    if (changed) cols[[i]] <- col
  }
  names(cols) <- nm
  out <- structure(cols, class = "data.frame", row.names = c(NA_integer_, -nrow(df)))
  names(labs) <- nm
  attr(out, "var_labels") <- labs
  out
}

# File types read_data() understands.
DATA_EXT <- c("csv", "tsv", "txt", "dta", "sav", "por", "sas7bdat", "xlsx", "xls", "parquet", "feather", "arrow", "rds")

#' Folders and readable data files in a folder on the machine running the app.
#' Blocked folders (blocked_paths()) are refused, and blocked entries hidden, by
#' string before any lookup.
list_dir <- function(dir, max_entries = 2000) {
  roots <- blocked_paths()
  d <- clean_path(dir)
  if (is_blocked(d, roots)) stop("This folder is blocked (see blocked_paths()) and is not browsable.", call. = FALSE)
  if (!dir.exists(d)) stop("Folder not found: ", d, call. = FALSE)
  names <- list.files(d, all.files = FALSE, no.. = TRUE)
  full <- if (d == "/") paste0("/", names) else paste0(d, "/", names)
  keep <- !vapply(full, is_blocked, logical(1), roots = roots)
  names <- names[keep]
  full <- full[keep]
  is_dir <- dir.exists(full)
  ext <- tolower(tools::file_ext(names))
  ok <- is_dir | ext %in% DATA_EXT
  out <- data.frame(name = names[ok], path = full[ok], is_dir = is_dir[ok], stringsAsFactors = FALSE)
  out$size <- ifelse(out$is_dir, NA_real_, file.size(out$path))
  out <- out[order(!out$is_dir, tolower(out$name)), ]
  utils::head(out, max_entries)
}

human_size <- function(b) {
  u <- c("B", "KB", "MB", "GB", "TB")
  vapply(b, function(x) {
    if (is.na(x)) return("")
    i <- max(1, min(5, floor(log(max(x, 1), 1024)) + 1))
    paste0(formatC(x / 1024^(i - 1), format = "f", digits = if (i == 1) 0 else 1), " ", u[i])
  }, character(1), USE.NAMES = FALSE)
}
