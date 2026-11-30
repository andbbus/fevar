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

#' Folders fevar must never read or write
#'
#' [read_data()] and [latex_drops()] refuse paths inside these folders, checked as text
#' before any file is touched. The package names none: each machine sets its own,
#' combined from the file `blocked_paths` in `tools::R_user_dir("fevar", "config")`
#' (one path per line, `#` for comments), the option `fevar.blocked_paths`, and the
#' environment variable `FEVAR_BLOCKED_PATHS` (paths separated by `:`). Any of them can
#' add a path, none can remove one, and a config file that cannot be read stops with
#' an error.
#'
#' @param path A file or folder path.
#' @param roots The blocked folders. Default: `blocked_paths()`.
#' @return `blocked_paths()`: the blocked folders, as absolute paths.
#'   `refuse_blocked_path()`: the path resolved, invisibly; an error if it is blocked.
#' @examples
#' op <- options(fevar.blocked_paths = "/data/confidential")
#' blocked_paths()
#' try(refuse_blocked_path("/data/confidential/survey.dta"))
#' options(op)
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

#' @rdname blocked_paths
refuse_blocked_path <- function(path, roots = blocked_paths()) {
  p <- clean_path(path)
  if (is_blocked(p, roots)) stop("Refusing to read from a blocked path (", p, ").", call. = FALSE)
  real <- normalizePath(p, mustWork = FALSE)
  if (is_blocked(real, roots)) stop("Refusing to read from a blocked path (", real, ").", call. = FALSE)
  invisible(real)
}

#' Read a dataset from a file
#'
#' Reads csv, tsv, txt, Stata `.dta`, SPSS `.sav` and `.por`, SAS `.sas7bdat`, Excel,
#' parquet and feather (with the arrow package), and `.rds` into a plain data frame
#' ready for [fe_fit()]. Labelled values and dates become numbers, text columns that
#' hold only numbers (csv, Excel) become numeric, `.` and `N/A` are missing, and
#' variable labels are kept in `attr(d, "var_labels")`. Paths in a blocked folder
#' ([blocked_paths()]) are refused.
#'
#' @param path File path.
#' @param ext File type, if the extension does not say it, e.g. `"csv"`.
#' @return A data frame.
#' @examples
#' path <- tempfile(fileext = ".csv")
#' write.csv(data.frame(id = 1:3, x = c("1.5", ".", "3")), path, row.names = FALSE)
#' read_data(path)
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
