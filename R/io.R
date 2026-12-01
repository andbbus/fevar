# Reading data -----------------------------------------------------------------

#' Read a dataset from a file
#'
#' Reads csv, tsv, txt, Stata `.dta`, SPSS `.sav` and `.por`, SAS `.sas7bdat`, Excel,
#' parquet and feather (with the arrow package), and `.rds` into a plain data frame
#' ready for [fe_fit()]. Labelled values and dates become numbers, text columns that
#' hold only numbers (csv, Excel) become numeric, `.` and `N/A` are missing, and
#' variable labels are kept in `attr(d, "var_labels")`.
#'
#' @param path File path.
#' @param ext File type, if the extension does not say it, e.g. `"csv"`.
#' @return A data frame.
#' @examples
#' path <- tempfile(fileext = ".csv")
#' write.csv(data.frame(id = 1:3, x = c("1.5", ".", "3")), path, row.names = FALSE)
#' read_data(path)
read_data <- function(path, ext = NULL) {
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
