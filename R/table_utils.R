#' Default mzML chromatogram header mapping
#'
#' @keywords internal
#' @noRd
.default_headers <- function() {
  c(
    "bpi" = "BasePeak_0",
    "pda" = "PDA#1_TotalAbsorbance_0",
    "cad" = "UV#1_CAD_1_0"
  )
}

#' Default biological score thresholds of the taxonomic occurrence tiers
#'
#' Lower bounds matching the default TIMA weights (kingdom `0.2`, family
#' `0.6`, genus `0.8`, species `0.9`).
#'
#' @keywords internal
#' @noRd
.default_taxonomic_tiers <- function() {
  c(Kingdom = 0.2, Family = 0.6, Genus = 0.8, Species = 0.9)
}

#' Default local path to the LOTUS frozen metadata archive
#'
#' @keywords internal
#' @noRd
.default_lotus_path <- function() {
  "data/source/libraries/lotus.csv.gz"
}

#' Convert to a safe, unaliased data.table copy without double-cloning
#'
#' Calls [data.table::copy()] only when `x` is already a `data.table`; plain
#' `data.frame` or list inputs are freshly allocated by
#' [data.table::as.data.table()].
#'
#' @param x A `data.table`, `data.frame`, or list coercible to `data.table`.
#'
#' @return A newly owned `data.table`.
#' @keywords internal
#' @noRd
as_dt_copy <- function(x) {
  if (data.table::is.data.table(x)) {
    data.table::copy(x)
  } else {
    data.table::as.data.table(x)
  }
}

#' Coerce character or factor values to numeric without warnings
#'
#' Validates strings against a numeric grammar before calling [as.numeric()],
#' returning `NA_real_` for empty strings, `"NA"`, or non-numeric text without
#' emitting coercion warnings.
#'
#' @param x Vector to coerce.
#'
#' @return Numeric vector of length `length(x)`.
#' @keywords internal
#' @noRd
as_numeric_clean <- function(x) {
  if (length(x) == 0L) {
    return(numeric(0L))
  }
  if (is.numeric(x) || is.logical(x)) {
    return(as.numeric(x))
  }
  s <- as.character(x)
  out <- rep(NA_real_, length(s))
  num_pat <- paste0(
    "^[[:space:]]*[+-]?(?:(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)",
    "(?:[eE][+-]?[0-9]+)?|Inf)[[:space:]]*$"
  )
  valid <- !is.na(s) & grepl(num_pat, s, perl = TRUE)
  if (any(valid)) {
    out[valid] <- as.numeric(s[valid])
  }
  out
}

#' Validate a scalar numeric argument against bounds
#'
#' @param val Value to validate.
#' @param name Argument name for error messages.
#' @param min Lower bound (default `-Inf`).
#' @param max Upper bound (default `Inf`).
#' @param allow_inf Logical; whether `Inf` (when within bounds) is permitted.
#' @param strict_min Logical; require `val > min` instead of `val >= min`.
#'
#' @return Invisibly returns `val`.
#' @keywords internal
#' @noRd
validate_scalar_numeric <- function(
  val,
  name,
  min = -Inf,
  max = Inf,
  allow_inf = FALSE,
  strict_min = FALSE
) {
  if (!is.numeric(val) || length(val) != 1L || is.na(val)) {
    stop(
      "`",
      name,
      "` must be a single non-missing numeric value.",
      call. = FALSE
    )
  }
  if (!allow_inf && !is.finite(val)) {
    stop("`", name, "` must be finite.", call. = FALSE)
  }
  too_low <- if (strict_min) val <= min else val < min
  if (too_low) {
    op <- if (strict_min) ">" else ">="
    stop("`", name, "` must be ", op, " ", min, ".", call. = FALSE)
  }
  if (val > max) {
    stop("`", name, "` must be <= ", max, ".", call. = FALSE)
  }
  invisible(val)
}

#' Validate a retention-time window pair
#'
#' @param time_min,time_max Numeric(1) bounds (or `NULL` when
#'   `allow_null = TRUE`).
#' @param allow_null Logical(1); allow `NULL` bounds.
#'
#' @return Invisibly returns `TRUE`.
#' @keywords internal
#' @noRd
validate_time_window <- function(time_min, time_max, allow_null = FALSE) {
  if (!allow_null || !is.null(time_min)) {
    validate_scalar_numeric(time_min, "time_min")
  }
  if (!allow_null || !is.null(time_max)) {
    validate_scalar_numeric(time_max, "time_max", allow_inf = TRUE)
  }
  if (!is.null(time_min) && !is.null(time_max) && time_min > time_max) {
    stop("`time_min` must be <= `time_max`.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Validate signal processing parameters
#'
#' @param fourier_components,frequency,resample,time_min,time_max Signal
#'   resampling and window parameters.
#' @param intensity_floor,k2,k4,sigma,smoothing_width Derivative sharpening
#'   and floor parameters.
#'
#' @return Invisibly returns `TRUE`.
#' @keywords internal
#' @noRd
validate_signal_params <- function(
  fourier_components = 0.01,
  frequency = 1,
  resample = 1,
  time_min = 0,
  time_max = Inf,
  intensity_floor = 0.001,
  k2 = 250,
  k4 = 1250000,
  sigma = 0.05,
  smoothing_width = 8
) {
  validate_scalar_numeric(
    fourier_components,
    "fourier_components",
    min = 0,
    strict_min = TRUE,
    allow_inf = TRUE
  )
  validate_scalar_numeric(frequency, "frequency", min = 0, strict_min = TRUE)
  validate_scalar_numeric(resample, "resample", min = 0, strict_min = TRUE)
  validate_time_window(time_min, time_max, allow_null = TRUE)
  validate_scalar_numeric(intensity_floor, "intensity_floor", min = 0)
  validate_scalar_numeric(
    k2,
    "k2",
    min = 0,
    strict_min = TRUE,
    allow_inf = TRUE
  )
  validate_scalar_numeric(
    k4,
    "k4",
    min = 0,
    strict_min = TRUE,
    allow_inf = TRUE
  )
  validate_scalar_numeric(sigma, "sigma", min = 0)
  validate_scalar_numeric(smoothing_width, "smoothing_width", min = 1)
  invisible(TRUE)
}

#' Replace matching values with NA
#'
#' @param x A vector or factor.
#' @param y Value to replace with `NA`.
#'
#' @return Vector `x` with occurrences of `y` replaced by `NA`.
#' @keywords internal
#' @noRd
y_as_na <- function(x, y) {
  if (is.factor(x)) {
    x <- as.character(x)
  }
  x[as.character(x) == y] <- NA
  x
}

#' URL-encode unique SMILES strings once and map back
#'
#' @param x Character vector of SMILES strings.
#' @param empty Character(1) placeholder returned for missing/empty inputs.
#' @param reserved Logical(1) passed to [utils::URLencode()].
#'
#' @return Character vector of URL-encoded SMILES strings.
#' @keywords internal
#' @noRd
encode_smiles <- function(x, empty = NA_character_, reserved = TRUE) {
  x_chr <- as.character(x)
  out <- rep(empty, length(x_chr))
  valid <- !is.na(x_chr) & nzchar(x_chr) & x_chr != "NA"
  if (any(valid)) {
    uniq_s <- unique(x_chr[valid])
    enc_s <- vapply(
      uniq_s,
      utils::URLencode,
      character(1L),
      reserved = reserved,
      USE.NAMES = FALSE
    )
    out[valid] <- enc_s[match(x_chr[valid], uniq_s)]
  }
  out
}

#' Strip pipe-delimited alternative annotations in place
#'
#' @param dt A `data.table` to modify in place.
#'
#' @return Invisibly returns `dt`.
#' @keywords internal
#' @noRd
strip_pipe_alternatives <- function(dt) {
  for (col in names(dt)) {
    val <- dt[[col]]
    if (!is.character(val)) {
      val <- as.character(val)
    }
    pos <- regexpr("|", val, fixed = TRUE)
    hit <- which(pos > 0L)
    if (length(hit) > 0L) {
      val[hit] <- substr(val[hit], 1L, pos[hit] - 1L)
    }
    data.table::set(dt, j = col, value = val)
  }
  invisible(dt)
}

#' Prepare join keys and disambiguate colliding columns
#'
#' @param x,y `data.table` or `data.frame` objects to join.
#' @param by Character vector of join column names (named or unnamed), or `NULL`
#'   for natural join.
#' @param suffix Character(2) suffixes appended to colliding non-key columns.
#'
#' @return Named list of prepared join inputs and key metadata.
#' @keywords internal
#' @noRd
prepare_join_inputs <- function(
  x,
  y,
  by = NULL,
  suffix = c(".x", ".y")
) {
  x <- as_dt_copy(x)
  y <- as_dt_copy(y)
  if (is.null(by)) {
    by_x <- by_y <- intersect(names(x), names(y))
  } else if (!is.null(names(by))) {
    by_x <- ifelse(names(by) == "", unname(by), names(by))
    by_y <- unname(by)
  } else {
    by_x <- by_y <- unname(by)
  }
  x_names <- names(x)
  y_non <- setdiff(names(y), by_y)
  coll <- intersect(setdiff(x_names, by_x), y_non)
  if (length(coll) > 0L) {
    data.table::setnames(x, coll, paste0(coll, suffix[1L]))
    data.table::setnames(y, coll, paste0(coll, suffix[2L]))
  }
  y_non_after <- setdiff(names(y), by_y)
  key_coll <- intersect(y_non_after, by_x)
  if (length(key_coll) > 0L) {
    new_nms <- make.unique(c(
      names(x),
      setdiff(names(y), key_coll),
      paste0(key_coll, suffix[2L])
    ))
    renamed <- utils::tail(new_nms, length(key_coll))
    data.table::setnames(y, key_coll, renamed)
  }
  list(x = x, y = y, by_x = by_x, by_y = by_y)
}

#' Order-preserving left join on data.tables
#'
#' @param x,y `data.table` or `data.frame` objects to join.
#' @param by Character vector of join column names (named or unnamed), or `NULL`
#'   for natural join.
#' @param suffix Character(2) suffixes appended to colliding non-key columns.
#'
#' @return A `data.table` preserving `x`'s row order and left-to-right column
#'   order.
#' @keywords internal
#' @noRd
dt_left_join <- function(x, y, by = NULL, suffix = c(".x", ".y")) {
  ji <- prepare_join_inputs(x, y, by, suffix)
  data.table::setnames(ji$y, ji$by_y, ji$by_x)
  out <- ji$y[ji$x, on = ji$by_x, allow.cartesian = TRUE]
  data.table::setcolorder(out, c(names(ji$x), setdiff(names(ji$y), ji$by_x)))
  out
}

#' Order-preserving inner join on data.tables
#'
#' @param x,y `data.table` or `data.frame` objects to join.
#' @param by Character vector of join column names (named or unnamed), or `NULL`
#'   for natural join.
#' @param suffix Character(2) suffixes appended to colliding non-key columns.
#'
#' @return A `data.table` preserving `y` lookup order and left-to-right column
#'   order.
#' @keywords internal
#' @noRd
dt_inner_join <- function(x, y, by = NULL, suffix = c(".x", ".y")) {
  ji <- prepare_join_inputs(x, y, by, suffix)
  on_vec <- stats::setNames(ji$by_y, ji$by_x)
  ji$x[ji$y, on = on_vec, allow.cartesian = TRUE, nomatch = 0L]
}
