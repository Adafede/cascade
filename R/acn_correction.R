#' Evaluate quadratic acetonitrile response polynomial
#'
#' Quarantined module: retained for internal caller compatibility only. The
#' default coefficients below are empirical constants of unverified provenance
#' whose denominator `2 * p_acn_1 + p_acn_2` is negative below ~71% ACN.
#'
#' @param acn_eluent Numeric vector of acetonitrile percentage in eluent.
#' @param q1 Quadratic coefficient.
#' @param q2 Linear coefficient.
#' @param q3 Intercept coefficient.
#'
#' @return Numeric vector of polynomial values.
#' @keywords internal
#' @noRd
p_acn_i <- function(acn_eluent, q1, q2, q3) {
  q1 * acn_eluent^2 + q2 * acn_eluent + q3
}

#' Validate and broadcast inputs for `predict_response()`
#'
#' @keywords internal
#' @noRd
validate_acn_inputs <- function(
  acn,
  peak_area,
  acn_bounds,
  allow_extrapolation
) {
  if (!is.numeric(acn) || !is.numeric(peak_area)) {
    stop("`acn` and `peak_area` must be numeric.", call. = FALSE)
  }
  if (
    !is.numeric(acn_bounds) ||
      length(acn_bounds) != 2L ||
      !all(is.finite(acn_bounds)) ||
      acn_bounds[1L] > acn_bounds[2L]
  ) {
    stop(
      "`acn_bounds` must be a finite numeric vector c(min, max) ",
      "with min <= max.",
      call. = FALSE
    )
  }
  if (
    !is.logical(allow_extrapolation) ||
      length(allow_extrapolation) != 1L ||
      is.na(allow_extrapolation)
  ) {
    stop(
      "`allow_extrapolation` must be a single non-missing logical value.",
      call. = FALSE
    )
  }
  n_pa <- length(peak_area)
  if (n_pa == 0L) {
    return(list(acn = numeric(0L), peak_area = numeric(0L), empty = TRUE))
  }
  n_acn <- length(acn)
  if (n_acn == 0L) {
    stop(
      "`acn` must not be empty when `peak_area` is non-empty.",
      call. = FALSE
    )
  }
  n_out <- max(n_acn, n_pa)
  if (n_acn != 1L && n_pa != 1L && n_acn != n_pa) {
    stop("`acn` and `peak_area` must have compatible lengths.", call. = FALSE)
  }
  if (n_acn == 1L && n_out > 1L) {
    acn <- rep_len(acn, n_out)
  }
  if (n_pa == 1L && n_out > 1L) {
    peak_area <- rep_len(peak_area, n_out)
  }
  list(acn = acn, peak_area = peak_area, empty = FALSE)
}

#' Evaluate log-space ACN calibration response with singularity checks
#'
#' @keywords internal
#' @noRd
eval_acn_response <- function(
  acn,
  peak_area,
  p1q1,
  p1q2,
  p1q3,
  p2q1,
  p2q2,
  p2q3,
  p3q1,
  p3q2,
  p3q3,
  acn_bounds,
  allow_extrapolation
) {
  p_acn_1 <- p_acn_i(acn_eluent = acn, q1 = p1q1, q2 = p1q2, q3 = p1q3)
  p_acn_2 <- p_acn_i(acn_eluent = acn, q1 = p2q1, q2 = p2q2, q3 = p2q3)
  p_acn_3 <- p_acn_i(acn_eluent = acn, q1 = p3q1, q2 = p3q2, q3 = p3q3)
  denom <- 2 * p_acn_1 + p_acn_2

  na_pa <- is.na(peak_area) & !is.nan(peak_area)
  nonfinite_pa <- is.infinite(peak_area) | is.nan(peak_area)
  pos_area <- is.finite(peak_area) & peak_area > 0
  out_of_domain <- pos_area &
    (!is.finite(acn) | acn < acn_bounds[1L] | acn > acn_bounds[2L])
  if (!allow_extrapolation && any(out_of_domain)) {
    warning(
      sprintf(
        paste0(
          "ACN percentage outside calibrated domain [%.4g, %.4g]; ",
          "returning NA for affected entries."
        ),
        acn_bounds[1L],
        acn_bounds[2L]
      ),
      call. = FALSE
    )
  }

  out <- rep(0, length(peak_area))
  eval_domain <- pos_area & (allow_extrapolation | !out_of_domain)
  # The inverse model exp((log(peak_area) - p3) / denom) is increasing in
  # peak_area only when denom > 0; a near-zero or negative denominator gives
  # a singular or reversed (larger peak -> smaller response) correction.
  singular <- eval_domain & (!is.finite(denom) | denom < 1e-3)
  eval_ok <- eval_domain & !singular
  if (any(eval_ok)) {
    log_resp <- (log(peak_area[eval_ok]) - p_acn_3[eval_ok]) / denom[eval_ok]
    bad_log <- !is.finite(log_resp) | abs(log_resp) > 700
    vals <- rep(NA_real_, length(log_resp))
    if (!all(bad_log)) {
      vals[!bad_log] <- exp(log_resp[!bad_log])
    }
    bad_vals <- bad_log | !is.finite(vals)
    if (any(bad_vals)) {
      singular[which(eval_ok)[bad_vals]] <- TRUE
      vals[bad_vals] <- NA_real_
    }
    out[eval_ok] <- vals
  }

  if (any(na_pa)) {
    out[na_pa] <- NA_real_
  }
  if (!allow_extrapolation && any(out_of_domain)) {
    out[out_of_domain] <- NA_real_
  }
  invalid <- nonfinite_pa | singular
  if (any(invalid)) {
    warning(
      "ACN response model is singular, not increasing in peak area ",
      "(2 * p1 + p2 <= 0), or out of numerical range; returning NA for ",
      "affected entries.",
      call. = FALSE
    )
    out[invalid] <- NA_real_
  }
  out
}

#' Predict acetonitrile-corrected CAD response from peak area
#'
#' Applies the inverse quadratic calibration model to correct Charged Aerosol
#' Detector (CAD) peak areas for the mobile-phase acetonitrile percentage at
#' elution. The default quadratic coefficients (`p1q1..p3q3`) are empirical
#' constants of unverified provenance retained from legacy CASCADE scripts;
#' supply instrument-calibrated coefficients whenever available. The inverse
#' model `exp((log(peak_area) - p_acn_3) / (2 * p_acn_1 + p_acn_2))` is
#' increasing in `peak_area` only where the denominator is positive. With the
#' default coefficients the denominator is negative for every `acn` below its
#' root (about 71%), not only near it, so the correction would make larger
#' peaks smaller there. Entries with a denominator below `1e-3` (singular or
#' reversed), overflowing results, and out-of-domain inputs emit a warning and
#' return `NA_real_` rather than a reversed value, `NaN` or `Inf`. With the
#' default coefficients, no value is returned below about 71% ACN.
#'
#' @param acn Numeric vector of acetonitrile percentages (default `100`).
#' @param peak_area Numeric vector of raw peak areas.
#' @param p1q1,p1q2,p1q3 Quadratic coefficients for parameter 1.
#' @param p2q1,p2q2,p2q3 Quadratic coefficients for parameter 2.
#' @param p3q1,p3q2,p3q3 Quadratic coefficients for parameter 3.
#' @param acn_bounds Numeric(2) calibrated acetonitrile percentage domain
#'   `c(min, max)` (default `c(0, 100)`).
#' @param allow_extrapolation Logical(1); if `FALSE` (default), entries with
#'   positive `peak_area` and `acn` outside `acn_bounds` warn and return
#'   `NA_real_`.
#'
#' @return Numeric vector of corrected responses (concentrations).
#' @keywords internal
#' @noRd
predict_response <- function(
  acn = 100,
  peak_area,
  p1q1 = 0.00001,
  p1q2 = -0.0006,
  p1q3 = -0.0778,
  p2q1 = 0.00002,
  p2q2 = -0.00022,
  p2q3 = 0.05499,
  p3q1 = -0.00017,
  p3q2 = 0.0209,
  p3q3 = 1.4041,
  acn_bounds = c(0, 100),
  allow_extrapolation = FALSE
) {
  inputs <- validate_acn_inputs(
    acn = acn,
    peak_area = peak_area,
    acn_bounds = acn_bounds,
    allow_extrapolation = allow_extrapolation
  )
  if (inputs$empty) {
    return(numeric(0L))
  }
  eval_acn_response(
    acn = inputs$acn,
    peak_area = inputs$peak_area,
    p1q1 = p1q1,
    p1q2 = p1q2,
    p1q3 = p1q3,
    p2q1 = p2q1,
    p2q2 = p2q2,
    p2q3 = p2q3,
    p3q1 = p3q1,
    p3q2 = p3q2,
    p3q3 = p3q3,
    acn_bounds = acn_bounds,
    allow_extrapolation = allow_extrapolation
  )
}

#' Apply gradient acetonitrile correction to CAD peak areas
#'
#' @param dt `data.table` with `peak_rt_apex` and `peak_area`.
#' @param acn_time Gradient time in minutes to ramp from `acn_start` to
#'   `acn_end`.
#' @param dvol Dwell time offset in minutes.
#' @param acn_start Initial mobile-phase acetonitrile percentage (default `5`).
#' @param acn_end Final mobile-phase acetonitrile percentage (default `100`).
#' @param acn_hold Initial isocratic hold time in minutes (default `0.5`).
#'
#' @return Modified copy of `data.table` `dt`.
#' @keywords internal
#' @noRd
apply_acn_correction <- function(
  dt,
  acn_time = 30.5,
  dvol = 0.5,
  acn_start = 5,
  acn_end = 100,
  acn_hold = 0.5
) {
  validate_scalar_numeric(acn_time, "acn_time", min = 0, strict_min = TRUE)
  validate_scalar_numeric(dvol, "dvol", min = 0)
  validate_scalar_numeric(acn_start, "acn_start", min = 0, max = 100)
  validate_scalar_numeric(acn_end, "acn_end", min = 0, max = 100)
  if (acn_start > acn_end) {
    stop("`acn_start` must be <= `acn_end`.", call. = FALSE)
  }
  validate_scalar_numeric(acn_hold, "acn_hold", min = 0)
  out <- data.table::copy(data.table::as.data.table(dt))
  if (nrow(out) == 0L) {
    return(out)
  }
  out[,
    acn := acn_start +
      (acn_end - acn_start) *
        pmin(acn_time, pmax(0.01, peak_rt_apex - dvol - acn_hold)) /
        acn_time
  ]
  out[, peak_area := predict_response(acn = acn, peak_area = peak_area)]
  out[, `:=`(integral = peak_area, acn = NULL)]
  out
}
