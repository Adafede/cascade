#' Centered running mean matching caTools::runmean(x, k, align = "center")
#'
#' @param x Numeric vector.
#' @param k Integer(1) window width.
#'
#' @return Numeric vector of centered running means of length `length(x)`.
#' @keywords internal
#' @noRd
runmean_center <- function(x, k) {
  x <- as.numeric(x)
  n <- length(x)
  k <- as.integer(k)
  if (k <= 1L || n == 0L) {
    return(x)
  }
  if (k > n) {
    k <- n
  }
  ok <- is.finite(x)
  csum <- c(0, cumsum(ifelse(ok, x, 0)))
  ccnt <- c(0L, cumsum(as.integer(ok)))
  idx <- seq_len(n)
  if (k == 2L) {
    left <- pmax.int(1L, idx - 1L)
    right <- idx
  } else {
    k2 <- k %/% 2L
    k1 <- k - k2 - 1L
    left <- pmax.int(1L, idx - k1)
    right <- pmin.int(n, idx + k2)
  }
  win_sum <- csum[right + 1L] - csum[left]
  win_cnt <- ccnt[right + 1L] - ccnt[left]
  ifelse(win_cnt > 0L, win_sum / win_cnt, NA_real_)
}

#' First derivative
#'
#' @param x Numeric vector of abscissa values.
#' @param y Numeric vector of ordinate values.
#'
#' @return Numeric vector of first finite differences `diff(y) / diff(x)`.
#' @keywords internal
#' @noRd
deriv <- function(x, y) {
  diff(y) / diff(x)
}

#' Midpoints of a numeric vector
#'
#' @param x Numeric vector.
#'
#' @return Numeric vector of midpoints between consecutive elements of `x`.
#' @keywords internal
#' @noRd
middle_pts <- function(x) {
  x[-1L] - diff(x) / 2
}

#' Second derivative
#'
#' @param x Numeric vector of abscissa values.
#' @param y Numeric vector of ordinate values.
#'
#' @return Numeric vector of second finite differences.
#' @keywords internal
#' @noRd
second_der <- function(x, y) {
  deriv(middle_pts(x), deriv(x, y))
}

#' Fast Fourier transform low-pass filter
#'
#' Pads `x` with its reflection (length `2n`), weights frequency bin `f` by
#' `1 / (1 + (f / (2 n components))^8)` (squared magnitude of a 4th-order
#' Butterworth response, zero phase), and returns the first `n` samples of
#' the inverse transform. Reflection padding removes the discontinuity at the
#' periodic boundary.
#'
#' @param x Numeric vector of signal intensities.
#' @param components Numeric(1) cutoff as a fraction of the padded length
#'   (default `0.01`); values `>= 0.5` return `x` unchanged.
#'
#' @return Numeric vector of FFT-filtered intensities.
#' @keywords internal
#' @noRd
filter_fft <- function(x, components = 0.01) {
  x <- as.numeric(x)
  x[!is.finite(x)] <- 0
  n <- length(x)
  if (n <= 2L || components >= 0.5) {
    return(x)
  }
  x_pad <- c(x, rev(x))
  n_pad <- length(x_pad)
  temp <- stats::fft(x_pad)
  cutoff <- max(2, n_pad * components)
  freq_idx <- pmin(seq_len(n_pad) - 1L, n_pad - seq_len(n_pad) + 1L)
  butterworth <- 1 / (1 + (freq_idx / cutoff)^8)
  out <- Re(stats::fft(temp * butterworth, inverse = TRUE)) / n_pad
  out[seq_len(n)]
}

#' Zero-phase symmetric centered running mean
#'
#' @param x Numeric vector.
#' @param k Integer(1) window width.
#'
#' @return Numeric vector of symmetrically smoothed values of length
#'   `length(x)`.
#' @keywords internal
#' @noRd
runmean_symmetric <- function(x, k) {
  k <- as.integer(k)
  if (k <= 1L || length(x) == 0L) {
    return(as.vector(x))
  }
  if (k %% 2L == 1L) {
    return(runmean_center(x, k))
  }
  0.5 * (runmean_center(x, k) + rev(runmean_center(rev(x), k)))
}

#' Signal sharpening via second and fourth derivatives
#'
#' Computes `y - (sigma / k2) y'' + (sigma / k4) y''''` on the interior grid
#' `3:(n - 2)`, where `y` is the running-mean smoothed trace and the
#' derivatives are smoothed finite differences with respect to `time`
#' (O'Haver, Resolution enhancement,
#' <https://terpconnect.umd.edu/~toh/spectrum/ResolutionEnhancement.html>).
#'
#' @param time Numeric vector of retention times.
#' @param intensity Numeric vector of signal intensities.
#' @param k2 Numeric(1) second-derivative scaling denominator (default `250`).
#' @param k4 Numeric(1) fourth-derivative scaling denominator (default
#'   `1250000`).
#' @param sigma Numeric(1) sharpening weight factor (default `0.05`).
#' @param Smoothing_width Integer(1) running-mean window width (default `8`).
#' @param Baseline_adjust Numeric(1) additive baseline offset (default `0`).
#'
#' @return Numeric vector of sharpened intensities on the interior grid
#'   `3:(length(time) - 2)`.
#' @keywords internal
#' @noRd
signal_sharpening <- function(
  time,
  intensity,
  k2 = 250,
  k4 = 1250000,
  sigma = 0.05,
  Smoothing_width = 8,
  Baseline_adjust = 0
) {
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
  validate_scalar_numeric(Smoothing_width, "Smoothing_width", min = 1)
  validate_scalar_numeric(Baseline_adjust, "Baseline_adjust")

  n <- length(intensity)
  if (length(time) != n) {
    stop("`time` and `intensity` must have the same length.", call. = FALSE)
  }
  if (n < 5L) {
    return(numeric(0L))
  }
  smooth_1 <- runmean_symmetric(intensity, k = Smoothing_width) +
    Baseline_adjust
  smooth_2 <- runmean_symmetric(smooth_1, k = Smoothing_width)
  deriv_2 <- second_der(x = time, y = smooth_2)
  smooth_3 <- runmean_symmetric(deriv_2, k = Smoothing_width)
  deriv_4 <- second_der(x = time[2:(n - 1L)], y = smooth_3)
  smooth_4 <- runmean_symmetric(deriv_4, k = Smoothing_width)

  sharpened <- smooth_1[3:(n - 2L)] -
    (sigma / k2 * smooth_3[2:(n - 3L)]) +
    (sigma / k4 * smooth_4)
  sharpened[is.na(sharpened)] <- 0
  sharpened
}

#' Estimate optimal retention time shift between two chromatograms via FFT
#' cross-correlation
#'
#' @param ref Reference chromatogram `data.frame` (`rtime`, `intensity`).
#' @param target Target chromatogram `data.frame` (`rtime`, `intensity`) to
#'   align to `ref`.
#' @param max_shift Numeric(1) maximum allowed absolute shift in minutes
#'   (default `0.5`).
#' @param grid_step Numeric(1) interpolation step in minutes (default `0.002`).
#'
#' @return Numeric(1) optimal retention time shift `delta` such that
#'   `target$rtime + delta` aligns with `ref$rtime`.
#' @keywords internal
#' @noRd
estimate_rt_shift <- function(
  ref,
  target,
  max_shift = 0.5,
  grid_step = 0.002
) {
  validate_scalar_numeric(max_shift, "max_shift", min = 0)
  validate_scalar_numeric(grid_step, "grid_step", min = 0, strict_min = TRUE)
  if (max_shift == 0) {
    return(0)
  }
  ok_ref <- is.finite(ref$rtime) & is.finite(ref$intensity)
  ok_tgt <- is.finite(target$rtime) & is.finite(target$intensity)
  if (sum(ok_ref) < 2L || sum(ok_tgt) < 2L) {
    return(0)
  }
  ref_rt <- ref$rtime[ok_ref]
  ref_int <- ref$intensity[ok_ref]
  tgt_rt <- target$rtime[ok_tgt]
  tgt_int <- target$intensity[ok_tgt]
  t_min <- max(min(ref_rt), min(tgt_rt))
  t_max <- min(max(ref_rt), max(tgt_rt))
  if (
    !is.finite(t_min) ||
      !is.finite(t_max) ||
      (t_max - t_min) < 3 * grid_step
  ) {
    return(0)
  }
  grid <- seq(t_min, t_max, by = grid_step)
  ng <- length(grid)
  y_ref <- stats::approx(ref_rt, ref_int, xout = grid, rule = 2, ties = mean)$y
  y_tgt <- stats::approx(tgt_rt, tgt_int, xout = grid, rule = 2, ties = mean)$y
  y_ref <- y_ref - mean(y_ref, na.rm = TRUE)
  y_tgt <- y_tgt - mean(y_tgt, na.rm = TRUE)
  if (stats::sd(y_ref) == 0 || stats::sd(y_tgt) == 0) {
    return(0)
  }
  n_pad <- stats::nextn(2L * ng)
  pad_len <- n_pad - ng
  f_ref <- stats::fft(c(y_ref, rep(0, pad_len)))
  f_tgt <- stats::fft(c(y_tgt, rep(0, pad_len)))
  xc <- Re(stats::fft(f_ref * Conj(f_tgt), inverse = TRUE)) / n_pad
  max_lag <- min(ng - 1L, max(1L, as.integer(round(max_shift / grid_step))))
  pos_lags <- seq.int(0L, max_lag)
  neg_lags <- seq.int(-max_lag, -1L)
  lags <- c(neg_lags, pos_lags)
  xc_vals <- c(xc[n_pad + neg_lags + 1L], xc[pos_lags + 1L])
  lags[which.max(xc_vals)] * grid_step
}

#' Improve chromatogram signal via FFT filtering, resampling, and sharpening
#'
#' @param df Data frame with `rtime` and `intensity` columns.
#' @param fourier_components Numeric(1) FFT filter cutoff fraction.
#' @param frequency Numeric(1) detector sampling frequency in Hz.
#' @param resample Numeric(1) resampling multiplier.
#' @param time_min,time_max Numeric(1) retention time window bounds, or `NULL`
#'   to use the chromatogram's `min(rtime)` / `max(rtime)`.
#' @param intensity_floor Numeric(1) positive shift floor for non-positive
#'   signals.
#' @param k2,k4,sigma,smoothing_width Signal sharpening parameters passed to
#'   `signal_sharpening()`.
#'
#' @return A `data.frame` with columns `rtime` and `intensity`.
#' @keywords internal
#' @noRd
improve_signal <- function(
  df,
  fourier_components = 0.01,
  frequency = 2,
  resample = 1,
  time_min = 0,
  time_max = Inf,
  intensity_floor = 0.001,
  k2 = 250,
  k4 = 1250000,
  sigma = 0.05,
  smoothing_width = 8
) {
  validate_signal_params(
    fourier_components = fourier_components,
    frequency = frequency,
    resample = resample,
    time_min = time_min,
    time_max = time_max,
    intensity_floor = intensity_floor,
    k2 = k2,
    k4 = k4,
    sigma = sigma,
    smoothing_width = smoothing_width
  )
  valid <- is.finite(df$rtime) & is.finite(df$intensity)
  if (sum(valid) < 2L) {
    return(data.frame(rtime = numeric(0L), intensity = numeric(0L)))
  }
  rtime_valid <- df$rtime[valid]
  int_valid <- df$intensity[valid]
  if (is.unsorted(rtime_valid)) {
    ord <- order(rtime_valid)
    rtime_valid <- rtime_valid[ord]
    int_valid <- int_valid[ord]
  }
  rt_lo <- min(rtime_valid)
  rt_hi <- max(rtime_valid)
  t_lower <- time_min %||% rt_lo
  t_upper <- if (is.null(time_max)) rt_hi else min(rt_hi, time_max)
  if (t_upper < t_lower) {
    return(data.frame(rtime = numeric(0L), intensity = numeric(0L)))
  }

  min_intensity <- min(int_valid)
  shift_amount <- if (min_intensity <= 0) {
    abs(min_intensity) + intensity_floor
  } else {
    0
  }

  intensity_fourier <- filter_fft(
    x = int_valid + shift_amount,
    components = fourier_components
  )

  f <- stats::approxfun(
    x = rtime_valid,
    y = intensity_fourier,
    rule = 2,
    ties = mean
  )

  time <- seq(
    from = t_lower,
    to = t_upper,
    by = 1 / (frequency * 60 * resample)
  )
  time <- time[time >= rt_lo & time <= rt_hi]
  n_t <- length(time)
  if (n_t < 5L) {
    return(data.frame(rtime = numeric(0L), intensity = numeric(0L)))
  }

  intensity <- f(time)

  intensity_sharpened <- signal_sharpening(
    time = time,
    intensity = intensity,
    k2 = k2,
    k4 = k4,
    sigma = sigma,
    Smoothing_width = smoothing_width
  )

  data.frame(
    rtime = time[3:(n_t - 2L)],
    intensity = intensity_sharpened
  )
}
