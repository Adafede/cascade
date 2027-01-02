#' Centered running mean via prefix sums
#'
#' Computes the centered sliding-window arithmetic mean matching
#' `caTools::runmean(x, k, align = "center")`. Uses a single prefix-sum array
#' \eqn{C_i = \sum_{j=1}^{i} x_j}{C_i = sum_{j=1..i} x_j} for finite inputs
#' without conditional elementwise branching; non-finite entries are excluded
#' via a paired valid-count prefix sum.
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
  ok <- is.finite(x)
  if (all(ok)) {
    csum <- c(0, cumsum(x))
    return((csum[right + 1L] - csum[left]) / (right - left + 1L))
  }
  x_clean <- x
  x_clean[!ok] <- 0
  csum <- c(0, cumsum(x_clean))
  ccnt <- c(0L, cumsum(as.integer(ok)))
  win_sum <- csum[right + 1L] - csum[left]
  win_cnt <- ccnt[right + 1L] - ccnt[left]
  out <- rep(NA_real_, n)
  nz <- win_cnt > 0L
  out[nz] <- win_sum[nz] / win_cnt[nz]
  out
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

#' Check whether an integer is 5-smooth for direct mixed-radix FFT
#'
#' @param n Positive integer length.
#'
#' @return Logical(1); `TRUE` when all prime factors of `n` lie in `{2, 3, 5}`.
#' @keywords internal
#' @noRd
is_smooth_fft_length <- function(n) {
  stats::nextn(n, factors = c(2L, 3L, 5L)) == n
}

#' Fast Fourier transform low-pass filter (zero-phase Butterworth)
#'
#' Reflects `x` to length \eqn{N = 2n} to eliminate periodic boundary
#' discontinuities, weights frequency bin \eqn{f} by the squared magnitude of a
#' 4th-order Butterworth response
#' \deqn{H(f) = \frac{1}{1 + \left(f / c_N\right)^8}, \quad
#' c_N = \max(2,\, 2n\,\mathrm{components}),}{
#' H(f) = 1 / (1 + (f / max(2, 2 * n * components))^8),}
#' and returns the first `n` samples of the inverse DFT.
#'
#' For 5-smooth lengths \eqn{N}, [stats::fft()] runs directly. For lengths with
#' larger prime factors (which would trigger \eqn{O(N^2)} fallback in
#' base FFT), the exact length-\eqn{N} DFT and its inverse are evaluated in
#' \eqn{O(N \log N)} time via Bluestein's chirp-z convolution identity
#' \deqn{X_k = e^{-i\pi k^2 / N} \sum_{j=0}^{N-1}
#' \left(x_j e^{-i\pi j^2 / N}\right) e^{i\pi (k - j)^2 / N}}{
#' X_k = exp(-i*pi*k^2/N) * sum_j (x_j * exp(-i*pi*j^2/N)) *
#' exp(i*pi*(k-j)^2/N)}
#' embedded in a 5-smooth circular convolution of length
#' \eqn{M = \mathrm{nextn}(2N - 1, \{2, 3, 5\})}.
#'
#' @param x Numeric vector of signal intensities.
#' @param components Numeric(1) cutoff as a fraction of the padded length
#'   (default `0.01`); values `>= 0.5` return `x` unchanged.
#'
#' @return Numeric vector of FFT-filtered intensities of length `length(x)`.
#' @keywords internal
#' @noRd
filter_fft <- function(x, components = 0.01) {
  x <- as.numeric(x)
  if (!all(is.finite(x))) {
    x[!is.finite(x)] <- 0
  }
  n <- length(x)
  if (n <= 2L || components >= 0.5) {
    return(x)
  }
  x_pad <- c(x, rev(x))
  n_pad <- 2L * n
  cutoff <- max(2, n_pad * components)
  half_k <- seq.int(0L, n)
  bw_half <- 1 / (1 + (half_k / cutoff)^8)
  butterworth <- c(bw_half, bw_half[n:2L])

  if (is_smooth_fft_length(n_pad)) {
    spec <- stats::fft(x_pad)
    out <- Re(stats::fft(spec * butterworth, inverse = TRUE)) / n_pad
    return(out[seq_len(n)])
  }

  # Bluestein chirp-z exact length-N DFT and inverse in O(N log N)
  m_conv <- stats::nextn(2L * n_pad - 1L, factors = c(2L, 3L, 5L))
  idx0 <- as.numeric(seq.int(0L, n_pad - 1L))
  phase <- (-pi / n_pad) * ((idx0 * idx0) %% (2 * n_pad))
  chirp <- complex(real = cos(phase), imaginary = sin(phase))
  conj_chirp <- Conj(chirp)

  b_vec <- complex(length.out = m_conv)
  b_vec[seq_len(n_pad)] <- conj_chirp
  if (n_pad > 1L) {
    b_vec[(m_conv - n_pad + 2L):m_conv] <- conj_chirp[n_pad:2L]
  }
  b_fft <- stats::fft(b_vec)

  a_fwd <- complex(length.out = m_conv)
  a_fwd[seq_len(n_pad)] <- x_pad * chirp
  conv_fwd <- stats::fft(stats::fft(a_fwd) * b_fft, inverse = TRUE) / m_conv
  spec <- conv_fwd[seq_len(n_pad)] * chirp

  # IDFT(Z) = (1 / N) * Conj(DFT(Conj(Z))); real part suffices for real output
  z_filt <- spec * butterworth
  a_inv <- complex(length.out = m_conv)
  a_inv[seq_len(n_pad)] <- Conj(z_filt) * chirp
  conv_inv <- stats::fft(stats::fft(a_inv) * b_fft, inverse = TRUE) / m_conv
  out <- Re(conv_inv[seq_len(n_pad)] * chirp) / n_pad
  out[seq_len(n)]
}

#' Zero-phase symmetric centered running mean
#'
#' For odd `k`, the centered running mean is already symmetric. For even `k`,
#' averages the forward window `[i - k1, i + k2]` with its mirror
#' `[i - k2, i + k1]` over a single shared prefix-sum array without reversing
#' the input vector.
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
  n <- length(x)
  if (k <= 1L || n == 0L) {
    return(as.vector(x))
  }
  if (k %% 2L == 1L) {
    return(runmean_center(x, k))
  }
  x <- as.numeric(x)
  if (k > n) {
    k <- n
  }
  if (k == 2L) {
    k1 <- 1L
    k2 <- 0L
  } else {
    k2 <- k %/% 2L
    k1 <- k - k2 - 1L
  }
  idx <- seq_len(n)
  l_fwd <- pmax.int(1L, idx - k1)
  r_fwd <- pmin.int(n, idx + k2)
  l_rev <- pmax.int(1L, idx - k2)
  r_rev <- pmin.int(n, idx + k1)

  ok <- is.finite(x)
  if (all(ok)) {
    csum <- c(0, cumsum(x))
    m_fwd <- (csum[r_fwd + 1L] - csum[l_fwd]) / (r_fwd - l_fwd + 1L)
    m_rev <- (csum[r_rev + 1L] - csum[l_rev]) / (r_rev - l_rev + 1L)
    return(0.5 * (m_fwd + m_rev))
  }
  x_clean <- x
  x_clean[!ok] <- 0
  csum <- c(0, cumsum(x_clean))
  ccnt <- c(0L, cumsum(as.integer(ok)))
  s_fwd <- csum[r_fwd + 1L] - csum[l_fwd]
  c_fwd <- ccnt[r_fwd + 1L] - ccnt[l_fwd]
  s_rev <- csum[r_rev + 1L] - csum[l_rev]
  c_rev <- ccnt[r_rev + 1L] - ccnt[l_rev]
  out <- rep(NA_real_, n)
  nz <- c_fwd > 0L & c_rev > 0L
  out[nz] <- 0.5 * (s_fwd[nz] / c_fwd[nz] + s_rev[nz] / c_rev[nz])
  out
}

#' Signal sharpening via second and fourth derivatives
#'
#' Computes the smoothed derivative-enhancement operator on the interior grid
#' `3:(n - 2)`:
#' \deqn{y_{\mathrm{sharp}}(t) = y_1(t) - \frac{\sigma}{k_2} \tilde{y}''(t) +
#' \frac{\sigma}{k_4} \tilde{y}''''(t),}{
#' y_sharp(t) = y_1(t) - (sigma / k2) * y''_tilde(t) +
#' (sigma / k4) * y''''_tilde(t),}
#' where \eqn{y_1} is the symmetrically smoothed trace and \eqn{\tilde{y}''},
#' \eqn{\tilde{y}''''} are symmetrically smoothed finite differences with
#' respect to retention time in minutes (O'Haver, Resolution enhancement,
#' <https://terpconnect.umd.edu/~toh/spectrum/ResolutionEnhancement.html>).
#' For a uniform grid step \eqn{\Delta t}, the centered finite differences
#' satisfy \eqn{O(\Delta t^2)} truncation accuracy.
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
