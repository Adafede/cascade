#' Locate 1D chromatographic peak apexes and valley bounds
#'
#' @param y Numeric intensity vector.
#' @param noise_threshold Numeric(1) minimum apex intensity.
#' @param smooth_type Smoothing kernel applied to first differences.
#' @param smooth_window Smoothing window width (fraction of `length(y)` if
#'   `< 1`, otherwise samples).
#' @param slope_thresh Minimum absolute second-difference magnitude at apex.
#' @param bounds Logical; compute valley bounds around each apex.
#'
#' @return A `data.frame` with `pos`, `lower`, `upper` (when `bounds = TRUE`),
#'   or integer vector of apex indices.
#' @keywords internal
#' @noRd
find_peaks_1d <- function(
  y,
  noise_threshold = 0.001,
  smooth_type = c("gaussian", "box", "savgol", "mva", "tmva", "none"),
  smooth_window = 0.001,
  slope_thresh = 0,
  bounds = TRUE
) {
  smooth_type <- match.arg(
    smooth_type,
    c("gaussian", "box", "savgol", "mva", "tmva", "none")
  )
  if (length(y) < 3L) {
    if (!bounds) {
      return(integer(0L))
    }
    return(data.frame(
      pos = integer(0L),
      lower = integer(0L),
      upper = integer(0L)
    ))
  }
  if (smooth_window < 1) {
    smooth_window <- max(length(y) * smooth_window, 1)
  }
  d <- switch(
    smooth_type,
    savgol = {
      sw <- as.integer(round(smooth_window))
      if ((sw %% 2L) == 0L) {
        sw <- sw + 1L
      }
      fc <- (sw - 1L) %/% 2L
      if (fc == 0L) {
        diff(y)
      } else {
        x_mat <- outer(-fc:fc, 0:4, FUN = "^")
        sv <- svd(x_mat)
        pos_d <- sv$d > max(dim(x_mat)) * .Machine$double.eps * sv$d[1L]
        y_mat <- sv$v[, pos_d, drop = FALSE] %*%
          ((1 / sv$d[pos_d]) * t(sv$u[, pos_d, drop = FALSE]))
        smoothed <- stats::convolve(diff(y), rev(y_mat[1L, ]), type = "o")
        smoothed[(fc + 1L):(length(smoothed) - fc)]
      }
    },
    mva = runmean_center(diff(y), k = smooth_window),
    gaussian = diff(
      stats::ksmooth(
        seq_along(y),
        y,
        kernel = "normal",
        bandwidth = smooth_window
      )$y
    ),
    box = diff(
      stats::ksmooth(
        seq_along(y),
        y,
        kernel = "box",
        bandwidth = smooth_window
      )$y
    ),
    tmva = runmean_center(
      runmean_center(diff(y), k = smooth_window),
      k = smooth_window
    ),
    none = diff(y)
  )

  nd <- length(d)
  sd <- sign(d)
  sharp <- which(sd[1:(nd - 1L)] > 0 & sd[2:nd] < 0)
  p_sharp <- sharp + 1L
  p_sharp_slope <- if (length(p_sharp) > 0L) {
    abs(d[sharp + 1L] - d[sharp]) > slope_thresh
  } else {
    logical(0L)
  }
  p_sharp <- p_sharp[p_sharp_slope]

  # Collapse flat-top plateaus (runs of zero first-difference bordered by
  # positive slope on the left and negative slope on the right) to a single
  # midpoint index instead of reporting both plateau edges.
  rl <- rle(sd)
  n_rl <- length(rl$values)
  p_plat <- integer(0L)
  if (n_rl >= 3L) {
    ends <- cumsum(rl$lengths)
    starts <- ends - rl$lengths + 1L
    mid_runs <- 2L:(n_rl - 1L)
    vals <- rl$values
    plat_pos <- which(
      vals[mid_runs] == 0L &
        vals[mid_runs - 1L] > 0L &
        vals[mid_runs + 1L] < 0L
    )
    if (length(plat_pos) > 0L) {
      plat_idx <- mid_runs[plat_pos]
      ps <- starts[plat_idx]
      pe <- ends[plat_idx]
      edge_slope <- pmax(abs(d[ps] - d[ps - 1L]), abs(d[pe + 1L] - d[pe]))
      keep_plat <- which(edge_slope > slope_thresh)
      if (length(keep_plat) > 0L) {
        p_plat <- (ps[keep_plat] + pe[keep_plat] + 1L) %/% 2L
      }
    }
  }

  p12 <- sort(c(p_sharp, p_plat))
  p <- p12[!is.na(y[p12]) & y[p12] > noise_threshold]
  if (!bounds) {
    return(p)
  }
  p4 <- which(sd[1:(nd - 1L)] < sd[2:nd]) + 1L
  if (length(p) == 0L || length(p4) == 0L) {
    return(data.frame(
      pos = p,
      lower = rep(1L, length(p)),
      upper = rep(length(y), length(p))
    ))
  }
  idx_l <- findInterval(p - 1L, p4)
  bl <- ifelse(idx_l > 0L, p4[pmax(1L, idx_l)], 1L)
  idx_u <- findInterval(p, p4) + 1L
  bu <- ifelse(
    idx_u <= length(p4),
    p4[pmin(length(p4), idx_u)],
    length(y)
  )
  data.frame(pos = p, lower = bl, upper = bu)
}

#' Evaluate symmetric Gaussian peak profile
#'
#' Computes \eqn{g(x) = h \exp\left(-(x - \mu)^2 / (2\sigma^2)\right)}{
#' g(x) = h * exp(-(x - mu)^2 / (2 * sigma^2))}.
#'
#' @keywords internal
#' @noRd
gaussian_peak_fn <- function(x, center = 0, width = 1, height = 1) {
  height * exp(-(x - center)^2 / (2 * width * width))
}

#' Evaluate Exponential-Gaussian Hybrid (EGH) peak profile
#'
#' Computes the asymmetric EGH profile of Lan and Jorgenson (2001):
#' \deqn{f(x) = \begin{cases}
#' h \exp\left(\frac{-(x - \mu)^2}{2\sigma^2 + \tau (x - \mu)}\right) &
#' 2\sigma^2 + \tau (x - \mu) > 0, \\
#' 0 & \text{otherwise.}
#' \end{cases}}{
#' f(x) = h * exp(-(x - mu)^2 / (2 * sigma^2 + tau * (x - mu))) when
#' 2 * sigma^2 + tau * (x - mu) > 0, else 0.}
#'
#' @keywords internal
#' @noRd
egh_peak_fn <- function(x, center, width, height, tau = 0) {
  dx <- x - center
  denom <- 2 * width * width + tau * dx
  pos <- denom > 0
  if (all(pos)) {
    return(height * exp(-(dx * dx) / denom))
  }
  result <- numeric(length(x))
  if (any(pos)) {
    dx_p <- dx[pos]
    result[pos] <- height * exp(-(dx_p * dx_p) / denom[pos])
  }
  result
}

#' @keywords internal
#' @noRd
estimate_half_height_bounds <- function(x_obs, y_obs, apex_obs, row_pos) {
  mu_init <- x_obs[apex_obs]
  start_height <- y_obs[apex_obs]
  half_h <- start_height / 2
  n_obs <- length(y_obs)

  left_idx <- which(
    seq_len(apex_obs) < apex_obs &
      y_obs[seq_len(apex_obs)] <= half_h
  )
  if (length(left_idx) > 0L) {
    il <- left_idx[length(left_idx)]
    denom_l <- y_obs[il + 1L] - y_obs[il]
    frac_l <- if (is.finite(denom_l) && denom_l != 0) {
      (half_h - y_obs[il]) / denom_l
    } else {
      0
    }
    t_left <- x_obs[il] + frac_l * (x_obs[il + 1L] - x_obs[il])
  } else {
    t_left <- max(row_pos[2L], mu_init - sum(y_obs > half_h) / 2)
  }

  right_candidates <- seq.int(apex_obs, n_obs)
  right_below <- which(
    right_candidates > apex_obs &
      y_obs[right_candidates] <= half_h
  )
  if (length(right_below) > 0L) {
    ir <- right_candidates[right_below[1L]]
    denom_r <- y_obs[ir - 1L] - y_obs[ir]
    frac_r <- if (is.finite(denom_r) && denom_r != 0) {
      (y_obs[ir - 1L] - half_h) / denom_r
    } else {
      0
    }
    t_right <- x_obs[ir - 1L] + frac_r * (x_obs[ir] - x_obs[ir - 1L])
  } else {
    t_right <- min(row_pos[3L], mu_init + sum(y_obs > half_h) / 2)
  }

  list(
    mu_init = mu_init,
    start_height = start_height,
    t_left = t_left,
    t_right = t_right,
    b_half = max(0.25, mu_init - t_left),
    a_half = max(0.25, t_right - mu_init)
  )
}

#' @keywords internal
#' @noRd
fit_peak_nlminb <- function(start, objective, lower, upper, max_iter, model) {
  if (
    !all(is.finite(start)) ||
      !all(is.finite(lower)) ||
      !all(is.finite(upper)) ||
      any(lower > upper)
  ) {
    return(list(par = start, objective = Inf, convergence = 1L))
  }
  start_clamped <- pmin(upper, pmax(lower, start))
  tryCatch(
    stats::nlminb(
      start = start_clamped,
      objective = function(p) {
        val <- objective(p)
        if (is.finite(val)) val else .Machine$double.xmax
      },
      lower = lower,
      upper = upper,
      control = list(
        iter.max = as.integer(max_iter),
        eval.max = as.integer(max_iter) * 2L
      )
    ),
    error = function(e) {
      warning(
        "Peak ",
        model,
        " optimization failed (",
        conditionMessage(e),
        "); using analytical initial estimate.",
        call. = FALSE
      )
      list(par = start_clamped, objective = Inf, convergence = 1L)
    }
  )
}

#' @keywords internal
#' @noRd
fit_gaussian_peak <- function(
  peak_loc,
  x_obs,
  y_obs,
  hh,
  row_pos,
  max_iter,
  c_fwhm
) {
  n_pk <- length(peak_loc)
  sd_init <- (hh$a_half + hh$b_half) / c_fwhm
  mu_fit <- hh$mu_init
  sd_fit <- sd_init
  h_fit <- hh$start_height
  if (max_iter > 0L && length(y_obs) >= 3L && hh$start_height > 0) {
    obj_g <- function(p) {
      dx <- x_obs - p[1L]
      w <- p[2L]
      r <- y_obs - p[3L] * exp(-(dx * dx) / (2 * w * w))
      sum(r * r)
    }
    opt_g <- fit_peak_nlminb(
      start = c(hh$mu_init, sd_init, hh$start_height),
      objective = obj_g,
      lower = c(row_pos[2L], 1e-3, hh$start_height * 0.2),
      upper = c(row_pos[3L], max(n_pk, sd_init * 5), hh$start_height * 2.0),
      max_iter = max_iter,
      model = "gaussian"
    )
    if (
      is.finite(opt_g$objective) &&
        opt_g$objective < obj_g(c(hh$mu_init, sd_init, hh$start_height))
    ) {
      mu_fit <- opt_g$par[1L]
      sd_fit <- opt_g$par[2L]
      h_fit <- opt_g$par[3L]
    }
  }
  list(
    y_fit = gaussian_peak_fn(peak_loc, mu_fit, sd_fit, h_fit),
    sd_fit = sd_fit,
    tau_fit = NA_real_,
    fwhm_fit = c_fwhm * sd_fit,
    h_fit = h_fit
  )
}

#' @keywords internal
#' @noRd
fit_egh_peak <- function(peak_loc, x_obs, y_obs, hh, row_pos, max_iter) {
  n_pk <- length(peak_loc)
  # Lan & Jorgenson (2001) analytical EGH parameter initialization
  sd_init <- sqrt((hh$a_half * hh$b_half) / (2 * log(2)))
  tau_init <- (hh$a_half - hh$b_half) / log(2)
  mu_fit <- hh$mu_init
  sd_fit <- sd_init
  tau_fit <- tau_init
  h_fit <- hh$start_height
  if (max_iter > 0L && length(y_obs) >= 4L && hh$start_height > 0) {
    obj_egh <- function(p) {
      dx <- x_obs - p[1L]
      denom <- 2 * p[2L] * p[2L] + p[3L] * dx
      if (all(denom > 0)) {
        r <- y_obs - p[4L] * exp(-(dx * dx) / denom)
        return(sum(r * r))
      }
      pos <- denom > 0
      pred <- numeric(length(x_obs))
      if (any(pos)) {
        dx_p <- dx[pos]
        pred[pos] <- p[4L] * exp(-(dx_p * dx_p) / denom[pos])
      }
      r <- y_obs - pred
      sum(r * r)
    }
    opt_e <- fit_peak_nlminb(
      start = c(hh$mu_init, sd_init, tau_init, hh$start_height),
      objective = obj_egh,
      lower = c(row_pos[2L], 1e-3, -n_pk * 2, hh$start_height * 0.2),
      upper = c(
        row_pos[3L],
        max(n_pk, sd_init * 5),
        n_pk * 2,
        hh$start_height * 2.0
      ),
      max_iter = max_iter,
      model = "egh"
    )
    if (
      is.finite(opt_e$objective) &&
        opt_e$objective <
          obj_egh(c(hh$mu_init, sd_init, tau_init, hh$start_height))
    ) {
      mu_fit <- opt_e$par[1L]
      sd_fit <- opt_e$par[2L]
      tau_fit <- opt_e$par[3L]
      h_fit <- opt_e$par[4L]
    }
  }
  list(
    y_fit = egh_peak_fn(peak_loc, mu_fit, sd_fit, h_fit, tau_fit),
    sd_fit = sd_fit,
    tau_fit = tau_fit,
    fwhm_fit = sqrt(8 * log(2) * sd_fit^2 + (log(2) * tau_fit)^2),
    h_fit = h_fit
  )
}

#' @keywords internal
#' @noRd
fit_single_peak <- function(row_pos, y, fit, max_iter) {
  xloc <- row_pos[1L]
  peak_loc <- seq.int(row_pos[2L], row_pos[3L])
  y_pk <- y[peak_loc]
  n_pk <- length(y_pk)
  valid_obs <- !is.na(y_pk)
  x_obs <- peak_loc[valid_obs]
  y_obs <- y_pk[valid_obs]
  if (length(y_obs) == 0L) {
    return(switch(
      fit,
      "raw" = c(
        rt = NA_real_,
        start = NA_real_,
        end = NA_real_,
        sd = NA_real_,
        FWHM = NA_real_,
        height = NA_real_,
        area = NA_real_
      ),
      "gaussian" = c(
        rt = NA_real_,
        start = NA_real_,
        end = NA_real_,
        sd = NA_real_,
        FWHM = NA_real_,
        height = NA_real_,
        area = NA_real_,
        r.squared = NA_real_
      ),
      "egh" = c(
        rt = NA_real_,
        start = NA_real_,
        end = NA_real_,
        sd = NA_real_,
        tau = NA_real_,
        FWHM = NA_real_,
        height = NA_real_,
        area = NA_real_,
        r.squared = NA_real_
      )
    ))
  }
  apex_obs <- which.max(y_obs)

  hh <- estimate_half_height_bounds(x_obs, y_obs, apex_obs, row_pos)
  c_fwhm <- 2 * sqrt(2 * log(2))

  if (fit == "raw") {
    fwhm_raw <- hh$t_right - hh$t_left
    return(c(
      rt = xloc,
      start = row_pos[2L],
      end = row_pos[3L],
      sd = fwhm_raw / c_fwhm,
      FWHM = fwhm_raw,
      height = hh$start_height,
      area = sum((y_pk[-1L] + y_pk[-n_pk]) / 2, na.rm = TRUE)
    ))
  }

  fitted <- if (fit == "gaussian") {
    fit_gaussian_peak(peak_loc, x_obs, y_obs, hh, row_pos, max_iter, c_fwhm)
  } else {
    fit_egh_peak(peak_loc, x_obs, y_obs, hh, row_pos, max_iter)
  }

  area <- sum((fitted$y_fit[-1L] + fitted$y_fit[-n_pk]) / 2, na.rm = TRUE)
  yf_v <- fitted$y_fit[valid_obs]
  dy <- yf_v - mean(yf_v)
  dx <- y_obs - mean(y_obs)
  ssx <- sum(dx * dx)
  ssy <- sum(dy * dy)
  r_sq <- if (ssx == 0 || ssy == 0) {
    0
  } else {
    cxy <- sum(dx * dy)
    ((cxy * cxy) / ssx) / ssy
  }

  if (fit == "gaussian") {
    c(
      rt = xloc,
      start = row_pos[2L],
      end = row_pos[3L],
      sd = fitted$sd_fit,
      FWHM = fitted$fwhm_fit,
      height = fitted$h_fit,
      area = area,
      r.squared = r_sq
    )
  } else {
    c(
      rt = xloc,
      start = row_pos[2L],
      end = row_pos[3L],
      sd = fitted$sd_fit,
      tau = fitted$tau_fit,
      FWHM = fitted$fwhm_fit,
      height = fitted$h_fit,
      area = area,
      r.squared = r_sq
    )
  }
}

#' @keywords internal
#' @noRd
remove_bad_peaks <- function(pks, n) {
  pks[
    which(
      stats::complete.cases(pks[, c("rt", "start", "end")]) &
        pks[, "rt"] >= 1 &
        pks[, "rt"] <= n
    ),
    ,
    drop = FALSE
  ]
}

#' @keywords internal
#' @noRd
convert_peak_indices_to_times <- function(x, chrom_list, idx, tfac) {
  if (nrow(x) == 0L) {
    return(x)
  }
  timepoints <- attr(chrom_list[[idx]], "timepoints") %||%
    as.numeric(rownames(chrom_list[[idx]]))
  tdiff <- signif(stats::median(diff(timepoints)))
  x[, c("rt", "start", "end")] <- cbind(
    timepoints[x[, "rt"]],
    timepoints[x[, "start"]],
    timepoints[x[, "end"]]
  ) *
    tfac
  x[, c("sd", "FWHM", "area")] <- x[, c("sd", "FWHM", "area")] * tdiff * tfac
  if (!is.null(x$tau)) {
    x[, "tau"] <- x[, "tau"] * tdiff * tfac
  }
  x
}

#' @keywords internal
#' @noRd
resolve_lambda_index <- function(x, lambda) {
  cnames <- colnames(x)
  lambda_idx <- if (lambda == "max") {
    col_max <- apply(x, 2L, function(v) {
      if (any(is.finite(v))) max(v, na.rm = TRUE) else -Inf
    })
    which.max(col_max)
  } else if (ncol(x) == 1L && is.null(cnames)) {
    1L
  } else {
    hit <- match(lambda, cnames)
    if (!is.na(hit)) {
      hit
    } else {
      lam_num <- as_numeric_clean(lambda)
      col_nums <- as_numeric_clean(cnames)
      if (is.finite(lam_num)) which(col_nums == lam_num) else integer(0L)
    }
  }
  if (length(lambda_idx) == 0L || is.na(lambda_idx[1L])) {
    stop(
      "The specified wavelength (`lambda`) could not be found!",
      call. = FALSE
    )
  }
  lambda_idx[1L]
}

#' Detect and integrate chromatographic peaks
#'
#' @param chrom_list Matrix or list of chromatogram intensity matrices (rows =
#'   timepoints, columns = wavelengths/channels).
#' @param lambdas Character or numeric vector of wavelength/channel identifiers.
#' @param fit Character(1) peak fitting model: `"egh"` (exponential-Gaussian
#'   hybrid), `"gaussian"`, or `"raw"`.
#' @param sd.max Numeric(1) maximum fitted `sd`, in samples (rows of the
#'   chromatogram matrix); `NULL` disables the filter.
#' @param max.iter Integer(1) maximum fitting iterations.
#' @param time.units Character(1) output time unit (`"min"`, `"s"`, or
#'   `"ms"`); row names of the chromatogram matrices are in minutes.
#' @param noise_threshold Numeric(1) apexes with intensity `<=` this value are
#'   discarded, in the units of the chromatogram.
#' @param collapse Logical(1); bind wavelength tables per sample into a single
#'   `data.frame`.
#' @param ... Additional arguments passed to `find_peaks_1d()`.
#'
#' @return A `peak_list` object (nested list of peak `data.frame`s per sample
#'   and wavelength).
#' @author Ethan Bass
#' @note Adapted from `{chromatographR}` with parallelization and external
#'   dependencies removed.
#' @source https://github.com/ethanbass/chromatographR
#' @keywords internal
#' @noRd
get_peaks <- function(
  chrom_list,
  lambdas = NULL,
  fit = c("egh", "gaussian", "raw"),
  sd.max = 50,
  max.iter = 100,
  time.units = c("min", "s", "ms"),
  noise_threshold = 0.001,
  collapse = FALSE,
  ...
) {
  time_units <- match.arg(time.units, c("min", "s", "ms"))
  tfac <- switch(time_units, "min" = 1, "s" = 60, "ms" = 60 * 1000)
  fit <- match.arg(fit, c("egh", "gaussian", "raw"))
  chrom_list_string <- deparse(substitute(chrom_list))
  if (is.matrix(chrom_list)) {
    chrom_list <- list(chrom_list)
  }
  if (is.null(lambdas)) {
    if (
      ncol(chrom_list[[1L]]) == 1L &&
        !is.null(colnames(chrom_list[[1L]]))
    ) {
      lambdas <- colnames(chrom_list[[1L]])
    } else {
      stop("Wavelengths (`lambdas`) must be provided.", call. = FALSE)
    }
  }
  if (is.numeric(lambdas)) {
    lambdas <- as.character(lambdas)
  }
  if (is.null(names(chrom_list))) {
    warning(
      "Sample names not found. ",
      "It is recommended to include names for your samples.",
      immediate. = TRUE
    )
    names(chrom_list) <- seq_along(chrom_list)
  }

  tabnames <- switch(
    fit,
    "gaussian" = c(
      "rt",
      "start",
      "end",
      "sd",
      "FWHM",
      "height",
      "area",
      "r.squared"
    ),
    "egh" = c(
      "rt",
      "start",
      "end",
      "sd",
      "tau",
      "FWHM",
      "height",
      "area",
      "r.squared"
    ),
    "raw" = c("rt", "start", "end", "sd", "FWHM", "height", "area")
  )
  no_peaks_mat <- as.data.frame(matrix(
    rep(NA_real_, length(tabnames)),
    nrow = 1L,
    dimnames = list(NULL, tabnames)
  ))

  result <- lapply(seq_along(chrom_list), function(sample) {
    x <- chrom_list[[sample]]
    ptable <- lapply(lambdas, function(lambda) {
      y <- x[, resolve_lambda_index(x, lambda)]
      pos <- find_peaks_1d(y, noise_threshold = noise_threshold, ...)
      ny <- length(y)
      on_edge <- pos$pos <= 1L |
        pos$pos >= ny |
        is.na(y[pmin(ny, pos$pos + 1L)]) |
        is.na(y[pmax(1L, pos$pos - 1L)])
      pos <- pos[!on_edge, , drop = FALSE]

      if (nrow(pos) == 0L) {
        pks <- no_peaks_mat
      } else {
        pos_mat <- as.matrix(pos)
        huhn_mat <- vapply(
          seq_len(nrow(pos_mat)),
          function(i) fit_single_peak(pos_mat[i, ], y, fit, max.iter),
          numeric(length(tabnames))
        )
        huhn <- as.data.frame(matrix(
          huhn_mat,
          nrow = nrow(pos_mat),
          ncol = length(tabnames),
          byrow = TRUE,
          dimnames = list(NULL, tabnames)
        ))
        if (!is.null(sd.max)) {
          huhn <- huhn[huhn$sd < sd.max, , drop = FALSE]
        }
        pks <- if (nrow(huhn) == 0L) no_peaks_mat else huhn
      }

      pks <- cbind(sample = names(chrom_list)[sample], lambda, pks)
      pks <- remove_bad_peaks(pks, n = nrow(x))
      convert_peak_indices_to_times(
        pks,
        chrom_list = chrom_list,
        idx = sample,
        tfac = tfac
      )
    })
    names(ptable) <- lambdas
    if (collapse) {
      ptable <- do.call(rbind, ptable)
      rownames(ptable) <- NULL
    }
    ptable
  })
  names(result) <- names(chrom_list)
  structure(
    result,
    chrom_list = chrom_list_string,
    lambdas = lambdas,
    fit = fit,
    sd.max = sd.max,
    max.iter = max.iter,
    time.units = time_units,
    class = c("peak_list", "list")
  )
}
