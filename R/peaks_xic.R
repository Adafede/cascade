#' Transform extracted MS chromatogram slice to normalized rtime and intensity
#'
#' @param x List of raw feature XIC lists (`intensity`, `rtime`).
#' @param min_intensity Numeric(1) minimum normalized intensity threshold
#'   (default `0.1`).
#' @param preserve_window Logical(1) whether to scale `rtime` over the full
#'   extracted window before thresholding.
#'
#' @return List of normalized `data.frame`s (`intensity`, `rtime`).
#' @keywords internal
#' @noRd
transform_ms <- function(x, min_intensity = 0.1, preserve_window = FALSE) {
  empty_df <- structure(
    list(intensity = numeric(0L), rtime = numeric(0L)),
    class = "data.frame",
    row.names = integer(0L)
  )
  new_xic_df <- function(int, rt) {
    structure(
      list(intensity = int, rtime = rt),
      class = "data.frame",
      row.names = seq_along(int)
    )
  }

  lapply(x, function(el) {
    int <- el$intensity
    rt <- el$rtime
    keep <- is.finite(int) & is.finite(rt)
    int <- int[keep]
    rt <- rt[keep]
    if (length(int) == 0L) {
      return(empty_df)
    }
    min_int <- min(int)
    max_int <- max(int)
    if (max_int == min_int) {
      return(empty_df)
    }
    if (preserve_window) {
      min_rt <- min(rt)
      max_rt <- max(rt)
      if (max_rt > min_rt) {
        rt <- (rt - min_rt) / (max_rt - min_rt)
      }
    }
    int <- (int - min_int) / (max_int - min_int)
    keep2 <- is.finite(int) & int >= min_intensity
    int <- int[keep2]
    rt <- rt[keep2]
    if (!preserve_window && length(rt) > 0L) {
      min_rt <- min(rt)
      max_rt <- max(rt)
      if (max_rt > min_rt) {
        rt <- (rt - min_rt) / (max_rt - min_rt)
      }
    }
    if (is.unsorted(rt)) {
      ord <- order(rt)
      return(new_xic_df(int[ord], rt[ord]))
    }
    new_xic_df(int, rt)
  })
}

#' Extract MS1 XICs across all peaks using binary search on sorted spectra
#'
#' @param xs Integer vector of peak indices.
#' @param ms_data Spectral data object (`list(rt, mz, intensity)` or `MSnExp`).
#' @param rts List of retention time window matrices (`rtmin`, `rtmax`).
#' @param mzs List of lists of m/z window matrices (`mzmin`, `mzmax`).
#'
#' @param intensity_threshold Numeric(1) minimum normalized intensity cutoff
#'   forwarded to `transform_ms()` (default `0.1`).
#'
#' @return List of normalized feature XIC `data.frame` lists per peak.
#' @keywords internal
#' @noRd
extract_ms_progress <- function(
  xs,
  ms_data,
  rts,
  mzs,
  intensity_threshold = 0.1
) {
  spectra <- parse_ms_spectra(ms_data)
  sp_rt <- spectra$rt
  sp_mz <- spectra$mz
  sp_int <- spectra$intensity
  if (anyNA(sp_rt)) {
    ok_sp <- !is.na(sp_rt)
    sp_rt <- sp_rt[ok_sp]
    sp_mz <- sp_mz[ok_sp]
    sp_int <- sp_int[ok_sp]
  }
  if (is.unsorted(sp_rt)) {
    ord_rt <- order(sp_rt)
    sp_rt <- sp_rt[ord_rt]
    sp_mz <- sp_mz[ord_rt]
    sp_int <- sp_int[ord_rt]
  }

  lapply(xs, function(x) {
    message("Peak: ", x)
    rt_mat <- rts[[x]]
    mz_mat <- do.call(rbind, mzs[[x]])
    n_feat <- nrow(mz_mat)
    mz1 <- mz_mat[, 1L]
    mz2 <- mz_mat[, 2L]

    r_rt <- findInterval(rt_mat[1L, 2L], sp_rt)
    l_rt <- findInterval(rt_mat[1L, 1L], sp_rt, left.open = TRUE)
    if (r_rt <= l_rt) {
      raw_xics <- replicate(
        n_feat,
        list(intensity = numeric(0L), rtime = numeric(0L)),
        simplify = FALSE
      )
      return(transform_ms(
        raw_xics,
        min_intensity = intensity_threshold,
        preserve_window = TRUE
      ))
    }

    scan_idx <- (l_rt + 1L):r_rt
    rt_slice <- sp_rt[scan_idx]
    n_scans <- length(scan_idx)

    int_mat <- matrix(NA_real_, nrow = n_feat, ncol = n_scans)
    for (s in seq_len(n_scans)) {
      j <- scan_idx[s]
      m <- sp_mz[[j]]
      if (length(m) == 0L) {
        next
      }
      v <- sp_int[[j]]
      if (anyNA(m)) {
        ok_m <- !is.na(m)
        m <- m[ok_m]
        v <- v[ok_m]
      }
      if (length(m) == 0L) {
        next
      }
      if (anyNA(v)) {
        v[is.na(v)] <- 0
      }
      if (is.unsorted(m)) {
        ord_m <- order(m)
        m <- m[ord_m]
        v <- v[ord_m]
      }
      r_mz <- findInterval(mz2, m)
      l_mz <- findInterval(mz1, m, left.open = TRUE)
      r_mz <- pmax.int(r_mz, l_mz)
      cs <- c(0, cumsum(v))
      int_mat[, s] <- cs[r_mz + 1L] - cs[l_mz + 1L]
    }

    raw_xics <- lapply(seq_len(n_feat), function(f_idx) {
      list(intensity = int_mat[f_idx, ], rtime = rt_slice)
    })
    transform_ms(
      raw_xics,
      min_intensity = intensity_threshold,
      preserve_window = TRUE
    )
  })
}

#' Prepare extracted MS peaks for correlation comparison
#'
#' @param x List of normalized feature XIC `data.frame`s.
#'
#' @return List of `list(intensity, rtime)` pairs.
#' @keywords internal
#' @noRd
extract_ms_peak <- function(x) {
  lapply(x, function(el) {
    list(intensity = el$intensity, rtime = el$rtime)
  })
}

#' Compute Pearson correlation guarded against short or zero-variance vectors
#'
#' @param a,b Numeric vectors of equal length.
#'
#' @return Numeric(1) Pearson correlation in `[-1, 1]`, or `0` when undefined.
#' @keywords internal
#' @noRd
safe_cor <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 2L) {
    return(0)
  }
  a_ok <- a[ok]
  b_ok <- b[ok]
  if (stats::sd(a_ok) == 0 || stats::sd(b_ok) == 0) {
    return(0)
  }
  r_val <- stats::cor(a_ok, b_ok)
  if (is.na(r_val)) 0 else r_val
}

#' Compare CAD peak shape with MS feature XIC peak shapes
#'
#' @param x Integer(1) peak index.
#' @param list_ms_peaks List of extracted MS peak lists.
#' @param peaks_prelist Output list from `preprocess_peaks()`.
#'
#' @return List of Pearson correlation coefficients for each feature in
#'   peak `x`.
#' @keywords internal
#' @noRd
compare_peaks <- function(x, list_ms_peaks, peaks_prelist) {
  ms_pks <- list_ms_peaks[[x]]
  if (length(ms_pks) == 0L) {
    return(list())
  }
  chrom_pk <- peaks_prelist$list_chromato_peaks[[x]]
  x_rt <- chrom_pk$rtime
  x_int <- chrom_pk$intensity

  lapply(seq_along(ms_pks), function(z) {
    y_pk <- ms_pks[[z]]
    y_rt <- y_pk$rtime
    y_int <- y_pk$intensity
    ok_x <- is.finite(x_rt) & is.finite(x_int)
    ok_y <- is.finite(y_rt) & is.finite(y_int)
    xr <- x_rt[ok_x]
    xi <- x_int[ok_x]
    yr <- y_rt[ok_y]
    yi <- y_int[ok_y]
    if (length(unique(yr)) < 2L || length(unique(xr)) < 2L) {
      return(0)
    }
    if (length(xr) != length(yr) || !all(xr == yr)) {
      tol <- min(
        mean(diff(sort(unique(xr)))),
        mean(diff(sort(unique(yr))))
      )
      x_min <- min(xr)
      x_max <- max(xr)
      y_min <- min(yr)
      y_max <- max(yr)
      if (abs(x_min - y_min) <= tol && abs(x_max - y_max) <= tol) {
        aligned_int <- stats::approx(
          xr,
          xi,
          xout = yr,
          rule = 2,
          ties = mean
        )$y
        return(safe_cor(aligned_int, yi))
      }
      grid_rt <- sort(unique(c(xr, yr)))
      x_eval <- stats::approx(
        xr,
        xi,
        xout = grid_rt,
        yleft = 0,
        yright = 0,
        ties = mean
      )$y
      y_eval <- stats::approx(
        yr,
        yi,
        xout = grid_rt,
        yleft = 0,
        yright = 0,
        ties = mean
      )$y
      return(safe_cor(x_eval, y_eval))
    }
    safe_cor(xi, yi)
  })
}
