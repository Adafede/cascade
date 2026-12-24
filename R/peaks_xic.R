#' Min-max scale extracted ion chromatograms
#'
#' Scans below `min_intensity` are set to zero, not dropped: a scan where the
#' ion is silent is evidence against co-elution.
#'
#' @param x List of raw feature XIC lists (`intensity`, `rtime`).
#' @param min_intensity Numeric(1) minimum normalized intensity threshold
#'   (default `0.1`).
#'
#' @return List of `data.frame`s (`intensity`, `rtime`), with no rows for a flat
#'   XIC.
#' @keywords internal
#' @noRd
transform_ms <- function(x, min_intensity = 0.1) {
  lapply(x, function(el) {
    keep <- is.finite(el$intensity) & is.finite(el$rtime)
    int <- el$intensity[keep]
    rt <- el$rtime[keep]
    if (length(unique(int)) < 2L) {
      return(data.frame(intensity = numeric(0L), rtime = numeric(0L)))
    }
    int <- (int - min(int)) / (max(int) - min(int))
    int[int < min_intensity] <- 0
    data.frame(intensity = int, rtime = rt)
  })
}

#' Extract MS1 XICs across all peaks using binary search on sorted spectra
#'
#' @param xs Integer vector of peak indices.
#' @param ms_data Spectral data list with elements `rt`, `mz`, and `intensity`.
#' @param rts List of retention time window matrices (`rtmin`, `rtmax`).
#' @param mzs List of lists of m/z window matrices (`mzmin`, `mzmax`).
#'
#' @param intensity_threshold Numeric(1) minimum normalized intensity cutoff
#'   forwarded to `transform_ms()` (default `0.1`).
#'
#' @return List of normalized feature XIC `data.frame` lists per peak, with
#'   `rtime` scaled so that the peak's window spans `[0, 1]`.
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
      return(transform_ms(raw_xics, min_intensity = intensity_threshold))
    }

    scan_idx <- (l_rt + 1L):r_rt
    rt_slice <- (sp_rt[scan_idx] - rt_mat[1L, 1L]) /
      (rt_mat[1L, 2L] - rt_mat[1L, 1L])
    n_scans <- length(scan_idx)

    int_mat <- matrix(0, nrow = n_feat, ncol = n_scans)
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
    transform_ms(raw_xics, min_intensity = intensity_threshold)
  })
}

#' Compute Pearson correlation guarded against short or zero-variance vectors
#'
#' @param a,b Numeric vectors of equal length.
#'
#' @return Numeric(1) Pearson correlation in `[-1, 1]`, or `0` when undefined or
#'   from fewer than three pairs, which always correlate perfectly.
#' @keywords internal
#' @noRd
safe_cor <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 3L) {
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
#' The detector peak is interpolated at the MS1 scan times, both scaled to the
#' peak window.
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
  if (length(unique(chrom_pk$rtime)) < 3L) {
    return(as.list(numeric(length(ms_pks))))
  }

  lapply(ms_pks, function(xic) {
    if (length(unique(xic$rtime)) < 3L) {
      return(0)
    }
    detector_int <- stats::approx(
      chrom_pk$rtime,
      chrom_pk$intensity,
      xout = xic$rtime,
      rule = 2,
      ties = mean
    )$y
    safe_cor(detector_int, xic$intensity)
  })
}
