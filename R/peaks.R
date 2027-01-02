#' Detect peaks on a single chromatogram xy data.frame
#'
#' @param df_xy Data frame with `rtime` and `intensity` columns.
#' @param sd_max Numeric(1) maximum fitted peak standard deviation, in seconds
#'   (default `50`).
#' @param max_iter Integer(1) maximum fitting iterations (default `1000`).
#' @param noise_threshold Numeric(1) minimum peak amplitude threshold (default
#'   `0.001`).
#' @param fit Character(1) peak fitting model (`"egh"`, `"gaussian"`,
#'   or `"raw"`).
#'
#' @return A `data.table` of detected peaks with `peak_id`, `peak_max`,
#'   `rt_apex`, `rt_min`, and `rt_max`.
#' @keywords internal
#' @noRd
peaks_progress <- function(
  df_xy,
  sd_max = 50,
  max_iter = 1000,
  noise_threshold = 0.001,
  fit = "egh"
) {
  validate_xy_trace(df_xy)
  validate_peak_params(
    sd_max = sd_max,
    max_iter = max_iter,
    noise_threshold = noise_threshold,
    fit = fit
  )
  sel <- is.finite(df_xy$rtime) & df_xy$rtime >= 0
  rt_sel <- df_xy$rtime[sel]
  rt_names <- as.character(rt_sel)
  mat <- matrix(
    df_xy$intensity[sel],
    ncol = 1L,
    dimnames = list(rt_names, "666")
  )
  # Match historical character-round-tripped rownames once to preserve exact
  # foverlaps() boundary inclusion against frozen reference peak tables.
  attr(mat, "timepoints") <- as.numeric(rt_names)

  sd_max_samples <- if (length(rt_sel) < 2L) {
    sd_max
  } else {
    dt_med <- stats::median(diff(rt_sel))
    if (is.finite(dt_med) && dt_med > 0) sd_max / (60 * dt_med) else sd_max
  }

  pks <- get_peaks(
    list("666" = mat),
    lambdas = "666",
    fit = fit,
    sd.max = sd_max_samples,
    max.iter = max_iter,
    noise_threshold = noise_threshold
  )[["666"]][["666"]]

  dt <- data.table::as.data.table(pks)
  dt[, `:=`(
    peak_id = seq_len(.N),
    peak_max = height,
    rt_apex = rt,
    rt_min = start,
    rt_max = end
  )]
  dt
}

#' Compute trapezoidal numerical integral of chromatogram slice
#'
#' @param rt Numeric vector of retention times.
#' @param int Numeric vector of intensities.
#'
#' @return Numeric(1) trapezoidal integral of `pmax(0, int)` over `rt`, in
#'   intensity x `rt` units; `0` for fewer than two points.
#' @keywords internal
#' @noRd
trapz_integral <- function(rt, int) {
  ok <- is.finite(rt) & is.finite(int)
  rt <- rt[ok]
  int <- pmax(0, int[ok])
  n <- length(int)
  if (n <= 1L) {
    return(0)
  }
  if (is.unsorted(rt)) {
    ord <- order(rt)
    rt <- rt[ord]
    int <- int[ord]
  }
  sum(diff(rt) * (int[-1L] + int[-n]) / 2)
}

#' Join detected peaks with chromatogram traces and compute peak area integral
#'
#' @param chromatograms `data.table` or `data.frame` of long chromatogram traces
#'   with `rt_1`, `rt_2`, `intensity`, and `id`.
#' @param peaks `data.table` or `data.frame` of detected peaks with `rt_min` and
#'   `rt_max`.
#' @param min_area Numeric(1) minimum relative peak area fraction to retain.
#'
#' @return A `data.table` of integrated peaks filtered by `min_area`.
#' @keywords internal
#' @noRd
join_peaks <- function(chromatograms, peaks, min_area) {
  peaks_dt <- as_dt_copy(peaks)
  chrom_dt <- as_dt_copy(chromatograms)
  if ("id" %in% names(peaks_dt) && "id" %in% names(chrom_dt)) {
    data.table::setkey(peaks_dt, id, rt_min, rt_max)
    data.table::setkey(chrom_dt, id, rt_1, rt_2)
  } else {
    data.table::setkey(peaks_dt, rt_min, rt_max)
    data.table::setkey(chrom_dt, rt_1, rt_2)
  }

  ov <- data.table::foverlaps(peaks_dt, chrom_dt)
  res <- ov[,
    list(
      peak_max = peak_max[1L],
      rt_apex = rt_apex[1L],
      rt_min = rt_min[1L],
      rt_max = rt_max[1L],
      integral = trapz_integral(rt_1, intensity)
    ),
    by = c("peak_id", "id")
  ]
  res[,
    keep_area := {
      total_int <- sum(integral, na.rm = TRUE)
      if (!is.finite(total_int) || total_int <= 0) {
        FALSE
      } else {
        (integral / total_int) >= min_area
      }
    },
    by = "id"
  ]
  res <- res[which(keep_area)][, keep_area := NULL]
  res
}

#' Normalize chromatogram slice within peak retention time bounds
#'
#' @param x Data frame or `data.table` containing `rt_min` and `rt_max`.
#' @param df_xy Full chromatogram `data.frame` (`rtime`, `intensity`).
#' @param intensity_threshold Numeric(1) normalized intensity below which points
#'   are set to zero (default `0.1`).
#'
#' @return A `data.table` with `rtime` and normalized `intensity`.
#' @keywords internal
#' @noRd
normalize_chromato <- function(x, df_xy, intensity_threshold = 0.1) {
  sel <- df_xy$rtime >= x$rt_min[1L] & df_xy$rtime <= x$rt_max[1L]
  rt <- df_xy$rtime[sel]
  int <- df_xy$intensity[sel]
  if (length(int) > 0L) {
    min_i <- min(int, na.rm = TRUE)
    max_i <- max(int, na.rm = TRUE)
    if (!is.finite(min_i) || !is.finite(max_i) || max_i <= min_i) {
      int <- rep(0, length(int))
    } else {
      int <- (int - min_i) / (max_i - min_i)
    }
  }
  int[which(int < intensity_threshold)] <- 0
  keep <- !is.na(int)
  data.table::data.table(rtime = rt[keep], intensity = int[keep])
}

#' Prepare mzmine feature table for retention time overlap joining
#'
#' @param df Feature table `data.frame` or `data.table` in mzmine format.
#' @param min_intensity Numeric(1) minimum `intensity_max` threshold.
#' @param name Character(1) sample datafile name.
#'
#' @return A keyed `data.table` of detected features above `min_intensity`.
#' @keywords internal
#' @noRd
prepare_features <- function(df, min_intensity, name) {
  message("... preparing features")
  dt <- data.table::as.data.table(df)
  col_map <- c(
    feature_id = "id",
    rt = "rt",
    mz = "mz",
    area = paste0("datafile:", name, ":area"),
    status = paste0("datafile:", name, ":feature_state"),
    rt_1 = paste0("datafile:", name, ":rt_range:min"),
    rt_2 = paste0("datafile:", name, ":rt_range:max"),
    mz_min = paste0("datafile:", name, ":mz_range:min"),
    mz_max = paste0("datafile:", name, ":mz_range:max"),
    intensity_min = paste0("datafile:", name, ":intensity_range:min"),
    intensity_max = paste0("datafile:", name, ":intensity_range:max")
  )

  missing_cols <- setdiff(unname(col_map), names(dt))
  if (length(missing_cols) > 0L) {
    stop(
      "Missing required feature column(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
  sub_dt <- dt[, unname(col_map), with = FALSE]
  data.table::setnames(sub_dt, names(col_map))
  sub_dt <- sub_dt[status == "DETECTED"][, status := NULL]
  for (col in names(sub_dt)) {
    data.table::set(sub_dt, j = col, value = as_numeric_clean(sub_dt[[col]]))
  }

  message("... keeping features above desired intensity only")
  df_features <- sub_dt[intensity_max >= min_intensity]

  message("setting joining keys")
  data.table::setkey(df_features, rt_1, rt_2)
  df_features
}

#' Normalize peak retention time to `[0, 1]` for chromatogram shape comparison
#'
#' @param x Data frame or `data.table` with `rtime` and `intensity`.
#'
#' @return Named list with `intensity` and `[0, 1]`-scaled `rtime`.
#' @keywords internal
#' @noRd
prepare_peaks <- function(x) {
  rt <- x$rtime
  if (length(rt) > 0L) {
    min_rt <- min(rt)
    max_rt <- max(rt)
    if (max_rt > min_rt) {
      rt <- (rt - min_rt) / (max_rt - min_rt)
    }
  }
  list(intensity = x$intensity, rtime = rt)
}

#' Prepare retention time window in seconds
#'
#' @param x Data frame or `data.table` with `rt_min` and `rt_max` in minutes.
#' @param shift Numeric(1) retention time shift in minutes.
#'
#' @return A 1-row numeric matrix with columns `rtmin` and `rtmax` in seconds.
#' @keywords internal
#' @noRd
prepare_rt <- function(x, shift = 0) {
  cbind(
    rtmin = (x$rt_min[1L] + shift) * 60,
    rtmax = (x$rt_max[1L] + shift) * 60
  )
}

#' Prepare m/z windows for a peak's features as a matrix
#'
#' Builds an \eqn{F_p \times 2}{F_p x 2} numeric matrix directly without
#' allocating per-feature `1 x 2` matrices.
#'
#' @param x Data frame or `data.table` with `mz_min` and `mz_max` columns.
#'
#' @return Numeric matrix with columns `mzmin` and `mzmax`.
#' @keywords internal
#' @noRd
prepare_mz_matrix <- function(x) {
  cbind(mzmin = as.numeric(x$mz_min), mzmax = as.numeric(x$mz_max))
}

#' Prepare m/z windows for a peak's features
#'
#' @param x Data frame or `data.table` with `mz_min` and `mz_max` columns.
#'
#' @return List of 1-row numeric matrices (`mzmin`, `mzmax`).
#' @keywords internal
#' @noRd
prepare_mz <- function(x) {
  n <- nrow(x)
  mz_min <- x$mz_min
  mz_max <- x$mz_max
  lapply(seq_len(n), function(z) {
    cbind(mzmin = mz_min[z], mzmax = mz_max[z])
  })
}

#' Preprocess detector peaks and overlap with MS features
#'
#' @param detector Character(1) detector name (default `"cad"`).
#' @param df_features Keyed `data.table` of MS features from
#'   `prepare_features()`.
#' @param df_long Long-format `data.table` of chromatogram points.
#' @param df_xy Single-chromatogram `data.frame` (`rtime`, `intensity`).
#' @param shift Numeric(1) retention time shift in minutes.
#' @param min_area Numeric(1) minimum relative peak area fraction.
#' @param sd_max,max_iter,noise_threshold,fit Peak detection parameters passed
#'   to `peaks_progress()`.
#' @param intensity_threshold Numeric(1) normalized intensity threshold.
#'
#' @return Named list with `list_df_features_with_peaks_long`,
#'   `list_chromato_peaks`, `list_rtr`, `list_mzr`, and
#'   `df_features_without_peaks`.
#' @keywords internal
#' @noRd
preprocess_peaks <- function(
  detector = "cad",
  df_features,
  df_long,
  df_xy,
  shift = 0,
  min_area = 0,
  sd_max = 50,
  max_iter = 1000,
  noise_threshold = 0.001,
  fit = "egh",
  intensity_threshold = 0.1
) {
  message("preprocessing ", detector, " peaks")
  validate_xy_trace(df_xy)
  validate_peak_params(
    sd_max = sd_max,
    max_iter = max_iter,
    noise_threshold = noise_threshold,
    min_area = min_area,
    intensity_threshold = intensity_threshold,
    fit = fit
  )
  fin_ord <- is.finite(df_xy$rtime)
  if (is.unsorted(df_xy$rtime[fin_ord])) {
    df_xy <- df_xy[order(df_xy$rtime, na.last = TRUE), , drop = FALSE]
  }
  peaks <- peaks_progress(
    df_xy = df_xy,
    sd_max = sd_max,
    max_iter = max_iter,
    noise_threshold = noise_threshold,
    fit = fit
  )

  message("joining peaks")
  df_peaks <- join_peaks(
    chromatograms = df_long,
    peaks = peaks,
    min_area = min_area
  )

  df_peaks[, `:=`(
    rt_min_ms = rt_min + shift,
    rt_max_ms = rt_max + shift
  )]
  data.table::setkey(df_peaks, rt_min_ms, rt_max_ms)

  message("joining within given rt tolerance")
  df_features_peaks <- data.table::foverlaps(
    df_features,
    df_peaks,
    by.x = c("rt_1", "rt_2"),
    by.y = c("rt_min_ms", "rt_max_ms")
  )
  df_features_peaks[, c("rt_min_ms", "rt_max_ms") := NULL]

  df_features_with_peaks <- unique(
    df_features_peaks[!is.na(peak_id), !c("rt_1", "rt_2"), with = FALSE]
  )

  message("selecting features outside peaks")
  df_features_without_peaks <- unique(df_features_peaks[is.na(peak_id)])

  message("splitting by file and peak")
  if (nrow(df_features_with_peaks) == 0L) {
    list_feat_with_pks_long <- list()
  } else {
    list_feat_with_pks_long <- unname(
      split(
        df_features_with_peaks,
        by = c("id", "peak_id"),
        sorted = FALSE,
        keep.by = TRUE
      )
    )
  }

  message("normalizing chromato")
  fin_xy <- is.finite(df_xy$rtime)
  xy_rt <- df_xy$rtime[fin_xy]
  xy_int <- df_xy$intensity[fin_xy]
  empty_slice <- list(rtime = numeric(0L), intensity = numeric(0L))
  list_chromato_with_peak <- lapply(list_feat_with_pks_long, function(x) {
    l_idx <- findInterval(x$rt_min[1L], xy_rt, left.open = TRUE) + 1L
    r_idx <- findInterval(x$rt_max[1L], xy_rt)
    slice_xy <- if (l_idx <= r_idx) {
      list(rtime = xy_rt[l_idx:r_idx], intensity = xy_int[l_idx:r_idx])
    } else {
      empty_slice
    }
    normalize_chromato(
      x,
      df_xy = slice_xy,
      intensity_threshold = intensity_threshold
    )
  })

  message("preparing peaks chromato")
  list_chromato_peaks <- lapply(list_chromato_with_peak, prepare_peaks)

  message("preparing rt")
  list_rtr <- lapply(
    list_feat_with_pks_long,
    prepare_rt,
    shift = shift
  )

  message("preparing mz")
  list_mzr <- lapply(list_feat_with_pks_long, prepare_mz_matrix)

  list(
    list_df_features_with_peaks_long = list_feat_with_pks_long,
    list_chromato_peaks = list_chromato_peaks,
    list_rtr = list_rtr,
    list_mzr = list_mzr,
    df_features_without_peaks = df_features_without_peaks
  )
}

#' Load features, filter by intensity, and align with detected detector peaks
#'
#' @param features Path to mzmine feature CSV (unused when
#'   `show_example = TRUE`).
#' @param name Sample datafile name.
#' @param min_intensity Minimum `intensity_max` threshold.
#' @param detector Detector key (`"cad"`, `"bpi"`, or `"pda"`).
#' @param stage List with `df_long` and `df_xy` from
#'   `select_chromatogram_stage()`.
#' @param show_example Logical; use bundled example data.
#' @param min_area,shift,sd_max,max_iter,noise_threshold,fit,intensity_threshold
#'   Peak detection and alignment parameters forwarded to `preprocess_peaks()`.
#'
#' @return Output list from `preprocess_peaks()`.
#' @keywords internal
#' @noRd
detect_and_align_peaks <- function(
  features,
  name,
  min_intensity,
  detector,
  stage,
  show_example = FALSE,
  min_area = 0.005,
  shift = 0.05,
  sd_max = 50,
  max_iter = 1000,
  noise_threshold = 0.001,
  fit = "egh",
  intensity_threshold = 0.1
) {
  message("loading feature table")
  feature_table <- load_features(features, show_example = show_example)
  df_features <- prepare_features(
    feature_table,
    min_intensity = min_intensity,
    name = name
  )
  preprocess_peaks(
    detector = detector,
    df_features = df_features,
    df_long = stage$df_long,
    df_xy = stage$df_xy,
    min_area = min_area,
    shift = shift,
    sd_max = sd_max,
    max_iter = max_iter,
    noise_threshold = noise_threshold,
    fit = fit,
    intensity_threshold = intensity_threshold
  )
}
