#' Apply signal improvement across a list of chromatograms
#'
#' @param xs List of chromatogram data frames (`rtime`, `intensity`).
#' @param fourier_components,frequency,resample,time_min,time_max
#'   Signal processing parameters forwarded to `improve_signal()`.
#' @param intensity_floor,k2,k4,sigma,smoothing_width
#'   Additional signal processing parameters forwarded to `improve_signal()`.
#'
#' @return List of improved chromatogram data frames.
#' @keywords internal
#' @noRd
improve_signals_progress <- function(
  xs,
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
  lapply(
    xs,
    improve_signal,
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
}

#' Baseline correction of a chromatogram
#'
#' @param df Data frame with `rtime` and `intensity` columns.
#' @param method Character(1) baseline method passed to [baseline::baseline()].
#' @param ... Additional arguments passed to [baseline::baseline()].
#'
#' @return Data frame `df` with baseline-corrected `intensity`.
#' @keywords internal
#' @noRd
baseline_chromatogram <- function(df, method = "peakDetection", ...) {
  if (data.table::is.data.table(df)) {
    df <- data.table::copy(df)
  }
  if (nrow(df) == 0L) {
    return(df)
  }
  intensity <- df$intensity
  intensity[is.na(intensity)] <- 0
  rng <- diff(range(intensity))
  tol <- sqrt(.Machine$double.eps) * max(1, abs(mean(intensity)))
  if (length(intensity) < 3L || !is.finite(rng) || rng <= tol) {
    df$intensity <- rep(0, length(intensity))
    return(df)
  }
  intensity_baseline <- baseline::baseline(
    spectra = t(intensity),
    method = method,
    ...
  )
  df$intensity <- as.numeric(t(intensity_baseline@corrected))
  df
}

#' Normalize chromatogram retention time and intensity
#'
#' @param list Data frame or list with `rtime` and `intensity` elements.
#' @param shift Numeric(1) retention time shift in minutes.
#' @param normalize_intensity Logical(1); divide `intensity` by its maximum.
#' @param normalize_time Logical(1); divide `rtime` by its maximum and append
#'   `time_2`.
#'
#' @return A `data.frame` with normalized `rtime` and `intensity` (plus `time_2`
#'   when `normalize_time = TRUE`).
#' @keywords internal
#' @noRd
normalize_chromatograms_list <- function(
  list,
  shift = 0,
  normalize_intensity = TRUE,
  normalize_time = FALSE
) {
  rtime <- list$rtime + shift
  intensity <- list$intensity
  if (normalize_intensity && length(intensity) > 0L) {
    max_i <- max(intensity, na.rm = TRUE)
    if (is.finite(max_i) && max_i > 0) {
      intensity <- intensity / max_i
    }
  }
  if (normalize_time && length(rtime) > 0L) {
    time_2 <- max(rtime, na.rm = TRUE)
    if (is.finite(time_2) && time_2 > 0) {
      rtime <- rtime / time_2
    }
    return(data.frame(rtime = rtime, intensity = intensity, time_2 = time_2))
  }
  data.frame(rtime = rtime, intensity = intensity)
}

#' Standardize chromatogram column names
#'
#' @param df Data frame containing retention time and intensity columns.
#' @param name_rt Character(1) source retention time column name.
#' @param name_intensity Character(1) source intensity column name.
#'
#' @return A `data.frame` with columns `rtime` and `intensity`.
#' @keywords internal
#' @noRd
change_intensity_name <- function(
  df,
  name_rt = "rtime",
  name_intensity = "intensity"
) {
  data.frame(
    rtime = df[[name_rt]],
    intensity = df[[name_intensity]]
  )
}

#' Extract a specific detector chromatogram from a list
#'
#' @param list Named (or positional) list of detector chromatogram data frames.
#' @param type Character(1) detector key (`"cad"`, `"bpi"`, or `"pda"`).
#' @param headers Optional named character vector mapping detector types to
#'   header IDs.
#'
#' @return A `data.frame` with columns `rtime` and `intensity`.
#' @keywords internal
#' @noRd
extract_chromatogram <- function(
  list,
  type = c("cad", "bpi", "pda"),
  headers = NULL
) {
  type <- match.arg(type)
  nms <- names(list)
  has_names <- !is.null(nms) && any(nzchar(nms))
  chrom <- if (has_names && type %in% nms) {
    list[[type]]
  } else if (
    has_names &&
      !is.null(headers) &&
      type %in% names(headers) &&
      as.character(headers[[type]]) %in% nms
  ) {
    list[[as.character(headers[[type]])]]
  } else if (!has_names && !is.null(headers)) {
    idx <- match(type, names(headers))
    if (!is.na(idx) && idx <= length(list)) list[[idx]] else NULL
  } else {
    NULL
  }
  if (is.null(chrom)) {
    stop("Detector '", type, "' chromatogram not found.", call. = FALSE)
  }
  change_intensity_name(chrom)
}

#' Preprocess original, improved, and baselined chromatograms
#'
#' Evaluates only the requested processing `stages` so callers needing only
#' `"original"` or `"improved"` avoid unnecessary signal improvement and
#' [baseline::baseline()] passes.
#'
#' @param detector Character(1) detector label (default `"cad"`).
#' @param fourier_components,frequency,resample,time_min,time_max
#'   Signal improvement parameters forwarded to `improve_signals_progress()`.
#' @param intensity_floor,k2,k4,sigma,smoothing_width
#'   Additional parameters forwarded to `improve_signals_progress()`.
#' @param list List of raw chromatogram data frames.
#' @param name Character vector of sample names.
#' @param shift Numeric(1) retention time shift in minutes.
#' @param baseline_method Character(1) baseline correction method.
#' @param improve_signal Logical(1); whether to apply FFT and derivative
#'   sharpening.
#' @param stages Character vector subset of
#'   `c("original", "improved", "baselined")` to materialize. Default computes
#'   all three stages.
#'
#' @return Named list with `chromatograms_original`,
#'   `chromatograms_original_long`, `chromatograms_improved`,
#'   `chromatograms_improved_long`, `chromatograms_baselined`, and
#'   `chromatograms_baselined_long` (unrequested stages are `NULL`).
#' @keywords internal
#' @noRd
preprocess_chromatograms <- function(
  detector = "cad",
  fourier_components = 0.01,
  frequency = 2,
  list,
  name,
  resample = 1,
  shift = 0,
  time_min = 0,
  time_max = Inf,
  intensity_floor = 0.001,
  k2 = 250,
  k4 = 1250000,
  sigma = 0.05,
  smoothing_width = 8,
  baseline_method = "peakDetection",
  improve_signal = TRUE,
  stages = c("original", "improved", "baselined")
) {
  message("preprocessing ", detector, " chromatograms")
  validate_time_window(time_min, time_max, allow_null = TRUE)
  stages <- match.arg(
    stages,
    c("original", "improved", "baselined"),
    several.ok = TRUE
  )
  need_improved <- any(c("improved", "baselined") %in% stages)
  need_baselined <- "baselined" %in% stages

  chromatograms_original <- lapply(list, function(x) {
    fin <- is.finite(x$rtime)
    if (!any(fin)) {
      return(data.frame(rtime = numeric(0L), intensity = numeric(0L)))
    }
    t_lo <- time_min %||% min(x$rtime[fin])
    t_hi <- time_max %||% max(x$rtime[fin])
    sel <- fin & x$rtime >= t_lo & x$rtime <= t_hi
    data.frame(rtime = x$rtime[sel], intensity = x$intensity[sel])
  })

  if (need_improved) {
    if (improve_signal) {
      message("improving chromatograms")
      chromatograms_improved <- improve_signals_progress(
        xs = list,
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
    } else {
      message("skipping signal improvement (using original chromatograms)")
      chromatograms_improved <- chromatograms_original
    }
  } else {
    chromatograms_improved <- NULL
  }

  if (need_baselined) {
    message("baselining chromatograms")
    chromatograms_baselined <- lapply(
      chromatograms_improved,
      baseline_chromatogram,
      method = baseline_method
    )
  } else {
    chromatograms_baselined <- NULL
  }

  if (shift != 0) {
    shift_df <- function(x) {
      if (nrow(x) > 0L) {
        x$rtime <- x$rtime + shift
      }
      x
    }
    chromatograms_original <- lapply(chromatograms_original, shift_df)
    if (!is.null(chromatograms_improved)) {
      chromatograms_improved <- lapply(chromatograms_improved, shift_df)
    }
    if (!is.null(chromatograms_baselined)) {
      chromatograms_baselined <- lapply(chromatograms_baselined, shift_df)
    }
  }

  names(chromatograms_original) <- name
  if (!is.null(chromatograms_improved)) {
    names(chromatograms_improved) <- name
  }
  if (!is.null(chromatograms_baselined)) {
    names(chromatograms_baselined) <- name
  }

  to_long_chrom <- function(chrom_list, adjust_fn = NULL) {
    dt <- data.table::rbindlist(
      lapply(chrom_list, data.table::as.data.table),
      idcol = "id"
    )
    if (nrow(dt) > 0L) {
      if (!is.null(adjust_fn)) {
        dt[, intensity := adjust_fn(intensity), by = "id"]
      }
      dt[, `:=`(rt_1 = rtime, rt_2 = rtime)]
    } else {
      dt[, `:=`(rt_1 = numeric(0L), rt_2 = numeric(0L))]
    }
    dt
  }

  shift_chrom_intensity <- function(v, clamp_nonneg = FALSE) {
    fin <- is.finite(v)
    if (!any(fin)) {
      return(v)
    }
    m <- min(v[fin])
    if (clamp_nonneg) pmax(0, v - max(0, m)) else v - m
  }

  chromatograms_original_long <- to_long_chrom(
    chromatograms_original,
    function(v) shift_chrom_intensity(v, clamp_nonneg = FALSE)
  )

  chromatograms_improved_long <- if (!is.null(chromatograms_improved)) {
    to_long_chrom(chromatograms_improved)
  } else {
    NULL
  }

  chromatograms_baselined_long <- if (!is.null(chromatograms_baselined)) {
    to_long_chrom(
      chromatograms_baselined,
      function(v) shift_chrom_intensity(v, clamp_nonneg = TRUE)
    )
  } else {
    NULL
  }

  list(
    chromatograms_original = chromatograms_original,
    chromatograms_original_long = chromatograms_original_long,
    chromatograms_improved = chromatograms_improved,
    chromatograms_improved_long = chromatograms_improved_long,
    chromatograms_baselined = chromatograms_baselined,
    chromatograms_baselined_long = chromatograms_baselined_long
  )
}

#' @keywords internal
#' @noRd
load_detector_chromatogram <- function(
  file,
  detector,
  headers,
  show_example = FALSE,
  example_polarity = "pos"
) {
  message("loading chromatograms")
  chromatograms_all <- load_chromatograms(
    file,
    show_example = show_example,
    headers = headers,
    example_polarity = example_polarity
  )
  if (
    !(detector %in% names(chromatograms_all)) ||
      is.null(chromatograms_all[[detector]])
  ) {
    stop(
      "Detector '",
      detector,
      "' chromatogram not found in file.",
      call. = FALSE
    )
  }
  chromatograms_all[detector]
}

#' @keywords internal
#' @noRd
select_chromatogram_stage <- function(chromatograms_list, stage) {
  df_long <- data.table::copy(switch(
    stage,
    "original" = chromatograms_list$chromatograms_original_long,
    "improved" = chromatograms_list$chromatograms_improved_long,
    "baselined" = chromatograms_list$chromatograms_baselined_long
  ))
  max_int <- max(df_long$intensity, na.rm = TRUE)
  if (is.finite(max_int) && max_int > 0) {
    df_long[, intensity := intensity / max_int]
  }
  df_xy <- switch(
    stage,
    "original" = chromatograms_list$chromatograms_original[[1L]],
    "improved" = chromatograms_list$chromatograms_improved[[1L]],
    "baselined" = chromatograms_list$chromatograms_baselined[[1L]]
  )
  list(df_long = df_long, df_xy = df_xy)
}

#' Load, preprocess, and select a detector chromatogram stage for workflows
#'
#' @param file Path to `.mzML` file.
#' @param detector Detector key (`"cad"`, `"bpi"`, or `"pda"`).
#' @param stage Processing stage (`"baselined"`, `"improved"`, or `"original"`).
#' @param headers Named character vector mapping detectors to chromatogram IDs.
#' @param show_example Logical; use bundled example data.
#' @param fourier_components,time_min,time_max,frequency,resample Signal
#'   resampling and window parameters.
#' @param intensity_floor,k2,k4,sigma,smoothing_width Sharpening parameters.
#' @param baseline_method Baseline correction method.
#' @param improve_signal Logical; apply signal improvement.
#' @param example_polarity Character(1) polarity (`"pos"` or `"neg"`) when
#'   `show_example = TRUE`.
#'
#' @return Named list with `detector`, `name`, `chromatograms_list`, and
#'   `stage`.
#' @keywords internal
#' @noRd
prepare_detector_stage <- function(
  file = NULL,
  detector = "cad",
  stage = "baselined",
  headers = .default_headers(),
  show_example = FALSE,
  fourier_components = 0.01,
  time_min = 0.5,
  time_max = 32.5,
  frequency = 1,
  resample = 1,
  intensity_floor = 0.001,
  k2 = 250,
  k4 = 1250000,
  sigma = 0.05,
  smoothing_width = 8,
  baseline_method = "peakDetection",
  improve_signal = TRUE,
  example_polarity = "pos"
) {
  detector <- match.arg(detector, c("cad", "bpi", "pda"))
  stage <- match.arg(stage, c("baselined", "improved", "original"))
  chrom_sub <- load_detector_chromatogram(
    file = file,
    detector = detector,
    headers = headers,
    show_example = show_example,
    example_polarity = example_polarity
  )
  message("loading name")
  name <- load_name(file, show_example = show_example)
  req_stages <- switch(
    stage,
    "original" = "original",
    "improved" = c("original", "improved"),
    "baselined" = c("original", "improved", "baselined")
  )
  chromatograms_list <- preprocess_chromatograms(
    detector = detector,
    name = name,
    list = chrom_sub,
    shift = 0,
    fourier_components = fourier_components,
    time_min = time_min,
    time_max = time_max,
    frequency = frequency,
    resample = resample,
    intensity_floor = intensity_floor,
    k2 = k2,
    k4 = k4,
    sigma = sigma,
    smoothing_width = smoothing_width,
    baseline_method = baseline_method,
    improve_signal = improve_signal,
    stages = req_stages
  )
  selected <- select_chromatogram_stage(chromatograms_list, stage)
  list(
    detector = detector,
    name = name,
    chromatograms_list = chromatograms_list,
    stage = selected
  )
}
