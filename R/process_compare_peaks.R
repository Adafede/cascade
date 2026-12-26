#' Format scored or unaligned features into the standard output schema
#'
#' @keywords internal
#' @noRd
format_scored_features <- function(dt) {
  unique(dt[, list(
    sample = id,
    peak_id = peak_id,
    peak_rt_min = rt_min,
    peak_rt_apex = rt_apex,
    peak_rt_max = rt_max,
    peak_area = integral,
    feature_id = feature_id,
    feature_rt = rt,
    feature_mz = mz,
    feature_area = area,
    comparison_score = comparison_score
  )])
}

#' Extract MS1 XICs, correlate against detector peaks, and attach scores
#'
#' Copies peak feature slices before attaching `comparison_score` so
#' `peaks_prelist` is never mutated in place.
#'
#' @keywords internal
#' @noRd
score_peak_features <- function(ms_data, peaks_prelist, intensity_threshold) {
  message("extracting ms chromatograms (longest step)")
  n_groups <- length(peaks_prelist$list_df_features_with_peaks_long)
  list_ms_chromatograms <- extract_ms_progress(
    xs = seq_len(n_groups),
    ms_data = ms_data,
    rts = peaks_prelist$list_rtr,
    mzs = peaks_prelist$list_mzr,
    intensity_threshold = intensity_threshold
  )

  message("comparing peaks")
  list_comparison_score <- lapply(
    seq_along(list_ms_chromatograms),
    compare_peaks,
    list_ms_peaks = list_ms_chromatograms,
    peaks_prelist = peaks_prelist
  )

  message("summarizing comparison scores")
  message(
    "there are ",
    sum(lengths(list_comparison_score)),
    " scores calculated"
  )

  message("selecting features with peaks")
  list_df_features_with_scores <- Map(
    function(df, score) {
      out <- data.table::copy(df)
      out[, comparison_score := unlist(score, use.names = FALSE)]
      out
    },
    peaks_prelist$list_df_features_with_peaks_long,
    list_comparison_score
  )

  if (length(list_df_features_with_scores) == 0L) {
    df_features_with_peaks <- data.table::copy(
      peaks_prelist$df_features_without_peaks[0L, ]
    )
    df_features_with_peaks[, comparison_score := numeric(0)]
  } else {
    df_features_with_peaks <- data.table::rbindlist(
      list_df_features_with_scores,
      use.names = TRUE,
      fill = TRUE
    )
  }

  without_dt <- data.table::copy(peaks_prelist$df_features_without_peaks)
  without_dt[, comparison_score := NA_real_]

  message("final aesthetics")
  list(
    features_informed = format_scored_features(df_features_with_peaks),
    features_not_informed = format_scored_features(without_dt)
  )
}

#' Export peak-informed and non-informed feature tables to TSV files
#'
#' @keywords internal
#' @noRd
export_scored_features <- function(
  features_informed,
  features_not_informed,
  name,
  detector,
  export_dir
) {
  if (is.null(export_dir)) {
    return(invisible(NULL))
  }
  message("checking export directory")
  check_export_dir(export_dir)
  message("exporting")
  base_stem <- sub("\\.[^.]+$", "", name)
  data.table::fwrite(
    features_informed,
    file = file.path(
      export_dir,
      paste0(base_stem, "_featuresInformed_", detector, ".tsv")
    ),
    sep = "\t"
  )
  data.table::fwrite(
    features_not_informed,
    file = file.path(
      export_dir,
      paste0(base_stem, "_featuresNotInformed_", detector, ".tsv")
    ),
    sep = "\t"
  )
  invisible(NULL)
}

#' Compare MS extracted ion chromatograms against detector peaks
#'
#' Extracts MS1 ion chromatograms (XICs) for all features falling within
#' detected and trapezoidally integrated chromatographic peaks (e.g., CAD, PDA,
#' or BPI), computes window-preserving interpolated Pearson correlation
#' similarity scores between each feature's XIC profile and the corresponding
#' detector peak profile, and optionally exports both peak-informed and
#' non-informed feature tables as TSV files.
#'
#' @export
#'
#' @inheritParams check_peaks_integration
#' @param type Chromatogram processing stage: `"original"`, `"baselined"`, or
#'   `"improved"`. Default is `"baselined"`.
#' @param export_dir Directory where the output `.tsv` files are written, or
#'   `NULL` to skip writing files. Default is `"data/interim/peaks"`.
#' @param polarity MS1 scans to use: `"pos"` or `"neg"`. Required for
#'   polarity-switching files, `NULL` otherwise. Default is `NULL`.
#' @param intensity_threshold Detector points and MS1 scans below this fraction
#'   of the min-max scaled peak or XIC count as zero in the correlation. Default
#'   is `0.1`.
#'
#' @return Invisibly returns a named list with two `data.table` elements:
#'   `features_informed` and `features_not_informed`.
#'
#' @concept EDAM:operation_3215 Peak detection
#' @concept EDAM:operation_3628 Chromatographic alignment
#' @concept EDAM:operation_3799 Quantification
#' @concept EDAM:data_2536 Mass spectrometry data
#' @concept EDAM:topic_3172 Metabolomics
#'
#' @examples
#' \donttest{
#' tmp <- tempdir()
#' process_compare_peaks(show_example = TRUE, export_dir = tmp)
#' }
process_compare_peaks <- function(
  file = NULL,
  features = NULL,
  type = "baselined",
  detector = "cad",
  headers = .default_headers(),
  export_dir = "data/interim/peaks",
  show_example = FALSE,
  fourier_components = 0.01,
  frequency = 1,
  min_area = 0.005,
  min_intensity = 1E4,
  resample = 1,
  shift = 0.05,
  time_min = 0.5,
  time_max = 32.5,
  polarity = NULL,
  intensity_floor = 0.001,
  k2 = 250,
  k4 = 1250000,
  sigma = 0.05,
  smoothing_width = 8,
  baseline_method = "peakDetection",
  sd_max = 50,
  max_iter = 1000,
  noise_threshold = 0.001,
  fit = "egh",
  intensity_threshold = 0.1,
  improve_signal = TRUE
) {
  prep <- prepare_detector_stage(
    file = file,
    detector = detector,
    stage = type,
    headers = headers,
    show_example = show_example,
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
    improve_signal = improve_signal
  )
  detector <- prep$detector
  name <- prep$name

  message("loading MS data")
  ms_data <- load_ms_data(
    file,
    show_example = show_example,
    polarity = polarity
  )

  peaks_prelist <- detect_and_align_peaks(
    features = features,
    name = name,
    min_intensity = min_intensity,
    detector = detector,
    stage = prep$stage,
    show_example = show_example,
    min_area = min_area,
    shift = shift,
    sd_max = sd_max,
    max_iter = max_iter,
    noise_threshold = noise_threshold,
    fit = fit,
    intensity_threshold = intensity_threshold
  )

  message("processing ", detector, " peaks")
  scored <- score_peak_features(
    ms_data = ms_data,
    peaks_prelist = peaks_prelist,
    intensity_threshold = intensity_threshold
  )

  export_scored_features(
    features_informed = scored$features_informed,
    features_not_informed = scored$features_not_informed,
    name = name,
    detector = detector,
    export_dir = export_dir
  )

  invisible(scored)
}
