#' Add a chromatogram trace to a plotly figure
#'
#' @param plot A `plotly` object.
#' @param chromato Data frame / `data.table` with `rtime` and `intensity`.
#' @param shift Detector-to-MS retention time offset, in minutes, added to
#'   `rtime`.
#' @param normalize_time Logical; normalize time to `[0, 1]`.
#' @param normalize_intensity Logical; normalize intensity to `[0, 1]`.
#' @param name Trace display name.
#' @param color Line color hex code.
#' @param polarity Either `"pos"` or `"neg"`.
#'
#' @return Updated `plotly` object.
#' @keywords internal
#' @noRd
add_chromato_line <- function(
  plot,
  chromato,
  shift = 0,
  normalize_time = FALSE,
  normalize_intensity = TRUE,
  name,
  color,
  polarity = "pos"
) {
  norm_df <- normalize_chromatograms_list(
    chromato,
    shift = shift,
    normalize_intensity = normalize_intensity,
    normalize_time = normalize_time
  )
  if (polarity == "neg") {
    norm_df$intensity <- -1 * norm_df$intensity
  }
  plotly::add_lines(
    plot,
    data = norm_df,
    x = ~rtime,
    y = ~intensity,
    name = name,
    line = list(width = 1, color = color)
  )
}

#' Build interactive multi-detector chromatogram comparison plot
#'
#' @param chromatograms Character vector of chromatogram keys to display.
#' @param chromatograms_list Named list of processed chromatogram tables.
#' @param normalize_time Logical; normalize retention time to `[0, 1]`.
#' @param normalize_intensity Logical; normalize intensity to `[0, 1]`.
#' @param shift_cad CAD retention time shift in minutes.
#' @param shift_pda PDA retention time shift in minutes.
#' @param type Either `"improved"` or `"baselined"`.
#'
#' @return A `plotly` object.
#' @keywords internal
#' @noRd
check_chromatograms <- function(
  chromatograms = c("bpi_pos", "cad_pos", "pda_pos"),
  chromatograms_list,
  normalize_time = FALSE,
  normalize_intensity = TRUE,
  shift_cad = 0,
  shift_pda = 0,
  type = "improved"
) {
  valid_chroms <- c(
    "bpi_pos",
    "cad_pos",
    "pda_pos",
    "bpi_neg",
    "cad_neg",
    "pda_neg"
  )
  if (!all(chromatograms %in% valid_chroms)) {
    stop(
      "chromatograms must be in 'bpi_pos', 'bpi_neg', ",
      "'cad_pos', 'cad_neg', 'pda_pos', 'pda_neg'",
      call. = FALSE
    )
  }
  stopifnot(
    "type must be one of 'improved' or 'baselined'" = type %in%
      c("improved", "baselined")
  )

  specs <- list(
    cad_pos = list(
      key = paste0("chromatogram_cad_pos_", type),
      shift = shift_cad,
      name = "<b> CAD </b>",
      color = "#e31a1c",
      polarity = "pos"
    ),
    cad_neg = list(
      key = paste0("chromatogram_cad_neg_", type),
      shift = shift_cad,
      name = "<b> CAD (Neg)</b>",
      color = "#fb9a99",
      polarity = "neg"
    ),
    pda_pos = list(
      key = paste0("chromatogram_pda_pos_", type),
      shift = shift_pda,
      name = "<b> PDA </b>",
      color = "#33a02c",
      polarity = "pos"
    ),
    pda_neg = list(
      key = paste0("chromatogram_pda_neg_", type),
      shift = shift_pda,
      name = "<b> PDA (Neg) </b>",
      color = "#b2df8a",
      polarity = "neg"
    ),
    bpi_pos = list(
      key = paste0("chromatogram_bpi_pos_", type),
      shift = 0,
      name = "<b> MS Pos </b>",
      color = "#1f78b4",
      polarity = "pos"
    ),
    bpi_neg = list(
      key = paste0("chromatogram_bpi_neg_", type),
      shift = 0,
      name = "<b> MS Neg </b>",
      color = "#a6cee3",
      polarity = "neg"
    )
  )

  plot <- plotly::plot_ly()
  for (nm in names(specs)) {
    if (nm %in% chromatograms) {
      sp <- specs[[nm]]
      chrom_data <- chromatograms_list[[sp$key]]
      if (!is.null(chrom_data)) {
        plot <- add_chromato_line(
          plot = plot,
          chromato = chrom_data,
          shift = sp$shift,
          normalize_time = normalize_time,
          normalize_intensity = normalize_intensity,
          name = sp$name,
          color = sp$color,
          polarity = sp$polarity
        )
      }
    }
  }

  plotly::layout(
    plot,
    xaxis = list(
      title = if (normalize_time) {
        "<b> Normalized Time </b>"
      } else {
        "<b> Time [minutes] </b>"
      }
    ),
    yaxis = list(
      title = if (normalize_intensity) {
        "<b> Normalized Intensity </b>"
      } else {
        "<b> Intensity </b>"
      }
    )
  )
}

#' Validate retention-time shift and window arguments for alignment check
#'
#' @keywords internal
#' @noRd
validate_alignment_args <- function(
  type,
  cad_shift,
  pda_shift,
  time_min,
  time_max
) {
  type <- match.arg(type, c("baselined", "improved"))
  validate_shift_arg <- function(val, nm) {
    if (!is.null(val) && !identical(val, "auto")) {
      validate_scalar_numeric(val, nm)
    }
    invisible(val)
  }
  validate_shift_arg(cad_shift, "cad_shift")
  validate_shift_arg(pda_shift, "pda_shift")
  validate_scalar_numeric(time_min, "time_min")
  validate_scalar_numeric(time_max, "time_max", allow_inf = TRUE)
  if (time_min > time_max) {
    stop("`time_min` must be <= `time_max`.", call. = FALSE)
  }
  type
}

#' Improve, normalize, and baseline-correct a single detector trace
#'
#' @keywords internal
#' @noRd
process_alignment_trace <- function(
  chromatogram_df,
  time_min,
  time_max,
  fourier_components,
  frequency,
  resample,
  intensity_floor,
  k2,
  k4,
  sigma,
  smoothing_width,
  baseline_method,
  improve_signal,
  normalize_intensity,
  normalize_time
) {
  improved <- if (improve_signal) {
    improve_signal(
      chromatogram_df,
      time_min = time_min,
      time_max = time_max,
      fourier_components = fourier_components,
      frequency = frequency,
      resample = resample,
      intensity_floor = intensity_floor,
      k2 = k2,
      k4 = k4,
      sigma = sigma,
      smoothing_width = smoothing_width
    )
  } else {
    sel <- chromatogram_df$rtime >= time_min &
      chromatogram_df$rtime <= time_max
    data.frame(
      rtime = chromatogram_df$rtime[sel],
      intensity = chromatogram_df$intensity[sel]
    )
  }

  improved_for_bl <- normalize_chromatograms_list(
    improved,
    normalize_intensity = normalize_intensity,
    normalize_time = FALSE
  )
  baselined_raw <- baseline_chromatogram(
    improved_for_bl,
    method = baseline_method
  )
  improved_normalized <- if (normalize_time) {
    normalize_chromatograms_list(
      improved_for_bl,
      normalize_intensity = FALSE,
      normalize_time = TRUE
    )
  } else {
    improved_for_bl
  }
  baselined <- normalize_chromatograms_list(
    baselined_raw,
    normalize_intensity = normalize_intensity,
    normalize_time = normalize_time
  )
  list(improved = improved_normalized, baselined = baselined)
}

#' Check multi-detector chromatogram alignment
#'
#' Visualizes and aligns BPI, CAD, and PDA chromatograms across positive and/or
#' negative ionization runs after optional Fourier noise filtering, peak
#' sharpening, and baseline correction.
#'
#' @export
#'
#' @inheritParams check_peaks_integration
#' @param file_negative Path to negative-mode `.mzML` file (optional).
#' @param file_positive Path to positive-mode `.mzML` file (optional).
#' @param cad_shift CAD retention time shift in minutes, or `"auto"` / `NULL`
#'   to estimate the optimal shift via FFT cross-correlation against the MS BPI
#'   trace. Default is `0.05`.
#' @param pda_shift PDA retention time shift in minutes, or `"auto"` / `NULL`
#'   to estimate the optimal shift via FFT cross-correlation against the MS BPI
#'   trace. Default is `0.1`.
#' @param chromatograms Character vector of chromatograms to plot. Default is
#'   `c("bpi_pos", "cad_pos", "pda_pos")`.
#' @param type Type of chromatogram to display: `"baselined"` or `"improved"`.
#'   Default is `"baselined"`.
#' @param normalize_intensity Logical; normalize intensity to `[0, 1]`. Default
#'   is `TRUE`.
#' @param normalize_time Logical; normalize time to `[0, 1]`. Default is
#'   `FALSE`.
#'
#' @return A `plotly` htmlwidget displaying the aligned chromatograms.
#'
#' @concept EDAM:operation_3628 Chromatographic alignment
#' @concept EDAM:operation_3203 Chromatogram visualisation
#' @concept EDAM:topic_3172 Metabolomics
#'
#' @examples
#' check_chromatograms_alignment(show_example = TRUE)
check_chromatograms_alignment <- function(
  file_negative = NULL,
  file_positive = NULL,
  time_min = 0.5,
  time_max = 32.5,
  cad_shift = 0.05,
  pda_shift = 0.1,
  fourier_components = 0.01,
  frequency = 1,
  resample = 1,
  chromatograms = c("bpi_pos", "cad_pos", "pda_pos"),
  headers = c(
    "bpi" = "BasePeak_0",
    "pda" = "PDA#1_TotalAbsorbance_0",
    "cad" = "UV#1_CAD_1_0"
  ),
  type = "baselined",
  normalize_intensity = TRUE,
  normalize_time = FALSE,
  show_example = FALSE,
  intensity_floor = 0.001,
  k2 = 250,
  k4 = 1250000,
  sigma = 0.05,
  smoothing_width = 8,
  baseline_method = "peakDetection",
  improve_signal = TRUE
) {
  type <- validate_alignment_args(
    type = type,
    cad_shift = cad_shift,
    pda_shift = pda_shift,
    time_min = time_min,
    time_max = time_max
  )

  chromatograms_list <- list()
  detectors <- c("bpi", "cad", "pda")
  polarity_files <- list(pos = file_positive, neg = file_negative)

  for (pol in names(polarity_files)) {
    fpath <- polarity_files[[pol]]
    requested_dets <- detectors[
      paste0(detectors, "_", pol) %in% chromatograms
    ]
    if (length(requested_dets) > 0L && (!is.null(fpath) || show_example)) {
      chrom_data <- if (show_example) {
        load_chromatograms(
          show_example = TRUE,
          headers = headers,
          example_polarity = pol
        )
      } else {
        load_chromatograms(fpath, headers = headers)
      }

      for (det in requested_dets) {
        chrom_df <- extract_chromatogram(
          chrom_data,
          type = det,
          headers = headers
        )
        res <- process_alignment_trace(
          chrom_df,
          time_min = time_min,
          time_max = time_max,
          fourier_components = fourier_components,
          frequency = frequency,
          resample = resample,
          intensity_floor = intensity_floor,
          k2 = k2,
          k4 = k4,
          sigma = sigma,
          smoothing_width = smoothing_width,
          baseline_method = baseline_method,
          improve_signal = improve_signal,
          normalize_intensity = normalize_intensity,
          normalize_time = FALSE
        )
        prefix <- paste0("chromatogram_", det, "_", pol, "_")
        chromatograms_list[[paste0(prefix, "improved")]] <- res$improved
        chromatograms_list[[paste0(prefix, "baselined")]] <- res$baselined
      }
    }
  }

  pick_trace <- function(det) {
    trace <- chromatograms_list[[paste0("chromatogram_", det, "_pos_", type)]]
    if (is.null(trace)) {
      trace <- chromatograms_list[[paste0("chromatogram_", det, "_neg_", type)]]
    }
    trace
  }
  resolve_shift <- function(shift_val, det) {
    if (is.null(shift_val) || identical(shift_val, "auto")) {
      tgt <- pick_trace(det)
      if (!is.null(ref_bpi) && !is.null(tgt)) {
        estimate_rt_shift(ref_bpi, tgt)
      } else {
        0
      }
    } else {
      shift_val
    }
  }

  ref_bpi <- pick_trace("bpi")
  cad_shift <- resolve_shift(cad_shift, "cad")
  pda_shift <- resolve_shift(pda_shift, "pda")

  check_chromatograms(
    chromatograms = chromatograms,
    chromatograms_list = chromatograms_list,
    normalize_time = normalize_time,
    normalize_intensity = normalize_intensity,
    shift_cad = cad_shift,
    shift_pda = pda_shift,
    type = type
  )
}
