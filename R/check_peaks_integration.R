#' Plot chromatogram with detected peak apexes and integration bounds
#'
#' @param df1 Chromatogram `data.table` with `rtime` and `intensity`.
#' @param df2 Peaks `data.table` with `rt_apex`, `peak_max`, `rt_min`, `rt_max`.
#' @param fun Approximating function mapping retention time to normalized signal
#'   intensity.
#'
#' @return A `plotly` object.
#' @keywords internal
#' @noRd
plot_peak_detection <- function(df1, df2, fun) {
  plotly::plot_ly(df1) |>
    plotly::add_trace(
      data = df1,
      x = ~rtime,
      y = ~intensity,
      type = "scatter",
      mode = "lines",
      name = "signal",
      line = list(color = "#1f78b4", width = 1)
    ) |>
    plotly::add_trace(
      data = df2,
      x = ~rt_apex,
      y = ~peak_max,
      yaxis = "y2",
      type = "scatter",
      mode = "markers",
      marker = list(color = "#ff7f00", symbol = "star"),
      name = "detected maximum",
      line = list(color = "#1f78b4", width = 0)
    ) |>
    plotly::add_trace(
      data = df2,
      x = ~rt_min,
      y = ~ fun(rt_min),
      yaxis = "y2",
      type = "scatter",
      mode = "markers",
      marker = list(color = "#33a02c", symbol = "triangle-right"),
      name = "detected minimum (start)",
      line = list(color = "#1f78b4", width = 0)
    ) |>
    plotly::add_trace(
      data = df2,
      x = ~rt_max,
      y = ~ fun(rt_max),
      yaxis = "y2",
      type = "scatter",
      mode = "markers",
      marker = list(color = "#33a02c", symbol = "triangle-left"),
      name = "detected minimum (end)",
      line = list(color = "#1f78b4", width = 0)
    ) |>
    plotly::layout(
      yaxis = list(
        title = "Normalized Intensity",
        zeroline = TRUE,
        showline = FALSE,
        showticklabels = FALSE,
        showgrid = FALSE
      ),
      yaxis2 = list(
        title = "",
        zeroline = FALSE,
        showline = FALSE,
        showticklabels = FALSE,
        showgrid = FALSE,
        overlaying = "y",
        side = "right"
      ),
      xaxis = list(
        title = "Time [min]",
        showticklabels = FALSE,
        showgrid = FALSE
      ),
      showlegend = FALSE
    )
}

#' Check chromatographic peak detection and integration bounds
#'
#' Detects, fits (via Exponential-Gaussian Hybrid or Gaussian nonlinear least
#' squares), and trapezoidally integrates peaks in a detector chromatogram (CAD,
#' BPI, or PDA), links them to MS features, and returns an interactive `plotly`
#' visualization showing the signal, detected peak maxima, and start/end
#' integration bounds.
#'
#' @export
#'
#' @param file Path to the `.mzML` file (unused when `show_example = TRUE`).
#' @param features Path to the mzmine feature table `.csv` (unused when
#'   `show_example = TRUE`).
#' @param detector Detector trace: `"cad"`, `"bpi"`, or `"pda"`. Default is
#'   `"cad"`.
#' @param chromatogram Chromatogram processing stage: `"original"`,
#'   `"improved"`, or `"baselined"`. Default is `"baselined"`.
#' @param headers Named character vector mapping detector types (`"bpi"`,
#'   `"pda"`, `"cad"`) to `.mzML` chromatogram IDs.
#' @param min_area Peaks whose integral is below this fraction of the summed
#'   integral of all detected peaks are discarded. Default is `0.005`.
#' @param min_intensity Features whose maximum intensity in the sample
#'   (`intensity_range:max`) is below this value are discarded. Default is
#'   `1e4`.
#' @param shift Detector-to-MS retention time offset, in minutes: detector time
#'   `t` corresponds to MS time `t + shift`. Applied to both the
#'   feature-to-peak overlap join (`[rt_min + shift, rt_max + shift]`) and the
#'   MS1 XIC extraction window. Default is `0.05`.
#' @param show_example Logical; use the bundled example data. Default is
#'   `FALSE`.
#' @param fourier_components Low-pass cutoff `c`, as a fraction of the length
#'   of the reflection-padded trace: frequency bin `f` is weighted by
#'   `1 / (1 + (f / (2 n c))^8)`. Values `>= 0.5` disable filtering. Default is
#'   `0.01`.
#' @param time_min Lower retention time bound, in minutes. Default is `0.5`.
#' @param time_max Upper retention time bound, in minutes. Default is `32.5`.
#' @param frequency Sampling frequency, in Hz, of the grid onto which the trace
#'   is resampled before sharpening; the grid step is
#'   `1 / (60 * frequency * resample)` min. Default is `1`.
#' @param resample Multiplier of `frequency` for the resampling grid. Default
#'   is `1`.
#' @param intensity_floor When the trace minimum is `<= 0`, the trace is
#'   offset by `abs(min) + intensity_floor` before filtering; baseline
#'   correction removes the offset. Default is `0.001`.
#' @param k2 Divisor of the second-derivative term in the sharpened trace
#'   `y - (sigma / k2) y'' + (sigma / k4) y''''`, derivatives taken with
#'   respect to retention time in minutes. Default is `250`.
#' @param k4 Divisor of the fourth-derivative term (see `k2`). Default is
#'   `1250000`.
#' @param sigma Dimensionless weight of both derivative terms (see `k2`).
#'   Default is `0.05`.
#' @param smoothing_width Width, in grid samples, of the centered running mean
#'   applied before and after each differentiation. Default is `8`.
#' @param baseline_method Baseline correction method passed to
#'   [baseline::baseline()]. Default is `"peakDetection"`.
#' @param sd_max Peaks whose fitted standard deviation exceeds this many grid
#'   samples are discarded. Default is `50`.
#' @param max_iter Maximum [stats::nlminb()] iterations per peak fit; `0` keeps
#'   the analytical initial estimates. Default is `1000`.
#' @param noise_threshold Peak apexes with intensity `<=` this value, in units
#'   of the selected trace, are discarded. Default is `0.001`.
#' @param fit Peak model: `"egh"` (exponential-Gaussian hybrid), `"gaussian"`,
#'   or `"raw"` (no fit; FWHM from half-height crossings). Default is
#'   `"egh"`.
#' @param intensity_threshold Detector points below this fraction of the
#'   min-max scaled peak are dropped before correlation. Default is `0.1`.
#' @param improve_signal Logical; apply filtering, resampling, and sharpening.
#'   When `FALSE`, the trace is only cropped to `[time_min, time_max]`.
#'   Default is `TRUE`.
#'
#' @return A `plotly` htmlwidget showing the chromatogram and detected peak
#'   boundaries.
#'
#' @concept EDAM:operation_3215 Peak detection
#' @concept EDAM:operation_3203 Chromatogram visualisation
#' @concept EDAM:topic_3172 Metabolomics
#'
#' @examples
#' check_peaks_integration(show_example = TRUE)
check_peaks_integration <- function(
  file = NULL,
  features = NULL,
  detector = "cad",
  chromatogram = "baselined",
  headers = c(
    "bpi" = "BasePeak_0",
    "pda" = "PDA#1_TotalAbsorbance_0",
    "cad" = "UV#1_CAD_1_0"
  ),
  min_area = 0.005,
  min_intensity = 1E4,
  shift = 0.05,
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
    stage = chromatogram,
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
  chromatograms_list <- prep$chromatograms_list
  df_long_sel <- prep$stage$df_long

  peaks <- detect_and_align_peaks(
    features = features,
    name = prep$name,
    min_intensity = min_intensity,
    detector = prep$detector,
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

  chromatogram_normalized <- if (chromatogram == "original") {
    orig_dt <- chromatograms_list$chromatograms_original_long
    if (nrow(orig_dt) > 20L) {
      orig_dt <- orig_dt[seq_len(nrow(orig_dt)) %% 10L == 1L]
    }
    max_orig <- max(orig_dt$intensity, na.rm = TRUE)
    if (is.finite(max_orig) && max_orig > 0) {
      orig_dt[, intensity := intensity / max_orig]
    }
    orig_dt
  } else {
    df_long_sel
  }

  peaks_normalized <- if (length(peaks$list_df_features_with_peaks_long) > 0L) {
    data.table::rbindlist(
      peaks$list_df_features_with_peaks_long,
      use.names = TRUE,
      fill = TRUE
    )
  } else {
    data.table::data.table(
      rt_apex = numeric(0),
      peak_max = numeric(0),
      rt_min = numeric(0),
      rt_max = numeric(0),
      intensity = numeric(0),
      intensity_max = numeric(0)
    )
  }
  if (nrow(peaks_normalized) > 0L) {
    max_imax <- max(peaks_normalized$intensity_max, na.rm = TRUE)
    max_pmax <- max(peaks_normalized$peak_max, na.rm = TRUE)
    if (is.finite(max_imax) && max_imax > 0) {
      peaks_normalized[, intensity := intensity_max / max_imax]
    } else {
      peaks_normalized[, intensity := intensity_max]
    }
    if (is.finite(max_pmax) && max_pmax > 0) {
      peaks_normalized[, peak_max := peak_max / max_pmax]
    }
  }

  fin_norm <- is.finite(chromatogram_normalized$rtime) &
    is.finite(chromatogram_normalized$intensity)
  approx_f <- if (
    length(unique(chromatogram_normalized$rtime[fin_norm])) >= 2L
  ) {
    stats::approxfun(
      x = chromatogram_normalized$rtime[fin_norm],
      y = chromatogram_normalized$intensity[fin_norm],
      rule = 2
    )
  } else {
    function(x) rep(NA_real_, length(x))
  }

  plot_peak_detection(
    df1 = chromatogram_normalized,
    df2 = peaks_normalized,
    fun = approx_f
  )
}
