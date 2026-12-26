#' Build major, minor, and combined chemical hierarchies for treemaps
#'
#' @keywords internal
#' @noRd
build_pseudo_hierarchies <- function(
  compared_peaks_list,
  detector,
  target_mode
) {
  hierarchies <- list()

  maj_dt <- data.table::copy(compared_peaks_list$peaks_maj_precor_taxo_cor)
  maj_dt[, `:=`(id = "peaks_maj", sample = "peaks_maj", species = "peaks_maj")]
  hierarchies$peaks_maj <- prepare_hierarchy(
    dataframe = unique(maj_dt),
    type = "analysis",
    detector = detector,
    confident_only = TRUE
  )

  min_dt <- data.table::copy(
    compared_peaks_list$peaks_min_precor_taxo_cor[mode == target_mode]
  )
  min_dt[, `:=`(
    id = "peaks_min",
    sample = "peaks_min",
    species = "peaks_min"
  )]
  min_dedup <- intersect(
    c(
      "mode",
      "feature_id",
      "inchikey_2D",
      "best_candidate_1",
      "best_candidate_2",
      "best_candidate_3"
    ),
    names(min_dt)
  )
  min_dt_clean <- no_other(unique(min_dt, by = min_dedup))
  min_dt_clean[, intensity := 1]
  hierarchies$peaks_min <- prepare_hierarchy(
    dataframe = min_dt_clean,
    type = "analysis",
    detector = "ms"
  )

  h_special <- data.table::rbindlist(
    list(hierarchies$peaks_maj, hierarchies$peaks_min),
    use.names = TRUE,
    fill = TRUE
  )
  if (nrow(h_special) > 0L) {
    data.table::setorder(h_special, sample, na.last = TRUE)
  }
  hierarchies$special <- h_special
  hierarchies
}

#' Generate annotated pseudochromatograms and chemical class treemaps
#'
#' Combines preprocessed detector chromatograms, peak-correlated MS features,
#' and TIMA structural annotations to produce a suite of annotated
#' pseudochromatograms (colored by chemical pathway/superclass and closest
#' taxonomic occurrence) and interactive chemical hierarchy treemaps.
#'
#' A peak's area is split equally among the features kept for it. Annotations
#' with a final score below `min_confidence`, or with different structures
#' tied at the top rank, are labeled not confident and left out of the
#' confident views. In the unique-structure pseudochromatograms, features
#' sharing a structure within the same detector peak are summed into one bar,
#' whereas minor features outside any detector peak (`peak_id = NA`) remain
#' separate at their own retention times. Minor views exclude features already
#' assigned to a major detector peak and collapse excluded features
#' overlapping multiple detector peaks to their best-correlating peak, so each
#' feature is counted at most once.
#'
#' @export
#'
#' @inheritParams check_peaks_integration
#' @param annotations Path to TIMA annotations `.tsv` file (optional when
#'   `show_example = TRUE`).
#' @param features_informed Path to peak-informed features `.tsv` file
#'   (optional when `show_example = TRUE`).
#' @param features_not_informed Path to non-informed features `.tsv` file
#'   (optional when `show_example = TRUE`).
#' @param min_confidence Minimum final annotation confidence score. Default is
#'   `0.4`.
#' @param min_similarity_prefilter Minimum correlation score for pre-filtering.
#'   Default is `0.6`. Has an effect only above `min_similarity_filter`.
#' @param min_similarity_filter Minimum correlation score for final filtering.
#'   Features reported in `organism` take precedence among those reaching it.
#'   Default is `0.8`.
#' @param mode Ionization mode: `"pos"` or `"neg"`. Default is `"pos"`.
#' @param organism Investigated organism scientific name for taxonomic
#'   prioritization. Default is `"Swertia chirayita"`.
#' @param taxonomic_tiers Increasing lower bounds of the TIMA biological score
#'   for the "Already reported in" tiers, named `Kingdom`, `Family`, `Genus`,
#'   and `Species`. The default matches the default TIMA weights; set it to
#'   the weights of the TIMA run that produced `annotations`. Default is
#'   `c(Kingdom = 0.2, Family = 0.6, Genus = 0.8, Species = 0.9)`.
#' @param correct_acn Logical; apply empirical acetonitrile gradient response
#'   correction to CAD peak areas via the internal `predict_response()` model.
#'   Its default empirical coefficients are unverified: below about 71% ACN
#'   they would make the corrected response decrease with peak area, so those
#'   peaks get `NA` areas with a warning. Default is `FALSE`.
#' @param acn_time Numeric; gradient time in minutes to reach 100% acetonitrile
#'   when `correct_acn = TRUE`. Default is `30.5`.
#' @param dvol Numeric; dwell time offset in minutes when `correct_acn = TRUE`.
#'   Default is `0.5`.
#'
#' @return A named list with three elements:
#'   - `plots_1`: Named list of 8 `ggplot` pseudochromatograms.
#'   - `plots_2`: Named list of 2 interactive `plotly` signal-based sunbursts.
#'   - `treemaps`: Named list of interactive `plotly` treemap widgets.
#'
#' @concept EDAM:operation_3203 Chromatogram visualisation
#' @concept EDAM:operation_2942 Treemap visualisation
#' @concept EDAM:operation_3803 Natural product identification
#' @concept EDAM:topic_3172 Metabolomics
#' @concept EDAM:topic_0154 Small molecules
#'
#' @examples
#' \donttest{
#' generate_pseudochromatograms(show_example = TRUE)
#' }
generate_pseudochromatograms <- function(
  annotations = NULL,
  features_informed = NULL,
  features_not_informed = NULL,
  file = NULL,
  headers = .default_headers(),
  detector = "cad",
  show_example = FALSE,
  min_confidence = 0.4,
  min_similarity_prefilter = 0.6,
  min_similarity_filter = 0.8,
  mode = "pos",
  organism = "Swertia chirayita",
  taxonomic_tiers = c(Kingdom = 0.2, Family = 0.6, Genus = 0.8, Species = 0.9),
  fourier_components = 0.01,
  frequency = 1,
  resample = 1,
  time_min = 0.5,
  time_max = 32.5,
  intensity_floor = 0.001,
  k2 = 250,
  k4 = 1250000,
  sigma = 0.05,
  smoothing_width = 8,
  baseline_method = "peakDetection",
  improve_signal = TRUE,
  correct_acn = FALSE,
  acn_time = 30.5,
  dvol = 0.5
) {
  target_mode <- match.arg(mode, c("pos", "neg"))

  message("loading annotations")
  annotation_table <- load_annotations(
    annotations,
    show_example = show_example,
    mode = target_mode
  )

  prep <- prepare_detector_stage(
    file = file,
    detector = detector,
    stage = "baselined",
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
    improve_signal = improve_signal,
    example_polarity = target_mode
  )
  detector <- prep$detector
  chromatograms_list <- prep$chromatograms_list

  message("keeping only best candidates above desired threshold")
  candidates_confident <- keep_best_candidates(annotation_table)
  candidates_confident[, `:=`(
    species = organism,
    feature_id = as_numeric_clean(feature_id)
  )]
  candidates_confident <- make_confident(
    candidates_confident,
    score = min_confidence
  )

  message("loading compared peaks")
  compared_peaks_list <- prepare_comparison(
    features_informed = features_informed,
    features_not_informed = features_not_informed,
    candidates_confident = candidates_confident,
    min_similarity_prefilter = min_similarity_prefilter,
    min_similarity_filter = min_similarity_filter,
    mode = target_mode,
    show_example = show_example,
    correct_acn = correct_acn,
    acn_time = acn_time,
    dvol = dvol,
    organism = organism
  )

  plots_1 <- plot_results_1(
    list = compared_peaks_list,
    chromatogram = chromatograms_list$chromatograms_baselined_long,
    mode = target_mode,
    time_min = time_min,
    time_max = time_max,
    taxonomic_tiers = taxonomic_tiers
  )

  plots_2 <- plot_results_2(list = compared_peaks_list)

  hierarchies <- build_pseudo_hierarchies(
    compared_peaks_list = compared_peaks_list,
    detector = detector,
    target_mode = target_mode
  )

  treemaps <- treemaps_progress(
    xs = names(hierarchies),
    hierarchies = hierarchies,
    show_title = FALSE
  )

  list(
    plots_1 = plots_1,
    plots_2 = plots_2,
    treemaps = treemaps
  )
}
