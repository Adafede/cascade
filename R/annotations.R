#' Evaluate quadratic acetonitrile response polynomial
#'
#' @param acn_eluent Numeric vector of acetonitrile percentage in eluent.
#' @param q1 Quadratic coefficient.
#' @param q2 Linear coefficient.
#' @param q3 Intercept coefficient.
#'
#' @return Numeric vector of polynomial values.
#' @keywords internal
#' @noRd
p_acn_i <- function(acn_eluent, q1, q2, q3) {
  q1 * acn_eluent^2 + q2 * acn_eluent + q3
}

#' Predict acetonitrile-corrected CAD response from peak area
#'
#' Applies the inverse quadratic calibration model to correct Charged Aerosol
#' Detector (CAD) peak areas for the mobile-phase acetonitrile percentage at
#' elution. With the default calibration polynomial, the denominator
#' `2 * p_acn_1 + p_acn_2` crosses zero near `acn = 70.9%` (calibrated mobile
#' phase domain); inputs near that pole produce a warning and `NA_real_`.
#'
#' @param acn Numeric vector of acetonitrile percentages (default `100`).
#' @param peak_area Numeric vector of raw peak areas.
#' @param p1q1,p1q2,p1q3 Quadratic coefficients for parameter 1.
#' @param p2q1,p2q2,p2q3 Quadratic coefficients for parameter 2.
#' @param p3q1,p3q2,p3q3 Quadratic coefficients for parameter 3.
#'
#' @return Numeric vector of corrected responses (concentrations).
#' @keywords internal
#' @noRd
predict_response <- function(
  acn = 100,
  peak_area,
  p1q1 = 0.00001,
  p1q2 = -0.0006,
  p1q3 = -0.0778,
  p2q1 = 0.00002,
  p2q2 = -0.00022,
  p2q3 = 0.05499,
  p3q1 = -0.00017,
  p3q2 = 0.0209,
  p3q3 = 1.4041
) {
  p_acn_1 <- p_acn_i(acn_eluent = acn, q1 = p1q1, q2 = p1q2, q3 = p1q3)
  p_acn_2 <- p_acn_i(acn_eluent = acn, q1 = p2q1, q2 = p2q2, q3 = p2q3)
  p_acn_3 <- p_acn_i(acn_eluent = acn, q1 = p3q1, q2 = p3q2, q3 = p3q3)
  denom <- 2 * p_acn_1 + p_acn_2

  pos_area <- !is.na(peak_area) & peak_area > 0
  singular <- pos_area &
    (!is.finite(denom) | abs(denom) < .Machine$double.eps^0.5)
  out <- rep(0, length(peak_area))
  eval_ok <- pos_area & !singular
  if (any(eval_ok)) {
    pa_e <- if (length(peak_area) == 1L) peak_area else peak_area[eval_ok]
    dn_e <- if (length(denom) == 1L) denom else denom[eval_ok]
    p3_e <- if (length(p_acn_3) == 1L) p_acn_3 else p_acn_3[eval_ok]
    vals <- pa_e^(1 / dn_e) * exp(-p3_e / dn_e)
    bad_vals <- !is.finite(vals)
    if (any(bad_vals)) {
      singular[which(eval_ok)[bad_vals]] <- TRUE
      vals[bad_vals] <- NA_real_
    }
    out[eval_ok] <- vals
  }
  if (any(singular)) {
    warning(
      "ACN response model is singular or overflows (pole near 70.9% ACN); ",
      "returning NA for affected entries.",
      call. = FALSE
    )
    out[singular] <- NA_real_
  }
  out
}

#' Keep best structural candidates from TIMA annotation table
#'
#' @param df Data frame or `data.table` of annotations.
#'
#' @return A `data.table` containing the top candidate per feature with
#'   standardized chemical class columns.
#' @keywords internal
#' @noRd
keep_best_candidates <- function(df) {
  dt <- data.table::copy(data.table::as.data.table(df))
  strip_pipe_alternatives(dt)

  if (nrow(dt) > 0L && anyDuplicated(dt$feature_id) > 0L) {
    rk <- if ("rank_final" %in% names(dt)) {
      as_numeric_clean(dt$rank_final)
    } else {
      rep_len(1, nrow(dt))
    }
    sf <- -as_numeric_clean(dt$score_final)
    dt <- dt[order(as_numeric_clean(dt$feature_id), rk, sf, na.last = TRUE)]
  }

  dt[, `:=`(
    best_candidate_1 = gsub(" or .*", "", candidate_structure_tax_npc_01pat),
    best_candidate_2 = gsub(" or .*", "", candidate_structure_tax_npc_02sup),
    best_candidate_3 = gsub(" or .*", "", candidate_structure_tax_npc_03cla)
  )]

  out <- unique(
    dt[, list(
      feature_id = feature_id,
      mz = feature_mz,
      rt = feature_rt,
      smiles_2D = candidate_structure_smiles_no_stereo,
      inchikey_2D = candidate_structure_inchikey_connectivity_layer,
      molecular_formula = candidate_structure_molecular_formula,
      candidate_count_similarity_peaks_matched,
      candidate_score_similarity = candidate_score_similarity,
      score_initial = score_initial,
      score_biological = score_biological,
      score_chemical = score_chemical,
      score_final = score_final,
      best_candidate_organism = candidate_structure_organism_occurrence_closest,
      consensus_1 = feature_pred_tax_npc_01pat_val,
      consensus_2 = feature_pred_tax_npc_02sup_val,
      consensus_3 = feature_pred_tax_npc_03cla_val,
      consistency_1 = feature_pred_tax_npc_01pat_score,
      consistency_2 = feature_pred_tax_npc_02sup_score,
      consistency_3 = feature_pred_tax_npc_03cla_score,
      best_candidate_1 = best_candidate_1,
      best_candidate_2 = best_candidate_2,
      best_candidate_3 = best_candidate_3,
      mode = if ("mode" %in% names(dt)) mode else NA_character_
    )],
    by = c("feature_id", "mode")
  )

  for (col in names(out)) {
    data.table::set(out, j = col, value = y_as_na(out[[col]], ""))
  }

  na_smiles <- is.na(out$smiles_2D)
  out[na_smiles, best_candidate_1 := "notAnnotated"]
  out[na_smiles, best_candidate_2 := paste(best_candidate_1, "notAnnotated")]
  out[na_smiles, best_candidate_3 := paste(best_candidate_2, "notAnnotated")]

  has_smiles <- !na_smiles
  out[
    has_smiles & is.na(best_candidate_1),
    best_candidate_1 := "notClassified"
  ]
  out[
    has_smiles & is.na(best_candidate_2),
    best_candidate_2 := paste(best_candidate_1, "notClassified")
  ]
  out[
    has_smiles & is.na(best_candidate_3),
    best_candidate_3 := paste(best_candidate_2, "notClassified")
  ]

  out
}

#' Flag candidates below confidence score threshold
#'
#' @param df Data frame or `data.table` of candidates.
#' @param score Numeric confidence score threshold.
#'
#' @return A `data.table` with low-confidence annotations labeled
#'   `"notConfident"`.
#' @keywords internal
#' @noRd
make_confident <- function(df, score) {
  dt <- data.table::copy(data.table::as.data.table(df))
  sf <- as_numeric_clean(dt$score_final)
  na_sf <- is.na(sf)
  low_sf <- !na_sf & sf < score
  dt[
    na_sf,
    `:=`(
      best_candidate_1 = NA_character_,
      best_candidate_2 = NA_character_,
      best_candidate_3 = NA_character_
    )
  ]
  dt[
    low_sf,
    `:=`(
      best_candidate_1 = "notConfident",
      best_candidate_2 = "notConfident notConfident",
      best_candidate_3 = "notConfident notConfident notConfident"
    )
  ]
  dt
}

#' Collapse minor chemical superclasses into "Other"
#'
#' @param dataframe Data frame or `data.table`.
#' @param value Name of numeric column to sum by category (default
#'   `"peak_area"`).
#'
#' @return A `data.table` with harmonized `"Other"` subcategories.
#' @keywords internal
#' @noRd
make_other <- function(dataframe, value = "peak_area") {
  dt <- data.table::copy(data.table::as.data.table(dataframe))
  if (nrow(dt) == 0L) {
    return(dt)
  }
  if (!(value %in% names(dt))) {
    stop("Column '", value, "' not found in data.", call. = FALSE)
  }
  if (!is.character(dt$best_candidate_1)) {
    dt[, best_candidate_1 := as.character(best_candidate_1)]
  }
  if (!is.character(dt$best_candidate_2)) {
    dt[, best_candidate_2 := as.character(best_candidate_2)]
  }

  sup_totals <- dt[,
    list(new = sum(get(value), na.rm = TRUE)),
    by = c("best_candidate_1", "best_candidate_2")
  ]
  data.table::setorder(sup_totals, -new, best_candidate_2, na.last = TRUE)
  sup_totals[, row_number := seq_len(.N), by = "best_candidate_1"]
  top_4 <- sup_totals[
    row_number <= 4L,
    list(best_candidate_1, best_candidate_2)
  ]

  dt[
    !top_4,
    on = c("best_candidate_1", "best_candidate_2"),
    best_candidate_2 := "Other"
  ]
  dt
}

#' Filter out unannotated, unclassified, and low-confidence rows
#'
#' @param dataframe Data frame or `data.table`.
#'
#' @return Filtered `data.table`.
#' @keywords internal
#' @noRd
no_other <- function(dataframe) {
  dt <- data.table::as.data.table(dataframe)
  dt[!grepl("not", best_candidate_1) & !is.na(best_candidate_1)]
}

#' Deduplicate stereoisomers to 2D structures
#'
#' @param df Data frame or `data.table` of structures.
#'
#' @return A `data.table` containing unique 2D structures per taxon/reference.
#' @keywords internal
#' @noRd
make_no_stereo <- function(df) {
  message("Keeping no stereo structures only")
  dt <- data.table::copy(data.table::as.data.table(df))
  non_struct_cols <- names(dt)[!grepl("structure", names(dt))]
  dedup_cols <- intersect(
    c(
      non_struct_cols,
      "structure_smiles_2D",
      "reference_wikidata",
      "reference_doi"
    ),
    names(dt)
  )
  out <- unique(dt, by = dedup_cols)
  if ("structure_smiles_2D" %in% names(out)) {
    out[, structure_smiles_2D := NULL]
  }
  out
}

#' Filter structures to chromatographiable mass and logP range
#'
#' @param df Data frame or `data.table` of structures.
#' @param mass_min Minimum exact mass (default `50`).
#' @param mass_max Maximum exact mass (default `1500`).
#' @param logp_min Minimum XLogP (default `-1`).
#' @param logp_max Maximum XLogP (default `6`).
#'
#' @return Filtered `data.table`.
#' @keywords internal
#' @noRd
make_chromatographiable <- function(
  df,
  mass_min = 50,
  mass_max = 1500,
  logp_min = -1,
  logp_max = 6
) {
  message("Keeping chromatographiable structures only")
  dt <- data.table::as.data.table(df)
  dt[
    structure_exact_mass >= mass_min &
      structure_exact_mass <= mass_max &
      structure_xlogp >= logp_min &
      structure_xlogp <= logp_max
  ]
}

#' Match a candidate's source organism against the studied species
#'
#' @param organism Character vector of candidate source organisms (a species
#'   binomial or a genus name).
#' @param species Character vector of studied species binomials.
#'
#' @return Logical vector: `TRUE` when `organism` equals `species` or is its
#'   genus (the first word of `species`); `FALSE` when either is `NA`.
#' @keywords internal
#' @noRd
organism_matches <- function(organism, species) {
  !is.na(organism) &
    !is.na(species) &
    (organism == species | startsWith(species, paste0(organism, " ")))
}

#' Apply gradient acetonitrile correction to CAD peak areas in place
#'
#' @param dt `data.table` with `peak_rt_apex` and `peak_area`.
#' @param acn_time Gradient time in minutes to reach 100% acetonitrile.
#' @param dvol Dwell time offset in minutes.
#'
#' @return Modified `data.table` `dt`.
#' @keywords internal
#' @noRd
apply_acn_correction <- function(dt, acn_time = 30.5, dvol = 0.5) {
  if (nrow(dt) == 0L) {
    return(dt)
  }
  dt[,
    acn := 5 +
      95 / (acn_time / pmin(acn_time, pmax(0.01, peak_rt_apex - dvol - 0.5)))
  ]
  dt[, peak_area := predict_response(acn = acn, peak_area = peak_area)]
  dt[, `:=`(integral = peak_area, acn = NULL)]
  dt
}

#' Prioritize peak-feature candidates by exact species then genus match
#'
#' @param dt `data.table` of correlated peak-feature candidates.
#'
#' @return Filtered `data.table` retaining species/genus-prioritized rows.
#' @keywords internal
#' @noRd
prioritize_by_taxonomy <- function(dt) {
  out <- data.table::copy(dt)
  if (nrow(out) == 0L) {
    out[, `:=`(
      taxo = numeric(0),
      taxo_2 = numeric(0),
      sum = numeric(0),
      sum_2 = numeric(0),
      keep = character(0)
    )]
    return(out)
  }
  bco <- out$best_candidate_organism
  sp <- out$species
  valid_pair <- !is.na(bco) & !is.na(sp)
  out[, `:=`(
    taxo = as.numeric(organism_matches(bco, sp)),
    taxo_2 = as.numeric(valid_pair & bco == sp)
  )]
  out[,
    `:=`(sum = sum(taxo), sum_2 = sum(taxo_2)),
    by = c("sample", "peak_id")
  ]
  out[,
    keep := ifelse(
      taxo_2 == 1,
      "Y",
      ifelse(
        taxo == 1,
        ifelse(sum != sum_2 & sum_2 == 0, "Y", "N"),
        ifelse(sum == 0, "Y", "N")
      )
    )
  ]
  out[keep == "Y"]
}

#' Prepare peak comparison tables across similarity and taxonomy filters
#'
#' @param features_informed Path to informed features table (or `NULL`).
#' @param features_not_informed Path to non-informed features table (or `NULL`).
#' @param candidates_confident Confident candidates `data.table`.
#' @param min_similarity_prefilter Minimum similarity pre-filter
#'   (default `0.6`).
#' @param min_similarity_filter Minimum similarity filter (default `0.8`).
#' @param mode Ionization mode (`"pos"` or `"neg"`).
#' @param show_example Logical; use package example data if `TRUE`.
#' @param default_peak_area Default peak area assigned to features outside
#'   detected peaks (default `0.001`).
#' @param correct_acn Logical; apply acetonitrile gradient response correction
#'   to CAD peak areas via `predict_response()` (default `FALSE`).
#' @param acn_time Numeric; gradient time in minutes to reach 100% acetonitrile
#'   (default `30.5`).
#' @param dvol Numeric; dwell time offset in minutes (default `0.5`).
#'
#' @return A named list of 9 `data.table` objects representing successive
#'   filtering stages.
#' @keywords internal
#' @noRd
prepare_comparison <- function(
  features_informed = NULL,
  features_not_informed = NULL,
  candidates_confident,
  min_similarity_prefilter = 0.6,
  min_similarity_filter = 0.8,
  mode = "pos",
  show_example = FALSE,
  default_peak_area = 0.001,
  correct_acn = FALSE,
  acn_time = 30.5,
  dvol = 0.5
) {
  target_mode <- mode
  peaks_compared <- data.table::copy(data.table::as.data.table(
    load_features_informed(features_informed, show_example = show_example)
  ))
  peaks_compared[, mode := target_mode]

  peaks_outside <- data.table::copy(data.table::as.data.table(
    load_features_not_informed(
      features_not_informed,
      show_example = show_example
    )
  ))
  peaks_outside[, mode := target_mode]

  num_cols <- c(
    "peak_id",
    "peak_rt_min",
    "peak_rt_apex",
    "peak_rt_max",
    "peak_area",
    "feature_id",
    "feature_rt",
    "feature_mz",
    "feature_area",
    "comparison_score"
  )
  for (col in intersect(num_cols, names(peaks_outside))) {
    data.table::set(
      peaks_outside,
      j = col,
      value = as_numeric_clean(peaks_outside[[col]])
    )
  }

  peaks_all <- data.table::rbindlist(
    list(peaks_compared, peaks_outside),
    use.names = TRUE,
    fill = TRUE
  )

  message("joining compared peaks and candidates")
  cand_dt <- data.table::copy(data.table::as.data.table(candidates_confident))
  cand_dt[, feature_id := as_numeric_clean(feature_id)]

  join_candidates <- function(df) {
    df[, feature_id := as_numeric_clean(feature_id)]
    out <- dt_left_join(df, cand_dt)
    out[, `:=`(
      rt = as_numeric_clean(rt),
      id = sample,
      integral = peak_area,
      intensity = feature_area
    )]
    out
  }

  peaks_maj <- join_candidates(peaks_compared)
  if (correct_acn) {
    peaks_maj <- apply_acn_correction(
      peaks_maj,
      acn_time = acn_time,
      dvol = dvol
    )
  }

  peaks_min <- join_candidates(peaks_outside)
  peaks_min[, `:=`(
    peak_rt_apex = rt,
    peak_area = default_peak_area,
    integral = default_peak_area
  )]

  combine_excluded <- function(kept_dt) {
    data.table::rbindlist(
      list(
        peaks_maj[!kept_dt, on = names(peaks_maj)],
        peaks_min
      ),
      use.names = TRUE,
      fill = TRUE
    )
  }

  message("keeping peaks similarities above desired (pre-)threshold only")
  peaks_maj_precor <- peaks_maj[
    !is.na(comparison_score) & comparison_score >= min_similarity_prefilter
  ]

  peaks_min_precor <- combine_excluded(peaks_maj_precor)

  message("keeping multiple features only if none was reported in the species")
  peaks_maj_precor_taxo <- prioritize_by_taxonomy(peaks_maj_precor)

  peaks_min_precor_taxo <- combine_excluded(peaks_maj_precor_taxo)

  message(
    "keeping peaks similarities with score above ",
    min_similarity_filter
  )
  peaks_maj_precor_taxo_cor <- peaks_maj_precor_taxo[
    !is.na(comparison_score) & comparison_score >= min_similarity_filter
  ]

  peaks_min_precor_taxo_cor <- combine_excluded(peaks_maj_precor_taxo_cor)

  list(
    peaks_all = peaks_all,
    peaks_maj = peaks_maj,
    peaks_min = peaks_min,
    peaks_maj_precor = peaks_maj_precor,
    peaks_min_precor = peaks_min_precor,
    peaks_maj_precor_taxo = peaks_maj_precor_taxo,
    peaks_min_precor_taxo = peaks_min_precor_taxo,
    peaks_maj_precor_taxo_cor = peaks_maj_precor_taxo_cor,
    peaks_min_precor_taxo_cor = peaks_min_precor_taxo_cor
  )
}
