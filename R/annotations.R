#' Flag features whose top-ranked candidates are different structures
#'
#' @param structures Character vector of pipe-delimited candidate structure
#'   identifiers, one entry per candidate.
#' @param ranks Character vector of pipe-delimited candidate ranks.
#'
#' @return Logical vector: `TRUE` when the candidates sharing the first
#'   candidate's rank hold more than one structure.
#' @keywords internal
#' @noRd
has_tied_structures <- function(structures, ranks) {
  n <- length(structures)
  out <- logical(n)
  if (n == 0L) {
    return(out)
  }
  s_chr <- if (is.character(structures)) {
    structures
  } else {
    as.character(structures)
  }
  has_pipe <- !is.na(s_chr) & grepl("|", s_chr, fixed = TRUE)
  if (!any(has_pipe)) {
    return(out)
  }
  idx <- which(has_pipe)
  st_list <- split_pipe_column(s_chr[idx])
  rk_list <- split_pipe_column(ranks[idx])
  out[idx] <- vapply(
    seq_along(st_list),
    function(i) {
      st <- st_list[[i]]
      rk <- rk_list[[i]]
      length(rk) == length(st) && length(unique(st[rk == rk[1L]])) > 1L
    },
    logical(1L)
  )
  out
}

#' Keep best structural candidates from TIMA annotation table
#'
#' A feature whose top rank is shared by different structures is labeled
#' `"notConfident"`: its first candidate is kept, but the annotation does not
#' identify a structure.
#'
#' @param df Data frame or `data.table` of annotations.
#'
#' @return A `data.table` containing the top candidate per feature with
#'   standardized chemical class columns.
#' @keywords internal
#' @noRd
keep_best_candidates <- function(df) {
  dt <- as_dt_copy(df)
  ranks <- dt[["rank_final"]] %||% rep(NA_character_, nrow(dt))
  dt[,
    tied := has_tied_structures(
      candidate_structure_inchikey_connectivity_layer,
      ranks
    )
  ]
  keep_cols <- intersect(
    c(
      "feature_id",
      "feature_mz",
      "feature_rt",
      "candidate_structure_smiles_no_stereo",
      "candidate_structure_inchikey_connectivity_layer",
      "candidate_structure_molecular_formula",
      "candidate_count_similarity_peaks_matched",
      "candidate_score_similarity",
      "score_initial",
      "score_biological",
      "score_chemical",
      "score_final",
      "candidate_structure_organism_occurrence_closest",
      "feature_pred_tax_npc_01pat_val",
      "feature_pred_tax_npc_02sup_val",
      "feature_pred_tax_npc_03cla_val",
      "feature_pred_tax_npc_01pat_score",
      "feature_pred_tax_npc_02sup_score",
      "feature_pred_tax_npc_03cla_score",
      "candidate_structure_tax_npc_01pat",
      "candidate_structure_tax_npc_02sup",
      "candidate_structure_tax_npc_03cla",
      "rank_final",
      "mode",
      "tied"
    ),
    names(dt)
  )
  dt <- dt[, keep_cols, with = FALSE]
  strip_pipe_alternatives(dt)

  if (nrow(dt) > 0L && anyDuplicated(dt$feature_id) > 0L) {
    rk <- if ("rank_final" %in% names(dt)) {
      as_numeric_clean(dt$rank_final)
    } else {
      rep_len(1, nrow(dt))
    }
    sf <- -as_numeric_clean(dt$score_final)
    dt <- dt[order(as_numeric_clean(dt$feature_id), rk, sf, na.last = TRUE)]
    if ("rank_final" %in% names(dt)) {
      by_feature <- intersect(c("feature_id", "mode"), names(dt))
      dt[,
        tied := tied == "TRUE" |
          data.table::uniqueN(
            candidate_structure_inchikey_connectivity_layer[
              rank_final == rank_final[1L]
            ]
          ) >
            1L,
        by = by_feature
      ]
    }
  }

  dt[, `:=`(
    best_candidate_1 = candidate_structure_tax_npc_01pat,
    best_candidate_2 = candidate_structure_tax_npc_02sup,
    best_candidate_3 = candidate_structure_tax_npc_03cla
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
      tied = tied,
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
  out[
    has_smiles & tied == "TRUE",
    `:=`(
      best_candidate_1 = "notConfident",
      best_candidate_2 = "notConfident notConfident",
      best_candidate_3 = "notConfident notConfident notConfident"
    )
  ]
  out[, tied := NULL]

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
  dt <- as_dt_copy(df)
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
  dt <- as_dt_copy(dataframe)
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

  sup_totals <- data.table::data.table(
    best_candidate_1 = dt$best_candidate_1,
    best_candidate_2 = dt$best_candidate_2,
    .y_val = dt[[value]]
  )[,
    list(new = sum(.y_val, na.rm = TRUE)),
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
  excluded <- c("notAnnotated", "notClassified", "notConfident")
  dt[!is.na(best_candidate_1) & !(best_candidate_1 %in% excluded)]
}

#' Deduplicate stereoisomers to 2D structures
#'
#' Every row sharing a 2D SMILES takes the `structure*` columns of its first
#' occurrence, so stereoisomers reported in different references count as one
#' structure. Rows without a 2D SMILES are left as they are.
#'
#' @param df Data frame or `data.table` of structures.
#'
#' @return A `data.table` containing unique 2D structures per taxon/reference.
#' @keywords internal
#' @noRd
make_no_stereo <- function(df) {
  message("Keeping no stereo structures only")
  dt <- as_dt_copy(df)
  smiles <- dt$structure_smiles_2D
  first <- ifelse(is.na(smiles), seq_along(smiles), match(smiles, smiles))
  for (col in grepv("structure", names(dt), fixed = TRUE)) {
    data.table::set(dt, j = col, value = dt[[col]][first])
  }
  out <- unique(dt)
  out[, structure_smiles_2D := NULL]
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
  mass <- as_numeric_clean(dt$structure_exact_mass)
  logp <- as_numeric_clean(dt$structure_xlogp)
  dt[
    !is.na(mass) &
      mass >= mass_min &
      mass <= mass_max &
      !is.na(logp) &
      logp >= logp_min &
      logp <= logp_max
  ]
}

#' Match a candidate's source organism against the studied species
#'
#' Returns `TRUE` when `organism` equals `species` (exact binomial match) or
#' matches its genus token (the whitespace-delimited prefix of `species`).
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

#' Prioritize peak-feature candidates by exact species then genus match
#'
#' Within each `(sample, peak_id)` group, applies the lexicographic rule:
#' if any candidate matches at species level (\eqn{\sum t_2 > 0}), retain only
#' exact species matches; otherwise if any matches at genus level
#' (\eqn{\sum t > 0}), retain genus matches; otherwise retain all candidates.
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
      taxo_2 == 1 |
        (taxo == 1 & sum != sum_2 & sum_2 == 0) |
        (taxo != 1 & sum == 0),
      "Y",
      "N"
    )
  ]
  out[keep == "Y"]
}

#' Prepare peak comparison tables across similarity and taxonomy filters
#'
#' Taxonomic prioritization comes last, so that it only chooses among features
#' that correlate with the peak.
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
#' @return A named list of 7 `data.table` objects representing successive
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
  dvol = 0.5,
  organism = NULL
) {
  target_mode <- mode
  peaks_compared <- as_dt_copy(
    load_features_informed(features_informed, show_example = show_example)
  )
  peaks_compared[, mode := target_mode]

  peaks_outside <- as_dt_copy(
    load_features_not_informed(
      features_not_informed,
      show_example = show_example
    )
  )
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
  cand_dt <- as_dt_copy(candidates_confident)
  cand_dt[, feature_id := as_numeric_clean(feature_id)]
  default_species <- organism %||%
    if ("species" %in% names(cand_dt)) {
      u_sp <- unique(stats::na.omit(as.character(cand_dt$species)))
      if (length(u_sp) == 1L) u_sp[[1L]] else NA_character_
    } else {
      NA_character_
    }

  join_candidates <- function(df) {
    df[, feature_id := as_numeric_clean(feature_id)]
    if ("sample" %in% names(df)) {
      data.table::set(df, j = "sample", value = as.character(df$sample))
    }
    join_by <- intersect(
      c("feature_id", "mode"),
      intersect(names(df), names(cand_dt))
    )
    out <- dt_left_join(df, cand_dt, by = join_by)
    if (!is.na(default_species) && "species" %in% names(out)) {
      out[is.na(species), species := default_species]
    }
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
    feat_cols <- intersect(
      c("sample", "mode", "feature_id"),
      names(peaks_maj)
    )
    excluded <- peaks_maj[!kept_dt, on = feat_cols]
    ord <- order(
      -as_numeric_clean(excluded$comparison_score),
      abs(
        as_numeric_clean(excluded$rt) -
          as_numeric_clean(excluded$peak_rt_apex)
      ),
      as_numeric_clean(excluded$peak_id),
      na.last = TRUE
    )
    excluded <- unique(excluded[ord], by = feat_cols)
    rest_min <- peaks_min[!excluded, on = feat_cols][
      !kept_dt,
      on = feat_cols
    ]
    data.table::rbindlist(
      list(excluded, rest_min),
      use.names = TRUE,
      fill = TRUE
    )
  }

  message("keeping peaks similarities above desired (pre-)threshold only")
  peaks_maj_precor <- peaks_maj[
    !is.na(comparison_score) & comparison_score >= min_similarity_prefilter
  ]

  peaks_min_precor <- combine_excluded(peaks_maj_precor)

  message(
    "keeping peaks similarities with score above ",
    min_similarity_filter
  )
  peaks_maj_precor_cor <- peaks_maj_precor[
    comparison_score >= min_similarity_filter
  ]

  message("keeping multiple features only if none was reported in the species")
  peaks_maj_precor_taxo_cor <- prioritize_by_taxonomy(peaks_maj_precor_cor)

  peaks_min_precor_taxo_cor <- combine_excluded(peaks_maj_precor_taxo_cor)

  list(
    peaks_all = peaks_all,
    peaks_maj = peaks_maj,
    peaks_min = peaks_min,
    peaks_maj_precor = peaks_maj_precor,
    peaks_min_precor = peaks_min_precor,
    peaks_maj_precor_taxo_cor = peaks_maj_precor_taxo_cor,
    peaks_min_precor_taxo_cor = peaks_min_precor_taxo_cor
  )
}
