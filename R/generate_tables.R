#' Load and join positive/negative informed features with TIMA annotations
#'
#' @keywords internal
#' @noRd
prepare_table_inputs <- function(
  annotations,
  annotations_negative,
  file_positive,
  file_negative,
  min_confidence,
  show_example
) {
  message("loading informed features")
  peak_parts <- list()
  has_pos <- !is.null(file_positive) || show_example
  has_neg <- !is.null(file_negative)

  if (has_pos) {
    message("... positive mode")
    pos_dt <- unique(as_dt_copy(
      if (show_example) {
        load_features_informed(show_example = TRUE)
      } else {
        load_features_informed(file_positive)
      }
    ))
    pos_dt[, mode := "pos"]
    peak_parts <- c(peak_parts, list(pos_dt))
  }
  if (has_neg) {
    message("... negative mode")
    neg_dt <- unique(as_dt_copy(load_features_informed(
      file_negative,
      show_example = FALSE
    )))
    neg_dt[, mode := "neg"]
    peak_parts <- c(peak_parts, list(neg_dt))
  }

  table_peaks <- if (length(peak_parts) > 1L) {
    data.table::rbindlist(peak_parts, use.names = TRUE, fill = TRUE)
  } else {
    peak_parts[[1L]]
  }
  table_peaks[, `:=`(
    feature_id = as_numeric_clean(feature_id),
    peak_rt_apex = as_numeric_clean(peak_rt_apex),
    peak_area = as_numeric_clean(peak_area)
  )]

  message("loading annotations")
  ann_parts <- list()
  if (has_pos) {
    ann_parts <- c(
      ann_parts,
      list(load_annotations(
        annotations,
        show_example = show_example,
        mode = "pos"
      ))
    )
  }
  if (has_neg) {
    neg_ann_file <- annotations_negative %||% annotations
    ann_parts <- c(
      ann_parts,
      list(load_annotations(
        neg_ann_file,
        show_example = show_example && is.null(annotations_negative),
        mode = "neg"
      ))
    )
  }
  ann_raw <- if (length(ann_parts) > 1L) {
    data.table::rbindlist(ann_parts, use.names = TRUE, fill = TRUE)
  } else {
    ann_parts[[1L]]
  }

  annotation_table <- keep_best_candidates(ann_raw)
  annotation_table[, feature_id := as_numeric_clean(feature_id)]
  annotation_table <- make_confident(annotation_table, score = min_confidence)

  dt_inner_join(table_peaks, annotation_table, by = c("feature_id", "mode"))
}

#' Apply confidence-ordered 1D non-maximum suppression across retention time
#'
#' Retains only features with `comparison_score >= min_similarity_filter`, sorts
#' candidates by confidence status, `score_final`, `comparison_score`, and
#' `peak_area`, deduplicates identical `(peak_rt_apex, smiles_no_stereo)` pairs,
#' and greedily suppresses neighbors within \eqn{|t_i - t_j| \le \Delta t}
#' using \eqn{O(N)} 1D spatial bin hashing (bin width `rt_tolerance`, checking
#' adjacent bins \eqn{b - 1, b, b + 1}).
#'
#' @keywords internal
#' @noRd
consolidate_peaks_nms <- function(
  table_joined,
  rt_tolerance = 0.05,
  min_similarity_filter = 0.8
) {
  validate_scalar_numeric(rt_tolerance, "rt_tolerance", min = 0)
  validate_scalar_numeric(min_similarity_filter, "min_similarity_filter")
  dt <- table_joined[
    !is.na(peak_rt_apex) &
      !is.na(comparison_score) &
      comparison_score >= min_similarity_filter,
    list(
      peak_rt_min = peak_rt_min,
      peak_rt_apex = peak_rt_apex,
      peak_rt_max = peak_rt_max,
      peak_area = peak_area,
      feature_id = feature_id,
      feature_rt = feature_rt,
      feature_mz = feature_mz,
      comparison_score = comparison_score,
      smiles_no_stereo = smiles_2D,
      best_candidate_1 = best_candidate_1,
      best_candidate_2 = best_candidate_2,
      best_candidate_3 = best_candidate_3,
      score_final = score_final,
      best_candidate_organism = best_candidate_organism,
      inchikey_connectivity_layer = inchikey_2D
    )
  ]

  if (nrow(dt) > 0L) {
    unnamed <- is.na(dt$best_candidate_1) |
      dt$best_candidate_1 == "notConfident"
    dt[
      unnamed,
      `:=`(
        smiles_no_stereo = NA_character_,
        best_candidate_organism = NA_character_,
        inchikey_connectivity_layer = NA_character_
      )
    ]
    sf_num <- as_numeric_clean(dt$score_final)
    cs_num <- as_numeric_clean(dt$comparison_score)
    ord_score <- order(
      unnamed,
      -sf_num,
      -cs_num,
      -dt$peak_area,
      dt$peak_rt_apex,
      dt$feature_id,
      na.last = TRUE
    )
    dt <- dt[ord_score]
    dt <- unique(dt, by = c("peak_rt_apex", "smiles_no_stereo"))

    n_dt <- nrow(dt)
    if (rt_tolerance == 0) {
      keep_rows <- !duplicated(dt$peak_rt_apex)
    } else {
      keep_rows <- logical(n_dt)
      bins <- new.env(hash = TRUE, parent = emptyenv(), size = n_dt)
      rts <- dt$peak_rt_apex
      for (i in seq_len(n_dt)) {
        rt_i <- rts[i]
        b <- floor(rt_i / rt_tolerance)
        blocked <- FALSE
        for (nb in c(b - 1, b, b + 1)) {
          existing <- bins[[as.character(nb)]]
          if (!is.null(existing) && any(abs(rt_i - existing) <= rt_tolerance)) {
            blocked <- TRUE
            break
          }
        }
        if (!blocked) {
          keep_rows[i] <- TRUE
          b_key <- as.character(b)
          bins[[b_key]] <- c(bins[[b_key]], rt_i)
        }
      }
    }
    dt <- dt[keep_rows]
    data.table::setorder(dt, peak_rt_apex, na.last = TRUE)
  }
  dt[, peak_id := seq_len(.N)]

  total_area <- sum(dt$peak_area, na.rm = TRUE)
  pct_area <- if (is.finite(total_area) && total_area > 0) {
    round(100 * dt$peak_area / total_area, digits = 2)
  } else {
    rep(0, nrow(dt))
  }

  dt[, list(
    peak_id = peak_id,
    peak_rt = round(peak_rt_apex, digits = 2),
    peak_area = pct_area,
    feature_id = feature_id,
    feature_rt = round(as_numeric_clean(feature_rt), digits = 2),
    feature_mz = round(as_numeric_clean(feature_mz), digits = 4),
    smiles_no_stereo = smiles_no_stereo,
    best_candidate_1 = best_candidate_1,
    best_candidate_2 = best_candidate_2,
    best_candidate_3 = best_candidate_3,
    score_final = round(as_numeric_clean(score_final), digits = 2),
    best_candidate_organism = best_candidate_organism,
    inchikey_connectivity_layer = inchikey_connectivity_layer
  )]
}

#' Enrich consolidated peak table with LOTUS taxonomy and DOI references
#'
#' @keywords internal
#' @noRd
enrich_tables_with_lotus <- function(
  table_medium,
  lotus_path = .default_lotus_path()
) {
  if (nrow(table_medium) == 0L) {
    return(data.table::data.table(
      `Peak ID` = integer(0L),
      `Peak RT [min]` = numeric(0L),
      `Peak Area [%]` = numeric(0L),
      `Feature ID` = numeric(0L),
      `Feature RT [min]` = numeric(0L),
      `Feature m/z` = numeric(0L),
      Structure = character(0L),
      `InChIKey no stereo` = character(0L),
      `Annotation Score` = character(0L),
      `Chemical Pathway` = character(0L),
      `Chemical Superclass` = character(0L),
      `Chemical Class` = character(0L),
      `Closest Organism with Structure Reported` = character(0L),
      `Reference(s)` = character(0L)
    ))
  }

  fetch_lotus_file(lotus_path)

  message("Loading LOTUS classified structures")
  lotus_cols <- c(
    "structure_inchikey",
    "organism_taxonomy_01domain",
    "organism_taxonomy_02kingdom",
    "organism_taxonomy_03phylum",
    "organism_taxonomy_04class",
    "organism_taxonomy_05order",
    "organism_taxonomy_06family",
    "organism_taxonomy_07tribe",
    "organism_taxonomy_08genus",
    "organism_taxonomy_09species",
    "organism_taxonomy_10varietas",
    "reference_doi"
  )
  lotus <- fread_gz(
    file = lotus_path,
    select = lotus_cols,
    colClasses = "character"
  )
  target_iks <- unique(stats::na.omit(table_medium$inchikey_connectivity_layer))
  if (length(target_iks) == 0L) {
    lotus_sub <- lotus[0L][, inchikey_connectivity_layer := character(0L)]
  } else {
    lotus_ik <- if (all(nchar(target_iks) == 14L)) {
      substr(lotus$structure_inchikey, 1L, 14L)
    } else {
      sub("-.*", "", lotus$structure_inchikey)
    }
    keep_lotus <- lotus_ik %in% target_iks
    lotus_sub <- lotus[keep_lotus]
    lotus_sub[, inchikey_connectivity_layer := lotus_ik[keep_lotus]]
    lotus_sub <- unique(lotus_sub)
  }

  tax_cols <- lotus_cols[2:11]
  if (nrow(lotus_sub) > 0L) {
    lotus_long <- unique(data.table::melt(
      lotus_sub,
      id.vars = c("inchikey_connectivity_layer", "reference_doi"),
      measure.vars = tax_cols,
      variable.name = "rank",
      value.name = "best_candidate_organism",
      na.rm = FALSE
    )[, list(
      inchikey_connectivity_layer,
      reference = reference_doi,
      best_candidate_organism
    )])
  } else {
    lotus_long <- data.table::data.table(
      inchikey_connectivity_layer = character(0),
      reference = character(0),
      best_candidate_organism = character(0)
    )
  }

  tf_join <- dt_left_join(
    table_medium,
    lotus_long,
    by = c("inchikey_connectivity_layer", "best_candidate_organism")
  )
  tf_join[,
    reference := {
      refs <- unique(
        reference[!is.na(reference) & nzchar(reference) & reference != "NA"]
      )
      if (length(refs) == 0L) NA_character_ else paste(refs, collapse = "; ")
    },
    by = c("peak_id", "inchikey_connectivity_layer")
  ]
  tf_join[,
    Structure := encode_smiles(smiles_no_stereo, empty = "", reserved = TRUE)
  ]
  tf_join[,
    annotation_score := ifelse(
      score_final > 1,
      ">1.00",
      as.character(score_final)
    )
  ]

  unique(tf_join[, list(
    `Peak ID` = peak_id,
    `Peak RT [min]` = peak_rt,
    `Peak Area [%]` = peak_area,
    `Feature ID` = feature_id,
    `Feature RT [min]` = feature_rt,
    `Feature m/z` = feature_mz,
    Structure = Structure,
    `InChIKey no stereo` = inchikey_connectivity_layer,
    `Annotation Score` = annotation_score,
    `Chemical Pathway` = best_candidate_1,
    `Chemical Superclass` = best_candidate_2,
    `Chemical Class` = best_candidate_3,
    `Closest Organism with Structure Reported` = best_candidate_organism,
    `Reference(s)` = reference
  )])
}

#' Format gt interactive table and optionally export TSV and HTML files
#'
#' @keywords internal
#' @noRd
build_and_export_tables <- function(
  table_final,
  export_csv,
  export_html,
  export_dir,
  export_name
) {
  table_pretty <- table_final |>
    gt::gt(auto_align = TRUE) |>
    gt::text_transform(
      locations = gt::cells_body(columns = "Structure"),
      fn = molinfo
    ) |>
    gt::sub_missing(
      columns = gt::everything(),
      rows = gt::everything(),
      missing_text = ""
    ) |>
    gt::opt_interactive(use_filters = TRUE)

  if (export_csv || export_html) {
    message("checking export directory")
    check_export_dir(export_dir)
    message("exporting")
  }

  if (export_csv) {
    message("...CSV")
    data.table::fwrite(
      table_final,
      file = file.path(export_dir, paste0(export_name, ".tsv")),
      sep = "\t"
    )
  }
  if (export_html) {
    message("...HTML")
    gt::gtsave(
      table_pretty,
      filename = file.path(export_dir, paste0(export_name, ".html"))
    )
  }

  list(pretty_table = table_pretty, csv_table = table_final)
}

#' Generate interactive HTML and TSV summary tables of annotated peaks
#'
#' Integrates peak-informed features across positive and/or negative modes with
#' TIMA structural annotations and LOTUS taxonomic/literature metadata, keeps
#' features whose XIC correlates with their detector peak, applies
#' confidence-ordered 1D non-maximum suppression across retention-time windows,
#' and produces both an interactive HTML table (with 2D chemical structure
#' depictions via CDK Depict) and a tab-separated summary table. Features
#' annotated below `min_confidence`, or with different structures tied at the
#' top rank, are labeled `"notConfident"` and listed without structure,
#' organism, or reference; they represent a peak only when it has no confident
#' annotation.
#'
#' @export
#'
#' @param annotations Path to positive-mode (or single-mode) TIMA annotations
#'   `.tsv` file (optional when `show_example = TRUE`).
#' @param annotations_negative Optional path to negative-mode TIMA annotations
#'   `.tsv` file. When `NULL`, `annotations` is used for negative-mode features.
#' @param file_negative Path to negative-mode informed features `.tsv` file
#'   (optional).
#' @param file_positive Path to positive-mode informed features `.tsv` file
#'   (optional when `show_example = TRUE`).
#' @param min_confidence Minimum final annotation confidence score. Default is
#'   `0.4`.
#' @param min_similarity_filter Minimum XIC-to-peak correlation
#'   (`comparison_score`) a feature needs to annotate its peak; peaks without
#'   such a feature are left out, and `Peak Area [%]` is relative to the
#'   listed peaks. Default is `0.8`.
#' @param rt_tolerance Retention time window (in minutes) for 1D non-maximum
#'   suppression across consolidated peaks. Default is `0.05`.
#' @param show_example Logical; use bundled example data. Default is `FALSE`.
#' @param export_csv Logical; export `.tsv` summary table. Default is `TRUE`.
#' @param export_html Logical; export `.html` interactive `gt` table. Default
#'   is `TRUE`.
#' @param export_dir Directory where output files are written. Default is
#'   `"data/processed"`.
#' @param export_name Base filename (without extension) for exported tables.
#'   Default is `"cascade_table"`.
#'
#' @return A named list with two elements:
#'   - `pretty_table`: A `gt_tbl` interactive table object.
#'   - `csv_table`: A `data.table` containing the formatted summary rows.
#'
#' @concept EDAM:operation_3803 Natural product identification
#' @concept EDAM:data_0962 Small molecule report
#' @concept EDAM:data_1712 Chemical structure image
#' @concept EDAM:format_2331 HTML
#' @concept EDAM:format_3475 TSV
#' @concept EDAM:topic_3172 Metabolomics
#' @concept EDAM:topic_0154 Small molecules
#'
#' @examples
#' \donttest{
#' old_wd <- setwd(tempdir())
#' generate_tables(show_example = TRUE, export_csv = FALSE, export_html = FALSE)
#' setwd(old_wd)
#' }
generate_tables <- function(
  annotations = NULL,
  annotations_negative = NULL,
  file_negative = NULL,
  file_positive = NULL,
  min_confidence = 0.4,
  min_similarity_filter = 0.8,
  rt_tolerance = 0.05,
  show_example = FALSE,
  export_csv = TRUE,
  export_html = TRUE,
  export_dir = "data/processed",
  export_name = "cascade_table"
) {
  if (!show_example && is.null(file_positive) && is.null(file_negative)) {
    stop(
      "At least one of 'file_positive' or 'file_negative' must be provided.",
      call. = FALSE
    )
  }

  table_joined <- prepare_table_inputs(
    annotations = annotations,
    annotations_negative = annotations_negative,
    file_positive = file_positive,
    file_negative = file_negative,
    min_confidence = min_confidence,
    show_example = show_example
  )
  table_medium <- consolidate_peaks_nms(
    table_joined = table_joined,
    rt_tolerance = rt_tolerance,
    min_similarity_filter = min_similarity_filter
  )
  table_final <- enrich_tables_with_lotus(table_medium)
  build_and_export_tables(
    table_final = table_final,
    export_csv = export_csv,
    export_html = export_html,
    export_dir = export_dir,
    export_name = export_name
  )
}
