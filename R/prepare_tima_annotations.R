#' Evaluate TIMA spectral, peak-count, and score filters per candidate
#'
#' @keywords internal
#' @noRd
eval_tima_candidate_filter <- function(
  s_init,
  s_bio,
  s_chem,
  s_fin,
  peaks_matched,
  spec_peaks,
  lib,
  predicted_classes,
  min_score_initial,
  min_score_biological,
  min_score_chemical,
  min_score_final,
  min_matched_peaks_absolute,
  min_matched_peaks_percentage,
  min_peaks,
  libraries
) {
  n_c <- length(s_fin)
  is_ms1 <- !is.na(lib) & lib == "TIMA MS1"
  pass_abs <- if (min_matched_peaks_absolute > 0) {
    !is.na(peaks_matched) & peaks_matched >= min_matched_peaks_absolute
  } else {
    rep(TRUE, n_c)
  }
  pass_pct <- if (min_matched_peaks_percentage > 0) {
    !is.na(peaks_matched) &
      !is.na(spec_peaks) &
      spec_peaks > 0 &
      peaks_matched >= spec_peaks * min_matched_peaks_percentage
  } else {
    rep(TRUE, n_c)
  }
  pass_min_peaks <- if (min_peaks > 0) {
    !is.na(spec_peaks) & spec_peaks >= min_peaks
  } else {
    rep(TRUE, n_c)
  }
  pass_ms2_peaks <- is_ms1 | (pass_abs & pass_pct & pass_min_peaks)
  pass_init <- if (min_score_initial <= 0) {
    (!is.na(s_init) & s_init >= min_score_initial) | is_ms1
  } else {
    !is.na(s_init) & s_init >= min_score_initial
  }
  keep_spec <- if (predicted_classes) {
    rep(TRUE, n_c)
  } else {
    pass_init & pass_ms2_peaks & (!is.na(lib) & lib %in% libraries)
  }
  keep_scores <- !is.na(s_bio) &
    s_bio >= min_score_biological &
    !is.na(s_chem) &
    s_chem >= min_score_chemical &
    !is.na(s_fin) &
    s_fin >= min_score_final
  keep_spec & keep_scores
}

#' Split a pipe-delimited candidate column while preserving empty entries
#'
#' @keywords internal
#' @noRd
split_pipe_column <- function(col_vec) {
  s <- as.character(col_vec)
  trailing <- !is.na(s) & endsWith(s, "|")
  if (any(trailing)) {
    s[trailing] <- paste0(s[trailing], "|")
  }
  sp <- strsplit(s, "|", fixed = TRUE)
  empty_el <- lengths(sp) == 0L
  if (any(empty_el)) {
    sp[empty_el] <- list("")
  }
  sp
}

#' Expand split pipe-delimited candidate entries to uniform per-row counts
#'
#' @keywords internal
#' @noRd
expand_pipe_column <- function(sp, row_n) {
  lens <- lengths(sp)
  if (all(lens == row_n)) {
    return(unlist(sp, use.names = FALSE))
  }
  unlist(
    Map(
      function(el, n) {
        le <- length(el)
        if (le == n) {
          el
        } else if (le == 1L) {
          rep_len(el, n)
        } else if (le < n) {
          c(el, rep(NA_character_, n - le))
        } else {
          el[seq_len(n)]
        }
      },
      sp,
      row_n
    ),
    use.names = FALSE
  )
}

#' Project pipe-delimited columns to the selected candidate position per row
#'
#' @keywords internal
#' @noRd
select_pipe_candidates <- function(dt, keep_rows, keep_pos) {
  out <- dt[keep_rows]
  pos1 <- keep_pos == 1L
  for (col in names(out)) {
    val <- as.character(out[[col]])
    pos <- regexpr("|", val, fixed = TRUE)
    has_pipe <- pos > 0L
    if (any(has_pipe, na.rm = TRUE)) {
      p1 <- !is.na(has_pipe) & has_pipe & pos1
      if (any(p1)) {
        val[p1] <- substr(val[p1], 1L, pos[p1] - 1L)
      }
      p_gt <- !is.na(has_pipe) & has_pipe & !pos1
      if (any(p_gt)) {
        sp <- split_pipe_column(val[p_gt])
        pos_sub <- keep_pos[p_gt]
        val[p_gt] <- vapply(
          seq_along(sp),
          function(i) {
            el <- sp[[i]]
            p <- pos_sub[i]
            if (p <= length(el)) {
              el[p]
            } else {
              NA_character_
            }
          },
          character(1L)
        )
      }
      data.table::set(out, j = col, value = val)
    }
  }
  out
}

#' Expand, filter, and select top pipe-delimited candidates per row
#'
#' @keywords internal
#' @noRd
filter_tima_piped_candidates <- function(
  dt,
  filter_cols,
  predicted_classes,
  min_score_initial,
  min_score_biological,
  min_score_chemical,
  min_score_final,
  min_matched_peaks_absolute,
  min_matched_peaks_percentage,
  min_peaks,
  libraries
) {
  splits <- lapply(stats::setNames(filter_cols, filter_cols), function(col) {
    split_pipe_column(dt[[col]])
  })
  row_n <- do.call(pmax.int, c(list(1L), lapply(splits, lengths)))
  row_id <- rep.int(seq_len(nrow(dt)), row_n)
  cand_pos <- sequence(row_n)

  get_piped_num <- function(col_name) {
    if (col_name %in% names(splits)) {
      as_numeric_clean(expand_pipe_column(splits[[col_name]], row_n))
    } else {
      rep(NA_real_, length(row_id))
    }
  }
  get_piped_chr <- function(col_name) {
    if (col_name %in% names(splits)) {
      expand_pipe_column(splits[[col_name]], row_n)
    } else {
      rep(NA_character_, length(row_id))
    }
  }

  s_fin_vec <- get_piped_num("score_final")
  rk_vec <- if ("rank_final" %in% names(splits)) {
    get_piped_num("rank_final")
  } else {
    rep(1, length(row_id))
  }

  keep_cand <- eval_tima_candidate_filter(
    s_init = get_piped_num("score_initial"),
    s_bio = get_piped_num("score_biological"),
    s_chem = get_piped_num("score_chemical"),
    s_fin = s_fin_vec,
    peaks_matched = get_piped_num("candidate_count_similarity_peaks_matched"),
    spec_peaks = if ("feature_spectrum_peaks" %in% names(dt)) {
      as_numeric_clean(dt$feature_spectrum_peaks)[row_id]
    } else {
      rep(NA_real_, length(row_id))
    },
    lib = get_piped_chr("candidate_library"),
    predicted_classes = predicted_classes,
    min_score_initial = min_score_initial,
    min_score_biological = min_score_biological,
    min_score_chemical = min_score_chemical,
    min_score_final = min_score_final,
    min_matched_peaks_absolute = min_matched_peaks_absolute,
    min_matched_peaks_percentage = min_matched_peaks_percentage,
    min_peaks = min_peaks,
    libraries = libraries
  )

  pass_idx <- which(keep_cand)
  if (length(pass_idx) == 0L) {
    return(dt[0L])
  }

  ord <- order(
    row_id[pass_idx],
    rk_vec[pass_idx],
    -s_fin_vec[pass_idx],
    cand_pos[pass_idx],
    na.last = TRUE
  )
  pass_idx <- pass_idx[ord]
  best_idx <- pass_idx[!duplicated(row_id[pass_idx])]

  out <- select_pipe_candidates(
    dt = dt,
    keep_rows = row_id[best_idx],
    keep_pos = cand_pos[best_idx]
  )
  # keep_best_candidates() needs every surviving candidate to detect ties.
  # Collapse only rows with more than one survivor; single-survivor rows
  # already hold their exact value from select_pipe_candidates().
  pass_rids <- row_id[pass_idx]
  best_rids <- row_id[best_idx]
  counts <- tabulate(pass_rids, nbins = nrow(dt))
  multi_mask <- counts[best_rids] > 1L
  if (any(multi_mask)) {
    multi_keep <- counts[pass_rids] > 1L
    m_rids <- pass_rids[multi_keep]
    m_idx <- pass_idx[multi_keep]
    target_keys <- as.character(best_rids[multi_mask])
    for (col in intersect(
      c("candidate_structure_inchikey_connectivity_layer", "rank_final"),
      names(splits)
    )) {
      surviving <- split(get_piped_chr(col)[m_idx], m_rids)
      collapsed <- vapply(
        surviving,
        paste,
        character(1L),
        collapse = "|",
        USE.NAMES = TRUE
      )
      col_vals <- out[[col]]
      col_vals[multi_mask] <- unname(collapsed[target_keys])
      data.table::set(out, j = col, value = col_vals)
    }
  }
  out
}

#' Expand pipe-delimited candidates, apply spectral/score filters, and select
#' top candidate per row
#'
#' @keywords internal
#' @noRd
filter_tima_candidates <- function(
  dt,
  predicted_classes,
  min_score_initial,
  min_score_biological,
  min_score_chemical,
  min_score_final,
  min_matched_peaks_absolute,
  min_matched_peaks_percentage,
  min_peaks,
  libraries
) {
  if (nrow(dt) == 0L) {
    return(dt)
  }

  filter_cols <- intersect(
    c(
      "score_initial",
      "score_biological",
      "score_chemical",
      "score_final",
      "candidate_count_similarity_peaks_matched",
      "candidate_library",
      "candidate_structure_inchikey_connectivity_layer",
      "rank_final"
    ),
    names(dt)
  )
  has_pipes <- any(vapply(
    filter_cols,
    function(col) any(grepl("|", as.character(dt[[col]]), fixed = TRUE)),
    logical(1L)
  ))

  if (!has_pipes) {
    get_num_col <- function(nm) {
      if (nm %in% names(dt)) {
        as_numeric_clean(dt[[nm]])
      } else {
        rep(NA_real_, nrow(dt))
      }
    }
    get_chr_col <- function(nm) {
      if (nm %in% names(dt)) {
        as.character(dt[[nm]])
      } else {
        rep(NA_character_, nrow(dt))
      }
    }
    keep_idx <- eval_tima_candidate_filter(
      s_init = get_num_col("score_initial"),
      s_bio = get_num_col("score_biological"),
      s_chem = get_num_col("score_chemical"),
      s_fin = get_num_col("score_final"),
      peaks_matched = get_num_col("candidate_count_similarity_peaks_matched"),
      spec_peaks = get_num_col("feature_spectrum_peaks"),
      lib = get_chr_col("candidate_library"),
      predicted_classes = predicted_classes,
      min_score_initial = min_score_initial,
      min_score_biological = min_score_biological,
      min_score_chemical = min_score_chemical,
      min_score_final = min_score_final,
      min_matched_peaks_absolute = min_matched_peaks_absolute,
      min_matched_peaks_percentage = min_matched_peaks_percentage,
      min_peaks = min_peaks,
      libraries = libraries
    )
    return(dt[keep_idx])
  }

  filter_tima_piped_candidates(
    dt = dt,
    filter_cols = filter_cols,
    predicted_classes = predicted_classes,
    min_score_initial = min_score_initial,
    min_score_biological = min_score_biological,
    min_score_chemical = min_score_chemical,
    min_score_final = min_score_final,
    min_matched_peaks_absolute = min_matched_peaks_absolute,
    min_matched_peaks_percentage = min_matched_peaks_percentage,
    min_peaks = min_peaks,
    libraries = libraries
  )
}

#' Prepare TIMA structural and predicted annotation tables
#'
#' Filters and standardizes Taxonomically Informed Metabolite Annotation (TIMA)
#' output tables across initial spectral similarity, matched peak counts,
#' biological, chemical, and final confidence scores, retaining the top
#' surviving candidate per feature for downstream visualization with
#' [plot_tima()]. A feature whose surviving candidates tie at the top rank with
#' different structures is labeled `"notConfident"`.
#'
#' @export
#'
#' @param annotations Named character vector of annotation file paths or named
#'   list of annotation `data.frame` objects (optional when
#'   `show_example = TRUE`).
#' @param predicted_classes Logical; use Sirius/CANOPUS predicted NPClassifier
#'   classes instead of candidate structure classes. Default is `FALSE`.
#' @param min_score_initial Minimum initial spectral similarity score. Default
#'   is `0.0`.
#' @param min_score_biological Minimum biological (taxonomic) score. Default is
#'   `0.0`.
#' @param min_score_chemical Minimum chemical consistency score. Default is
#'   `0.0`.
#' @param min_score_final Minimum final combined score. Default is `0.0`.
#' @param min_matched_peaks_absolute Minimum absolute number of matched MS2
#'   peaks (ignored when `<= 0` or when `candidate_library == "TIMA MS1"`).
#'   Default is `0L`.
#' @param min_matched_peaks_percentage Minimum fraction of spectrum peaks
#'   matched (combined with `min_matched_peaks_absolute` via `AND` when both
#'   are `> 0`; ignored when `<= 0` or when `candidate_library == "TIMA MS1"`).
#'   Default is `0.0`.
#' @param min_peaks Minimum total number of peaks in the query MS2 spectrum
#'   (bypassed when `candidate_library == "TIMA MS1"`). Default is `3L`.
#' @param libraries Character vector of spectral libraries to retain. Default
#'   is `c("gnps", "massbank", "merlin", "ISDB", "ISDB - Wikidata",`
#'   `"TIMA MS1")`.
#' @param show_example Logical; use bundled example data. Default is `FALSE`.
#'
#' @return A named list of prepared `data.table` annotation tables.
#'
#' @concept EDAM:operation_3803 Natural product identification
#' @concept EDAM:operation_3214 Spectral analysis
#' @concept EDAM:operation_3801 Spectral library search
#' @concept EDAM:data_0962 Small molecule report
#' @concept EDAM:topic_3172 Metabolomics
#' @concept EDAM:topic_0154 Small molecules
#'
#' @examples
#' prepare_tima_annotations(show_example = TRUE)
prepare_tima_annotations <- function(
  annotations = NULL,
  predicted_classes = FALSE,
  min_score_initial = 0.0,
  min_score_biological = 0.0,
  min_score_chemical = 0.0,
  min_score_final = 0.0,
  min_matched_peaks_absolute = 0L,
  min_matched_peaks_percentage = 0.0,
  min_peaks = 3L,
  libraries = c(
    "gnps",
    "massbank",
    "merlin",
    "ISDB",
    "ISDB - Wikidata",
    "TIMA MS1"
  ),
  show_example = FALSE
) {
  if (!show_example && is.null(annotations)) {
    stop(
      "'annotations' must be provided when 'show_example = FALSE'.",
      call. = FALSE
    )
  }
  if (is.null(annotations)) {
    annotations <- c("annotations" = NA_character_)
  }
  nms <- names(annotations)
  if (is.null(nms)) {
    nms <- as.character(seq_along(annotations))
  } else {
    missing_nm <- !nzchar(nms) | is.na(nms)
    if (any(missing_nm)) {
      nms[missing_nm] <- as.character(which(missing_nm))
    }
  }
  if (predicted_classes) {
    nms <- paste(nms, "pred", sep = "_")
  }
  names(annotations) <- nms

  stats::setNames(
    Map(
      function(x, name) {
        dt <- if (is.data.frame(x)) {
          as_dt_copy(x)
        } else {
          load_annotations(x, show_example = show_example)
        }

        dt <- filter_tima_candidates(
          dt = dt,
          predicted_classes = predicted_classes,
          min_score_initial = min_score_initial,
          min_score_biological = min_score_biological,
          min_score_chemical = min_score_chemical,
          min_score_final = min_score_final,
          min_matched_peaks_absolute = min_matched_peaks_absolute,
          min_matched_peaks_percentage = min_matched_peaks_percentage,
          min_peaks = min_peaks,
          libraries = libraries
        )

        table <- keep_best_candidates(dt)

        if (predicted_classes) {
          table[, `:=`(
            best_candidate_1 = consensus_1,
            best_candidate_2 = consensus_2,
            best_candidate_3 = consensus_3
          )]
        }

        if (nrow(table) > 0L) {
          table <- table[order(-as_numeric_clean(score_final), na.last = TRUE)]
        }
        table <- unique(table, by = "feature_id")
        sample_label <- paste(
          min_score_initial,
          min_score_final,
          name,
          sep = "_"
        )
        table[, `:=`(
          intensity = 1,
          comparison_score = 1,
          id = feature_id,
          peak_id = feature_id,
          sample = sample_label,
          species = sample_label,
          organism = sample_label
        )]
        table
      },
      annotations,
      nms
    ),
    nms
  )
}
