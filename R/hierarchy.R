#' Reorder factor levels by two variables
#'
#' Base R replacement for `forcats::fct_reorder2`.
#'
#' @param f Factor or character vector.
#' @param x First sorting vector.
#' @param y Second sorting vector.
#' @param desc Logical; sort in descending order (default `TRUE`).
#'
#' @return A factor with reordered levels.
#' @keywords internal
#' @noRd
fct_reorder2_base <- function(f, x, y, desc = TRUE) {
  f <- as.factor(f)
  idx <- split(seq_along(f), f, drop = FALSE)
  last_i <- vapply(
    idx,
    function(i) {
      if (length(i) == 0L) {
        return(NA_integer_)
      }
      ord <- order(x[i], y[i], na.last = FALSE)
      i[ord[length(ord)]]
    },
    integer(1L)
  )
  keys <- y[last_i]
  factor(f, levels = levels(f)[order(keys, decreasing = desc, na.last = TRUE)])
}

#' @keywords internal
#' @noRd
empty_final_table <- function() {
  data.table::data.table(
    parents = character(0),
    ids = character(0),
    labels = character(0),
    sample = character(0),
    species = character(0),
    values = numeric(0)
  )
}

#' @keywords internal
#' @noRd
empty_literature_hierarchy <- function() {
  data.table::data.table(
    parents = NA_character_,
    ids = NA_character_,
    labels = NA_character_,
    sample = NA_character_,
    species = NA_character_,
    values = 0
  )
}

#' Normalize chemical class labels for hierarchy construction
#'
#' @param dataframe Data frame or `data.table` of features/compounds.
#' @param type Either `"analysis"` or `"literature"`.
#'
#' @return Normalized `data.table` with `best_candidate_1..3` and
#'   `chemical_pathway`.
#' @keywords internal
#' @noRd
normalize_hierarchy_input <- function(dataframe, type) {
  dt_in <- data.table::copy(data.table::as.data.table(dataframe))
  if (nrow(dt_in) == 0L) {
    return(dt_in)
  }
  if (type == "analysis" && "id" %in% names(dt_in)) {
    dt_in <- dt_in[is.na(id) | (!is.na(sample) & id == sample)]
  }
  dt_in <- dt_in[!is.na(species) & !is.na(sample)]
  if (nrow(dt_in) == 0L) {
    return(dt_in)
  }

  if (type == "analysis") {
    has_smi <- !is.na(dt_in$smiles_2D)
    dt_in[, best_candidate_1 := ifelse(has_smi, best_candidate_1, "Other")]
    dt_in[,
      best_candidate_2 := ifelse(
        has_smi,
        best_candidate_2,
        paste(best_candidate_1, "notAnnotated", sep = " ")
      )
    ]
    dt_in[,
      best_candidate_3 := ifelse(
        has_smi,
        best_candidate_3,
        paste(best_candidate_2, "notAnnotated", sep = " ")
      )
    ]
    dt_in[,
      best_candidate_2 := ifelse(
        !is.na(best_candidate_2) & best_candidate_2 != "notClassified",
        best_candidate_2,
        paste(best_candidate_1, "notClassified", sep = " ")
      )
    ]
    dt_in[,
      best_candidate_3 := ifelse(
        !is.na(best_candidate_3) & best_candidate_3 != "notClassified",
        best_candidate_3,
        paste(best_candidate_2, "notClassified", sep = " ")
      )
    ]
    is_unclass1 <- !is.na(dt_in$best_candidate_1) &
      dt_in$best_candidate_1 == "notClassified"
    is_unclass3 <- !is.na(dt_in$best_candidate_3) &
      dt_in$best_candidate_3 == "notClassified notClassified notClassified"
    is_unclass <- is_unclass1 | is_unclass3
    dt_in[
      is_unclass,
      `:=`(
        best_candidate_1 = "Other",
        best_candidate_2 = "Other notClassified",
        best_candidate_3 = "Other notClassified notClassified"
      )
    ]
    dt_in[
      is.na(best_candidate_1) | best_candidate_1 == "notAnnotated",
      best_candidate_1 := "Other"
    ]
    dt_in[, chemical_pathway := best_candidate_1]

    is_not_conf <- grepl("notConfident", dt_in$best_candidate_2, fixed = TRUE) |
      grepl("notConfident", dt_in$best_candidate_1, fixed = TRUE)
    df_not_conf <- dt_in[is_not_conf]
    if (nrow(df_not_conf) > 0L) {
      df_not_conf[, `:=`(
        smiles_2D = NA_character_,
        best_candidate_1 = "Other",
        best_candidate_2 = "Other notConfident",
        best_candidate_3 = "Other notConfident notConfident",
        chemical_pathway = "Other",
        inchikey_2D = NA_character_
      )]
      ord_cols <- intersect(
        c("comparison_score", "intensity"),
        names(df_not_conf)
      )
      if (length(ord_cols) > 0L) {
        data.table::setorderv(
          df_not_conf,
          cols = ord_cols,
          order = rep(-1L, length(ord_cols)),
          na.last = TRUE
        )
      }
      dedup_cols <- intersect(c("id", "peak_id", "sample"), names(df_not_conf))
      if (length(dedup_cols) > 0L) {
        df_not_conf <- unique(df_not_conf, by = dedup_cols)
      }
    }
    dataframe2 <- data.table::rbindlist(
      list(dt_in[!is_not_conf], df_not_conf),
      use.names = TRUE,
      fill = TRUE
    )
  } else {
    dataframe2 <- dt_in
    is_not_pw <- is.na(dataframe2$best_candidate_1) |
      dataframe2$best_candidate_1 %in%
        c("notAnnotated", "notClassified", "notConfident")
    dataframe2[is_not_pw, best_candidate_1 := "Other"]
    dataframe2[
      is.na(best_candidate_2),
      best_candidate_2 := paste(best_candidate_1, "notClassified", sep = " ")
    ]
    dataframe2[
      is.na(best_candidate_3),
      best_candidate_3 := paste(best_candidate_2, "notClassified", sep = " ")
    ]
    dataframe2[, chemical_pathway := best_candidate_1]
  }

  same_23 <- !is.na(dataframe2$best_candidate_3) &
    !is.na(dataframe2$best_candidate_2) &
    dataframe2$best_candidate_3 == dataframe2$best_candidate_2
  dataframe2[same_23, best_candidate_3 := paste(best_candidate_3, "sub")]
  dataframe2
}

#' Prepare chemical class hierarchy for sunburst/treemap and histogram plots
#'
#' @param dataframe Data frame or `data.table` of features/compounds.
#' @param type Either `"analysis"` or `"literature"`.
#' @param detector Detector type (`"ms"`, `"cad"`, `"pda"`, or `"bpi"`).
#' @param rescale Logical; whether to rescale values to sum to `1` per sample
#'   and species.
#'
#' @return A `data.table` with hierarchical `parents`, `ids`, `labels`,
#'   `sample`, `species`, and `values`.
#' @keywords internal
#' @noRd
prepare_hierarchy <- function(
  dataframe,
  type = "analysis",
  detector = "ms",
  rescale = FALSE
) {
  stopifnot(
    "'type' must be either 'analysis' or 'literature'" = type %in%
      c("analysis", "literature")
  )

  normalized <- normalize_hierarchy_input(dataframe, type = type)
  weighted <- weight_hierarchy_records(
    normalized,
    type = type,
    detector = detector
  )
  collapsed <- collapse_hierarchy_overflow(
    weighted,
    max_pathways = length(microshades),
    max_superclasses = 4L
  )
  rollup_hierarchy_tree(
    collapsed,
    rescale = if (type == "analysis") rescale else FALSE
  )
}
