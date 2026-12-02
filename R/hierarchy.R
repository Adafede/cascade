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

#' Dense rank of a vector (base R replacement for tidytable::dense_rank)
#'
#' @param x Vector to rank.
#'
#' @return Integer vector of dense ranks (`1..K`).
#' @keywords internal
#' @noRd
dense_rank_base <- function(x) {
  match(x, sort(unique(x)))
}

#' @keywords internal
#' @noRd
strip_trailing_na <- function(dt, na_literal = FALSE) {
  for (col in names(dt)) {
    val <- gsub("-NA$", "", dt[[col]])
    if (na_literal) {
      val[val == "NA"] <- NA_character_
    }
    data.table::set(dt, j = col, value = val)
  }
  dt
}

#' @keywords internal
#' @noRd
empty_final_table <- function(with_join = FALSE) {
  dt <- data.table::data.table(
    parents = character(0),
    ids = character(0),
    labels = character(0),
    sample = character(0),
    species = character(0),
    values = numeric(0)
  )
  if (with_join) {
    dt[, join := character(0)]
  }
  dt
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
    is_unclass3 <- !is.na(dt_in$best_candidate_3) &
      dt_in$best_candidate_3 == "notClassified notClassified notClassified"
    dt_in[
      is_unclass3,
      `:=`(
        best_candidate_1 = "Other",
        best_candidate_2 = "Other notClassified",
        best_candidate_3 = "Other notClassified notClassified"
      )
    ]
    dt_in[, chemical_pathway := best_candidate_1]

    is_not_conf <- grepl("notConfident", dt_in$best_candidate_2)
    df_not_conf <- dt_in[is_not_conf]
    if (nrow(df_not_conf) > 0L) {
      df_not_conf[, `:=`(
        smiles_2D = NA_character_,
        best_candidate_1 = "Other",
        best_candidate_2 = "Other notConfident",
        best_candidate_3 = "Other notConfident notConfident",
        inchikey_2D = NA_character_
      )]
      data.table::setorder(
        df_not_conf,
        -comparison_score,
        -intensity,
        na.last = TRUE
      )
      df_not_conf <- unique(df_not_conf, by = c("id", "peak_id", "sample"))
    }
    dataframe2 <- data.table::rbindlist(
      list(dt_in[!is_not_conf], df_not_conf),
      use.names = TRUE,
      fill = TRUE
    )
  } else {
    dataframe2 <- dt_in
    dataframe2[is.na(best_candidate_1), best_candidate_1 := "Other"]
    dataframe2[
      is.na(best_candidate_2),
      best_candidate_2 := paste(best_candidate_1, "notClassified", sep = " ")
    ]
    dataframe2[
      is.na(best_candidate_3),
      best_candidate_3 := paste(best_candidate_2, "notClassified", sep = " ")
    ]
    dataframe2[,
      chemical_pathway := ifelse(
        grepl("not", best_candidate_1),
        "Other",
        best_candidate_1
      )
    ]
  }

  same_23 <- !is.na(dataframe2$best_candidate_3) &
    !is.na(dataframe2$best_candidate_2) &
    dataframe2$best_candidate_3 == dataframe2$best_candidate_2
  dataframe2[same_23, best_candidate_3 := paste(best_candidate_3, "sub")]
  dataframe2
}

#' Build parent-child chemical hierarchy genealogy table
#'
#' @param dataframe2 Normalized `data.table` from `normalize_hierarchy_input()`.
#'
#' @return Named list with `children_1`, `genealogy`, and `table_joined`.
#' @keywords internal
#' @noRd
build_hierarchy_genealogy <- function(dataframe2) {
  clean_other <- function(x) {
    x <- gsub("notAnnotated", "Other", x, fixed = TRUE)
    x <- gsub("notClassified", "Other", x, fixed = TRUE)
    gsub("notConfident", "Other", x, fixed = TRUE)
  }

  parents <- unique(dataframe2[, list(
    labels = clean_other(best_candidate_1),
    ids = clean_other(best_candidate_1),
    chemical_pathway = chemical_pathway,
    parents = ""
  )])

  children_1 <- unique(dataframe2[, list(
    best_candidate_1,
    best_candidate_2,
    chemical_pathway
  )])
  children_1[, ids := paste(best_candidate_1, best_candidate_2, sep = "-")]
  children_1 <- unique(children_1[, list(
    labels = best_candidate_2,
    ids,
    chemical_pathway,
    parents = gsub("-.*", "", ids)
  )])
  children_1 <- strip_trailing_na(children_1)
  children_1 <- unique(children_1[!is.na(labels)])

  children_2_pre <- unique(dataframe2[, list(
    best_candidate_2,
    best_candidate_3,
    chemical_pathway
  )])
  children_2_pre[, ids := paste(best_candidate_2, best_candidate_3, sep = "-")]
  children_2_pre <- unique(children_2_pre[, list(
    labels = best_candidate_3,
    ids,
    join = gsub(
      "([a-zA-Z]|\\))(-)([a-zA-Z]|[0-9])(.*)",
      "\\1",
      best_candidate_2
    ),
    chemical_pathway
  )])
  children_2_pre <- strip_trailing_na(children_2_pre, na_literal = TRUE)

  c2_joined <- dt_full_join(
    children_2_pre,
    children_1,
    by = c("join" = "labels", "chemical_pathway" = "chemical_pathway")
  )
  children_2 <- unique(c2_joined[
    !is.na(labels),
    list(
      ids = ids.x,
      labels = labels,
      parents = ids.y,
      chemical_pathway = chemical_pathway
    )
  ])

  genealogy <- unique(data.table::rbindlist(
    list(parents, children_1, children_2),
    use.names = TRUE,
    fill = TRUE
  ))
  genealogy[, n := .N, by = "ids"]
  genealogy <- genealogy[parents != "" | !is.na(ids) | !is.na(labels)]

  df2_ids <- data.table::copy(dataframe2)
  df2_ids[,
    ids := gsub("-NA$", "", paste0(best_candidate_2, "-", best_candidate_3))
  ]
  df2_ids[ids == "NA", ids := NA_character_]

  list(
    children_1 = children_1,
    genealogy = genealogy,
    table_joined = dt_full_join(df2_ids, genealogy)
  )
}

#' Prepare chemical class hierarchy for sunburst/treemap and histogram plots
#'
#' @param dataframe Data frame or `data.table` of features/compounds.
#' @param type Either `"analysis"` or `"literature"`.
#' @param detector Detector type (`"ms"` or `"cad"`).
#' @param rescale Logical; whether to rescale values to 100% per sample.
#'
#' @return A `data.table` with hierarchical `parents`, `ids`, `labels`, and
#'   `values`.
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

  dataframe2 <- normalize_hierarchy_input(dataframe, type = type)
  gen <- build_hierarchy_genealogy(dataframe2)
  table_1_1 <- aggregate_hierarchy_leaves(gen$table_joined, type = type)
  ranked <- rank_hierarchy_groups(
    table_1_1 = table_1_1,
    children_1 = gen$children_1,
    dataframe2 = dataframe2,
    genealogy = gen$genealogy
  )
  rollup_hierarchy_values(
    dataframe2 = dataframe2,
    genealogy_new_med_4 = ranked$genealogy_new_med_4,
    low_medium_table_1_a = ranked$low_medium_table_1_a,
    missing_children_1 = ranked$missing_children_1,
    type = type,
    detector = detector,
    rescale = rescale
  )
}
