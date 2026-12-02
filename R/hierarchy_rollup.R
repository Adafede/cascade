#' Aggregate leaf feature/compound counts per class node
#'
#' @param table_joined Joined `data.table` from `build_hierarchy_genealogy()`.
#' @param type Either `"analysis"` or `"literature"`.
#'
#' @return Summarized `data.table` of node counts.
#' @keywords internal
#' @noRd
aggregate_hierarchy_leaves <- function(table_joined, type) {
  if (type == "analysis") {
    table_sub <- unique(table_joined[, list(
      feature_id,
      smiles_2D,
      inchikey_2D,
      score_biological,
      score_chemical,
      score_final,
      best_candidate_organism,
      labels,
      ids,
      chemical_pathway,
      parents,
      sample,
      intensity,
      species,
      n
    )])
    table_sub[, values := .N, by = c("parents", "ids", "labels", "sample")]
    table_1_1 <- unique(table_sub[, list(
      chemical_pathway,
      parents,
      ids,
      labels,
      values,
      sample,
      intensity,
      species,
      n
    )])
    table_1_1[,
      values_2 := sum(values),
      by = c("chemical_pathway", "parents", "ids", "sample")
    ]
  } else {
    table_joined[, values := .N, by = c("parents", "ids", "labels", "organism")]
    table_1_1 <- unique(table_joined[, list(
      chemical_pathway,
      parents,
      ids,
      labels,
      values,
      organism,
      sample,
      n
    )])
    table_1_1[,
      values_2 := sum(values),
      by = c("chemical_pathway", "parents", "ids", "organism")
    ]
  }
  table_1_1
}

#' Rank top pathways and superclasses and collapse overflow into Other
#'
#' @param table_1_1 Aggregated leaf table from `aggregate_hierarchy_leaves()`.
#' @param children_1 Superclass node table from `build_hierarchy_genealogy()`.
#' @param dataframe2 Normalized hierarchy input table.
#' @param genealogy Full genealogy table from `build_hierarchy_genealogy()`.
#'
#' @return Named list with `genealogy_new_med_4`, `low_medium_table_1_a`, and
#'   `missing_children_1`.
#' @keywords internal
#' @noRd
rank_hierarchy_groups <- function(
  table_1_1,
  children_1,
  dataframe2,
  genealogy
) {
  t1_dist <- unique(table_1_1[, list(
    chemical_pathway,
    parents,
    ids,
    labels,
    values_2,
    n
  )])
  tp_join <- dt_inner_join(t1_dist, t1_dist, by = c("ids" = "parents"))
  tp_join <- unique(tp_join[
    !grepl("-", parents),
    list(
      chemical_pathway = chemical_pathway.x,
      parents = parents,
      ids = ids,
      labels = labels.x,
      values_2 = values_2.y,
      n.x = n.x
    )
  ])
  tp_join[,
    values_3 := sum(!is.na(values_2)) / as.numeric(n.x),
    by = c("chemical_pathway", "parents")
  ]
  tp_join <- unique(tp_join[
    parents != "",
    list(chemical_pathway, parents, values_3)
  ])
  data.table::setorder(tp_join, -values_3, na.last = TRUE)
  if (nrow(tp_join) > length(microshades)) {
    tp_join <- utils::head(tp_join, length(microshades))
  }
  top_parents_table <- unique(tp_join[, list(
    chemical_pathway = chemical_pathway,
    parents = "",
    ids = parents,
    labels = parents,
    new_labels = parents
  )])
  top_parents <- top_parents_table$labels

  table_2 <- table_1_1[,
    list(sum = sum(values)),
    keyby = c("chemical_pathway", "parents")
  ]
  data.table::setkey(table_2, NULL)

  t3_join <- dt_inner_join(table_2, children_1, by = c("parents" = "ids"))
  t3_join[, n := sum(sum), by = c("chemical_pathway.y", "i.parents")]
  t3_join[i.parents == "Other", n := n + 666]
  table_3 <- t3_join[, list(
    chemical_pathway = chemical_pathway.y,
    parents = i.parents,
    ids = parents,
    labels = labels,
    sum = sum,
    n = n
  )]

  t3_1 <- unique(
    table_3,
    by = c("chemical_pathway", "parents", "ids", "labels")
  )
  data.table::setorder(t3_1, -n, labels, na.last = TRUE)
  table_3_1 <- utils::head(t3_1, 4L)[, list(
    chemical_pathway,
    parents,
    ids,
    labels
  )]

  tm <- table_3[parents %in% top_parents]
  tm <- unique(tm, by = c("chemical_pathway", "parents", "ids", "labels"))
  data.table::setorder(tm, -sum, labels, na.last = TRUE)
  tm[, row_number := seq_len(.N), by = "parents"]
  top_medium_table <- unique(tm[
    row_number <= 4L,
    list(chemical_pathway, parents, ids, labels, new_labels = labels)
  ])

  excl <- data.table::rbindlist(
    list(
      table_3_1,
      top_medium_table[, list(chemical_pathway, parents, ids, labels)]
    ),
    use.names = TRUE,
    fill = TRUE
  )
  low_medium_table <- unique(
    table_3[!excl, on = c("chemical_pathway", "parents", "ids", "labels")][
      !is.na(parents),
      list(chemical_pathway, parents, ids, labels)
    ]
  )

  lm_top <- low_medium_table[parents %in% top_parents]
  low_medium_table_1_a <- unique(lm_top[, list(
    chemical_pathway = chemical_pathway,
    parents = parents,
    ids = paste(parents, paste(parents, "Other"), sep = "-"),
    labels = paste(parents, "Other"),
    new_labels = paste(parents, "Other")
  )])
  low_medium_table_1_b <- unique(lm_top[, list(
    chemical_pathway = chemical_pathway,
    parents = paste(parents, paste(parents, "Other"), sep = "-"),
    ids = paste(paste(parents, "Other"), labels, sep = "-"),
    labels = labels,
    new_labels = labels
  )])
  low_medium_table_1 <- unique(data.table::rbindlist(
    list(low_medium_table_1_a, low_medium_table_1_b),
    use.names = TRUE
  ))

  lm_not_top <- low_medium_table[!parents %in% top_parents]
  low_medium_table_2 <- unique(lm_not_top[, list(
    chemical_pathway = chemical_pathway,
    parents = "Other",
    ids = paste("Other", paste("Other", parents), sep = "-"),
    labels = labels,
    new_labels = paste("Other", parents)
  )])

  if (nrow(low_medium_table_2) > 0L && !("Other" %in% top_parents_table$ids)) {
    top_parents_table <- data.table::rbindlist(
      list(
        top_parents_table,
        data.table::data.table(
          chemical_pathway = "Other",
          parents = "",
          ids = "Other",
          labels = "Other",
          new_labels = "Other"
        )
      ),
      use.names = TRUE,
      fill = TRUE
    )
  }

  genealogy_new_med <- unique(data.table::rbindlist(
    list(
      top_parents_table,
      top_medium_table,
      low_medium_table_2,
      low_medium_table_1
    ),
    use.names = TRUE,
    fill = TRUE
  ))

  table_next <- genealogy[
    !labels %in% genealogy_new_med$labels &
      parents %in% top_medium_table$ids &
      parents != ""
  ]
  if (nrow(table_next) > 0L) {
    table_next[,
      new_labels := trimws(paste(
        gsub("^([^-]*)-(.*)", "", parents),
        labels
      ))
    ]
    table_next[,
      ids := paste(
        gsub("^([^-]*)-(.*)", "\\2", parents),
        new_labels,
        sep = "-"
      )
    ]
    table_next[grepl("^Other", parents), new_labels := labels]
  } else {
    table_next[, new_labels := character(0)]
  }

  genealogy_new_med_2 <- unique(data.table::rbindlist(
    list(genealogy_new_med, table_next),
    use.names = TRUE,
    fill = TRUE
  ))

  tc_labels <- genealogy[!labels %in% genealogy_new_med$ids, list(labels)]
  tc_join1 <- dt_left_join(tc_labels, genealogy_new_med_2)
  tc_join1 <- tc_join1[grepl("-", parents)]
  tc_join2 <- dt_inner_join(
    tc_join1,
    genealogy,
    by = c("parents" = "ids")
  )
  table_children <- tc_join2[, list(
    chemical_pathway = chemical_pathway.x,
    parents = parents,
    ids = ids,
    labels = labels.x,
    new_labels = new_labels
  )]

  table_other <- unique(genealogy_new_med_2[
    grepl(" Other-", ids),
    list(chemical_pathway, ids = parents)
  ])
  if (nrow(table_other) > 0L) {
    table_other[, `:=`(
      parents = gsub("-.*", "\\1", ids),
      labels = gsub(".*-", "\\1", ids)
    )]
    table_other[, new_labels := labels]
  } else {
    table_other[, `:=`(
      parents = character(0),
      labels = character(0),
      new_labels = character(0)
    )]
  }

  genealogy_new_med_3 <- unique(data.table::rbindlist(
    list(genealogy_new_med_2, table_children, table_other),
    use.names = TRUE,
    fill = TRUE
  ))

  df2_23 <- unique(dataframe2[, list(
    best_candidate_3 = as.character(best_candidate_3),
    best_candidate_2 = as.character(best_candidate_2)
  )])

  mc1_base <- unique(genealogy_new_med_3[
    grepl(" Other$", parents),
    list(chemical_pathway, parents = ids, best_candidate_2 = labels)
  ])
  mc1_join <- dt_left_join(mc1_base, df2_23)
  missing_children_1 <- mc1_join[, list(
    chemical_pathway = as.character(chemical_pathway),
    parents = parents,
    ids = paste(best_candidate_2, best_candidate_3, sep = "-"),
    labels = best_candidate_3,
    new_labels = best_candidate_3
  )]
  missing_children_1 <- strip_trailing_na(missing_children_1)

  mc2_base <- unique(genealogy_new_med_3[
    grepl("^Other", parents),
    list(chemical_pathway, parents = ids, best_candidate_2 = labels)
  ])
  mc2_join <- dt_left_join(mc2_base, df2_23)
  missing_children_2 <- unique(mc2_join[, list(
    chemical_pathway = as.character(chemical_pathway),
    parents = parents,
    ids = paste(best_candidate_2, best_candidate_3, sep = "-"),
    labels = best_candidate_3,
    new_labels = best_candidate_3
  )])
  missing_children_2 <- strip_trailing_na(missing_children_2)
  missing_children_2 <- missing_children_2[!is.na(labels)]

  missing_children <- data.table::rbindlist(
    list(missing_children_1, missing_children_2),
    use.names = TRUE,
    fill = TRUE
  )

  genealogy_new_med_3[, chemical_pathway := as.character(chemical_pathway)]
  genealogy_new_med_4 <- unique(data.table::rbindlist(
    list(genealogy_new_med_3, missing_children),
    use.names = TRUE,
    fill = TRUE
  )[, list(chemical_pathway, parents, ids, labels, new_labels)])
  genealogy_new_med_4[, link := gsub("-.*", "", ids)]

  list(
    genealogy_new_med_4 = genealogy_new_med_4,
    low_medium_table_1_a = low_medium_table_1_a,
    missing_children_1 = missing_children_1
  )
}

#' Roll up leaf intensities/counts across ranked hierarchy levels
#'
#' @param dataframe2 Normalized hierarchy input table.
#' @param genealogy_new_med_4 Pruned genealogy table from
#'   `rank_hierarchy_groups()`.
#' @param low_medium_table_1_a Pathway "Other" node definitions.
#' @param missing_children_1 Class nodes under pathway "Other".
#' @param type Either `"analysis"` or `"literature"`.
#' @param detector Detector type (`"ms"` or `"cad"`).
#' @param rescale Logical; rescale hierarchy values so roots sum to `1`.
#'
#' @return A `data.table` with `parents`, `ids`, `labels`, `sample`, `species`,
#'   and `values`.
#' @keywords internal
#' @noRd
rollup_hierarchy_values <- function(
  dataframe2,
  genealogy_new_med_4,
  low_medium_table_1_a,
  missing_children_1,
  type,
  detector,
  rescale
) {
  df2_sp <- dataframe2[!is.na(species)]
  df2_sp[, `:=`(
    best_candidate_3 = as.character(best_candidate_3),
    chemical_pathway = as.character(chemical_pathway)
  )]

  table_new <- dt_full_join(
    df2_sp,
    genealogy_new_med_4,
    by = c(
      "best_candidate_2" = "link",
      "best_candidate_3" = "labels",
      "chemical_pathway" = "chemical_pathway"
    )
  )

  if (type == "analysis") {
    if (nrow(table_new) > 0L) {
      table_new <- table_new[is.na(id) | (!is.na(sample) & id == sample)]
    } else {
      table_new[, `:=`(integral = NA_real_, new_labels = NA_character_)]
    }
    if (detector == "cad") {
      table_new[, intensity := integral]
    }
    table_new <- unique(table_new[, list(
      feature_id,
      smiles_2D,
      inchikey_2D,
      score_biological,
      score_chemical,
      score_final,
      best_candidate_organism,
      labels = new_labels,
      ids,
      parents,
      sample,
      intensity,
      species
    )])
    table_new[, values := .N, by = c("parents", "ids", "sample", "intensity")]
    table_1_new <- unique(table_new[
      !is.na(ids),
      list(parents, ids, labels, values, sample, intensity, species)
    ])
  } else {
    table_new[, labels := best_candidate_3]
    table_new[, values := .N, by = c("parents", "ids", "sample")]
    table_1_new <- unique(table_new[
      !is.na(ids),
      list(parents, ids, labels, values, sample, organism, species)
    ])
  }

  table_1_new[, labels := as.character(labels)]
  additional_row <- table_1_new[labels == "Other other"]
  if (nrow(additional_row) > 0L) {
    additional_row[, `:=`(
      parents = "Other-Other other",
      ids = "Other other - Other other other",
      labels = "Other other other"
    )]
  }
  table_1_1_new <- data.table::rbindlist(
    list(table_1_new, additional_row),
    use.names = TRUE,
    fill = TRUE
  )

  final_table_3_1 <- unique(table_1_1_new[
    ids %in% low_medium_table_1_a$ids,
    list(parents, ids, labels)
  ])

  val_col <- if (type == "analysis") "intensity" else "values"
  ft4_sub <- table_1_1_new[
    grepl("-", parents) & parents %in% missing_children_1$parents
  ]
  if (nrow(ft4_sub) > 0L) {
    final_table_4_1 <- ft4_sub[,
      list(values = sum(get(val_col))),
      keyby = c("parents", "ids", "labels", "sample", "species")
    ][!is.na(labels)]
    data.table::setkey(final_table_4_1, NULL)
    final_table_4_1[, join := gsub("-.*", "", parents)]
  } else {
    final_table_4_1 <- empty_final_table(with_join = TRUE)
  }

  final_table_4 <- final_table_4_1[, list(
    parents,
    ids,
    labels,
    sample,
    species,
    values
  )]

  ft3_2_join <- dt_inner_join(
    final_table_3_1,
    final_table_4_1,
    by = c("labels" = "join")
  )
  if (nrow(ft3_2_join) > 0L) {
    ft3_2_join[,
      labels_clean := gsub(
        "([a-zA-Z]|\\))(-)([a-zA-Z]|[0-9])(.*)",
        "\\1",
        ids.y
      )
    ]
    final_table_3_2 <- ft3_2_join[,
      list(values = sum(values)),
      keyby = list(
        parents = ids.x,
        ids = parents.y,
        labels = labels_clean,
        sample = sample,
        species = species
      )
    ]
    data.table::setkey(final_table_3_2, NULL)
  } else {
    final_table_3_2 <- empty_final_table()
  }

  ft3_3_sub <- table_1_1_new[
    !is.na(species) &
      grepl("-", parents) &
      !parents %in% missing_children_1$parents
  ]
  if (nrow(ft3_3_sub) > 0L) {
    final_table_3_3 <- ft3_3_sub[,
      list(values = sum(get(val_col))),
      keyby = c("parents", "ids", "labels", "sample", "species")
    ]
    data.table::setkey(final_table_3_3, NULL)
  } else {
    final_table_3_3 <- empty_final_table()
  }

  final_table_3 <- unique(data.table::rbindlist(
    list(final_table_3_3, final_table_3_2),
    use.names = TRUE,
    fill = TRUE
  ))
  if (nrow(final_table_3) > 0L) {
    data.table::setorder(final_table_3, parents, ids, na.last = TRUE)
  }

  t11_base <- unique(table_1_1_new[, list(parents, ids, labels)])
  ft2_join <- dt_left_join(
    t11_base,
    final_table_3[, list(values, sample, parents, species)],
    by = c("ids" = "parents")
  )
  final_table_2 <- ft2_join[,
    list(values = sum(values)),
    keyby = c("parents", "ids", "labels", "sample", "species")
  ][!is.na(values)]
  data.table::setkey(final_table_2, NULL)

  ft1_join <- dt_left_join(
    t11_base,
    final_table_2[, list(values, sample, parents, species)],
    by = c("ids" = "parents")
  )
  final_table_1 <- ft1_join[
    !is.na(values),
    list(values = sum(values)),
    keyby = c("parents", "ids", "labels", "sample", "species")
  ]
  data.table::setkey(final_table_1, NULL)

  final_table <- data.table::rbindlist(
    list(final_table_1, final_table_2, final_table_3, final_table_4),
    use.names = TRUE,
    fill = TRUE
  )[!is.na(sample)]

  if (type == "analysis" && nrow(final_table) > 0L) {
    if (rescale) {
      final_table[,
        values := {
          root_tot <- sum(values[parents == ""], na.rm = TRUE)
          if (is.finite(root_tot) && root_tot > 0) values / root_tot else values
        },
        by = c("sample", "species")
      ]
    } else {
      final_table[, values := values / 3, by = "sample"]
    }
  }

  final_table
}

#' @keywords internal
#' @noRd
prepare_literature_hierarchy <- function(dt, full_species_name = TRUE) {
  dt[, `:=`(
    best_candidate_1 = chemical_pathway,
    best_candidate_2 = chemical_superclass,
    best_candidate_3 = chemical_class,
    organism = if (full_species_name) {
      taxaLabels
    } else {
      gsub(" .*", "", taxaLabels)
    }
  )]
  dt[, `:=`(sample = organism, species = organism)]
  drop_cols <- intersect(
    c("taxa", "taxaLabels", "references", "referencesLabels"),
    names(dt)
  )
  if (length(drop_cols) > 0L) {
    dt[, (drop_cols) := NULL]
  }
  prepare_hierarchy(dataframe = unique(dt), type = "literature")
}

#' Build literature hierarchies across a list of tables
#'
#' @param xs List of data frames / `data.table` objects.
#' @param comparison Optional comparison taxon string(s).
#'
#' @return A list of hierarchy `data.table` objects.
#' @keywords internal
#' @noRd
hierarchies_progress <- function(xs, comparison = NULL) {
  has_multiword_comp <- !is.null(comparison) &&
    !all(is.na(comparison)) &&
    all(grepl("\\W+", comparison))

  lapply(xs, function(x) {
    dt <- data.table::copy(data.table::as.data.table(x))
    if (nrow(dt) != 0L) {
      prepare_literature_hierarchy(dt, full_species_name = has_multiword_comp)
    } else {
      empty_literature_hierarchy()
    }
  })
}

#' Build grouped literature hierarchies across a list of tables
#'
#' @param xs List of data frames / `data.table` objects.
#'
#' @return A list of grouped hierarchy `data.table` objects.
#' @keywords internal
#' @noRd
hierarchies_grouped_progress <- function(xs) {
  lapply(xs, function(x) {
    dt <- data.table::copy(data.table::as.data.table(x))
    if (nrow(dt) != 0L) {
      non_var_taxa <- unique(dt[!grepl("var. ", taxaLabels), list(taxa)])
      if (nrow(non_var_taxa) != 1L) {
        prepare_literature_hierarchy(dt)
      } else {
        NULL
      }
    } else {
      empty_literature_hierarchy()
    }
  })
}
