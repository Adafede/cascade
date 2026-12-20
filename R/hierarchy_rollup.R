#' Attribute weights to normalized hierarchy records
#'
#' For `type = "literature"`, each record carries weight `1`. For
#' `type = "analysis"`, `detector = "ms"` uses `intensity`, while detector
#' peak-based modes (`"cad"`, `"pda"`, `"bpi"`) attribute each peak's area once
#' per peak and split it equally across its correlated features (`area / .N`).
#'
#' @param dt Normalized `data.table` from `normalize_hierarchy_input()`.
#' @param type Either `"analysis"` or `"literature"`.
#' @param detector Detector type (`"ms"`, `"cad"`, `"pda"`, or `"bpi"`).
#'
#' @return `data.table` with `sample`, `species`, `pathway`, `superclass`,
#'   `class`, and `weight`.
#' @keywords internal
#' @noRd
weight_hierarchy_records <- function(dt, type, detector = "ms") {
  empty_w <- data.table::data.table(
    sample = character(0),
    species = character(0),
    pathway = character(0),
    superclass = character(0),
    class = character(0),
    weight = numeric(0)
  )
  if (nrow(dt) == 0L) {
    return(empty_w)
  }

  work <- data.table::copy(dt)
  if (type == "literature") {
    work[, weight := 1]
  } else if (detector == "ms") {
    w_raw <- if ("intensity" %in% names(work)) {
      as_numeric_clean(work$intensity)
    } else {
      rep(0, nrow(work))
    }
    work[, weight := w_raw]
  } else {
    dedup_cols <- intersect(
      c(
        "sample",
        "species",
        "mode",
        "peak_id",
        "feature_id",
        "smiles_2D",
        "inchikey_2D",
        "best_candidate_1",
        "best_candidate_2",
        "best_candidate_3"
      ),
      names(work)
    )
    if (length(dedup_cols) > 0L) {
      work <- unique(work, by = dedup_cols)
    }
    area_vec <- if ("integral" %in% names(work) && !all(is.na(work$integral))) {
      as_numeric_clean(work$integral)
    } else if ("peak_area" %in% names(work)) {
      as_numeric_clean(work$peak_area)
    } else {
      rep(0, nrow(work))
    }
    work[, weight := area_vec]
    if ("peak_id" %in% names(work)) {
      pk_cols <- intersect(
        c("sample", "species", "mode", "peak_id"),
        names(work)
      )
      has_pk <- !is.na(work$peak_id)
      if (any(has_pk)) {
        work[has_pk, weight := weight / .N, by = pk_cols]
      }
    }
  }

  work[is.na(weight), weight := 0]
  work <- work[is.finite(weight) & weight >= 0]
  if (nrow(work) == 0L) {
    return(empty_w)
  }

  work[, list(
    sample = as.character(sample),
    species = as.character(species),
    pathway = as.character(best_candidate_1),
    superclass = as.character(best_candidate_2),
    class = as.character(best_candidate_3),
    weight = as.numeric(weight)
  )]
}

#' Rank pathways/superclasses and collapse overflow into Other nodes
#'
#' Retains up to `max_pathways` non-`"Other"` pathways and `max_superclasses`
#' superclasses per pathway by summed weight with deterministic alphabetical
#' tie-breaking. Overflow pathways and superclasses are folded into `"Other"`
#' and `"<Pathway> Other"` without dropping any weight.
#'
#' @param weighted_dt `data.table` from `weight_hierarchy_records()`.
#' @param max_pathways Integer(1) maximum top-level non-`"Other"` pathways.
#' @param max_superclasses Integer(1) maximum direct superclasses per pathway.
#'
#' @return `data.table` with `sample`, `species`, `l1`, `l2`, `l3`, `l4`, and
#'   `weight`.
#' @keywords internal
#' @noRd
collapse_hierarchy_overflow <- function(
  weighted_dt,
  max_pathways = length(microshades),
  max_superclasses = 4L
) {
  empty_c <- data.table::data.table(
    sample = character(0),
    species = character(0),
    l1 = character(0),
    l2 = character(0),
    l3 = character(0),
    l4 = character(0),
    weight = numeric(0)
  )
  if (nrow(weighted_dt) == 0L) {
    return(empty_c)
  }

  non_other <- weighted_dt[pathway != "Other"]
  top_pathways <- if (nrow(non_other) > 0L) {
    pw_rank <- non_other[, list(total_w = sum(weight)), by = "pathway"]
    data.table::setorder(pw_rank, -total_w, pathway)
    utils::head(pw_rank$pathway, max_pathways)
  } else {
    character(0L)
  }

  parts <- list()

  in_top <- weighted_dt[pathway %in% top_pathways]
  if (nrow(in_top) > 0L) {
    sup_rank <- in_top[,
      list(total_w = sum(weight)),
      by = c("pathway", "superclass")
    ]
    data.table::setorder(sup_rank, pathway, -total_w, superclass)
    sup_rank[, rk := seq_len(.N), by = "pathway"]
    top_sup <- sup_rank[
      rk <= max_superclasses,
      list(pathway, superclass, is_top_sup = TRUE)
    ]
    in_top <- dt_left_join(in_top, top_sup, by = c("pathway", "superclass"))
    in_top[, is_top_sup := !is.na(is_top_sup) & is_top_sup]
    parts <- c(
      parts,
      list(in_top[, list(
        sample = sample,
        species = species,
        l1 = pathway,
        l2 = ifelse(is_top_sup, superclass, paste(pathway, "Other")),
        l3 = ifelse(is_top_sup, class, superclass),
        l4 = ifelse(is_top_sup, NA_character_, class),
        weight = weight
      )])
    )
  }

  in_other <- weighted_dt[!(pathway %in% top_pathways)]
  if (nrow(in_other) > 0L) {
    in_other[, other_l2 := ifelse(pathway == "Other", superclass, pathway)]
    o2_rank <- in_other[, list(total_w = sum(weight)), by = "other_l2"]
    data.table::setorder(o2_rank, -total_w, other_l2)
    o2_rank[, rk := seq_len(.N)]
    top_o2 <- o2_rank[
      rk <= max_superclasses,
      list(other_l2, is_top_o2 = TRUE)
    ]
    in_other <- dt_left_join(in_other, top_o2, by = "other_l2")
    in_other[, is_top_o2 := !is.na(is_top_o2) & is_top_o2]
    is_lit_other <- in_other$pathway == "Other"
    parts <- c(
      parts,
      list(in_other[, list(
        sample = sample,
        species = species,
        l1 = "Other",
        l2 = ifelse(is_top_o2, other_l2, "Other Other"),
        l3 = ifelse(
          is_top_o2,
          ifelse(is_lit_other, class, superclass),
          ifelse(is_lit_other, superclass, paste0(pathway, ": ", superclass))
        ),
        l4 = ifelse(is_top_o2 & is_lit_other, NA_character_, class),
        weight = weight
      )])
    )
  }

  data.table::rbindlist(parts, use.names = TRUE)
}

#' Roll up collapsed chemical hierarchy into exact parent-child tree nodes
#'
#' Guarantees collision-free node IDs, exact `branchvalues = "total"`
#' parent-child summation across all 3- and 4-level branches, and optional
#' per-`(sample, species)` rescaling so root pathways sum to `1`.
#'
#' @param collapsed_dt `data.table` from `collapse_hierarchy_overflow()`.
#' @param rescale Logical; rescale node values so root nodes sum to `1` per
#'   `(sample, species)`.
#'
#' @return A `data.table` with `parents`, `ids`, `labels`, `sample`, `species`,
#'   and `values`.
#' @keywords internal
#' @noRd
rollup_hierarchy_tree <- function(collapsed_dt, rescale = FALSE) {
  if (nrow(collapsed_dt) == 0L) {
    return(empty_final_table())
  }

  dt <- data.table::copy(collapsed_dt)
  dt[, `:=`(
    id1 = l1,
    id2 = paste0(l1, "-", l2),
    id3 = paste0(l1, "-", l2, " :: ", l3),
    id4 = ifelse(
      is.na(l4),
      NA_character_,
      paste0(l1, "-", l2, " :: ", l3, " :: ", l4)
    )
  )]

  lvl1 <- dt[,
    list(values = sum(weight), lvl = 1L),
    by = list(sample, species, ids = id1, labels = l1)
  ][, parents := ""]
  lvl2 <- dt[,
    list(values = sum(weight), lvl = 2L),
    by = list(sample, species, parents = id1, ids = id2, labels = l2)
  ]
  lvl3 <- dt[,
    list(values = sum(weight), lvl = 3L),
    by = list(sample, species, parents = id2, ids = id3, labels = l3)
  ]
  has_l4 <- !is.na(dt$id4)
  lvl4 <- if (any(has_l4)) {
    dt[
      has_l4,
      list(values = sum(weight), lvl = 4L),
      by = list(sample, species, parents = id3, ids = id4, labels = l4)
    ]
  } else {
    NULL
  }

  final_table <- data.table::rbindlist(
    Filter(Negate(is.null), list(lvl1, lvl2, lvl3, lvl4)),
    use.names = TRUE
  )

  if (rescale && nrow(final_table) > 0L) {
    final_table[,
      values := {
        root_tot <- sum(values[parents == ""], na.rm = TRUE)
        if (is.finite(root_tot) && root_tot > 0) values / root_tot else values
      },
      by = c("sample", "species")
    ]
  }

  data.table::setorder(final_table, lvl, sample, species, parents, -values, ids)
  final_table[, list(parents, ids, labels, sample, species, values)]
}

#' @keywords internal
#' @noRd
prepare_literature_hierarchy <- function(dt, full_species_name = TRUE) {
  dt <- data.table::copy(data.table::as.data.table(dt))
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
      non_var_taxa <- unique(dt[
        !grepl("var. ", taxaLabels, fixed = TRUE),
        list(taxa)
      ])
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
