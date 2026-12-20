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
lookup_microshade <- function(group, subgroup, is_other) {
  colors <- rep(NA_character_, length(subgroup))
  grey_pal <- microshades_grey[[1L]]
  ok_sg_grey <- !is.na(subgroup) & subgroup >= 1L & subgroup <= length(grey_pal)
  grey_idx <- which(is_other & ok_sg_grey)
  if (length(grey_idx) > 0L) {
    colors[grey_idx] <- unlist(grey_pal[subgroup[grey_idx]], use.names = FALSE)
  }
  valid_grp <- !is_other &
    !is.na(group) &
    group >= 1L &
    group <= length(microshades) &
    !is.na(subgroup) &
    subgroup >= 1L
  if (any(valid_grp)) {
    g_idx <- which(valid_grp)
    ok <- g_idx[subgroup[g_idx] <= lengths(microshades)[group[g_idx]]]
    if (length(ok) > 0L) {
      colors[ok] <- vapply(
        ok,
        function(i) microshades[[group[i]]][[subgroup[i]]],
        character(1L)
      )
    }
  }
  colors
}

#' @keywords internal
#' @noRd
assign_microshade_colors <- function(group, subgroup, is_other) {
  colors <- lookup_microshade(group, subgroup, is_other)
  na_idx <- which(is.na(colors))
  if (length(na_idx) > 0L) {
    keys <- paste(group[na_idx], subgroup[na_idx], sep = "_")
    uniq_keys <- unique(keys)
    fallback <- sprintf("#00%04d", seq_along(uniq_keys))
    colors[na_idx] <- fallback[match(keys, uniq_keys)]
  }
  colors
}

#' @keywords internal
#' @noRd
theme_pseudochromatogram <- function(time_min, time_max) {
  list(
    ggplot2::theme_bw(),
    ggplot2::theme(
      legend.title = ggplot2::element_text(face = "bold"),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(colour = "black"),
      axis.text.y = ggplot2::element_text(face = "italic")
    ),
    ggplot2::ylab("Intensity"),
    ggplot2::xlab("Retention time [min]"),
    ggplot2::xlim(max(time_min), min(time_max))
  )
}

#' @keywords internal
#' @noRd
add_hierarchy_trace <- function(
  p = NULL,
  data,
  type = "treemap",
  domain = NULL
) {
  args <- list(
    data = data,
    ids = ~ids,
    labels = ~labels,
    parents = ~parents,
    values = ~values,
    maxdepth = 3,
    type = type,
    branchvalues = "total",
    textinfo = "label+percent value+percent parent+percent root"
  )
  if (!is.null(domain)) {
    args$domain <- domain
  }
  if (is.null(p)) {
    do.call(plotly::plot_ly, args)
  } else {
    do.call(plotly::add_trace, c(list(p = p), args))
  }
}

#' Prepare hierarchy table for stacked bar plots
#'
#' @param dataframe Hierarchy `data.table` from `prepare_hierarchy()`.
#' @param organism Column name representing the organism (default `"species"`).
#'
#' @return A `data.table` with factor-ordered `ids`, `color`, and `sample`
#'   columns ready for plotting.
#' @keywords internal
#' @noRd
prepare_plot <- function(dataframe, organism = "species") {
  dt <- data.table::copy(data.table::as.data.table(dataframe))
  presamples <- dt[
    parents != "" &
      !grepl("-", parents, fixed = TRUE) &
      !is.na(get(organism))
  ]
  if (nrow(presamples) == 0L) {
    return(presamples)
  }

  presamples[, species := get(organism)]
  presamples[, valuez := sum(values), by = "parents"]
  data.table::setorder(presamples, -valuez, -values, na.last = TRUE)
  presamples[, group := as.integer(factor(parents, levels = unique(parents)))]
  presamples[,
    subgroup := as.integer(factor(ids, levels = unique(ids))),
    by = "group"
  ]
  presamples[, tot := sum(values), by = "sample"]

  tempval <- unique(presamples[parents == "Other", group])
  if (length(tempval) != 0L) {
    tv <- tempval[1L]
    samples_0 <- presamples[group == tv]
    samples_0[, group := 666]
    samples_1 <- presamples[group > tv]
    samples_1[, group := group - 1]
    samples_2 <- presamples[group < tv]
    samples <- data.table::rbindlist(list(samples_0, samples_1, samples_2))
  } else {
    samples <- presamples
  }

  data.table::setorder(samples, group, subgroup, na.last = TRUE)
  is_other <- grepl("Other", samples$parents, fixed = TRUE)
  samples[, `:=`(
    color = assign_microshade_colors(group, subgroup, is_other),
    relative = values / tot,
    idz = group * 10000 + subgroup
  )]

  samples[, ids := fct_reorder2_base(ids, group, idz, desc = FALSE)]
  samples[, color := fct_reorder2_base(color, group, idz, desc = FALSE)]
  samples[, sample := fct_reorder2_base(sample, valuez, sample, desc = TRUE)]

  samples
}

#' Normalize missing/unclassified chemical class labels for pseudochromatograms
#'
#' @keywords internal
#' @noRd
normalize_plot2_classes <- function(dt) {
  dt[
    is.na(best_candidate_1) |
      best_candidate_1 %in% c("notConfident", "notClassified"),
    best_candidate_1 := "Other"
  ]
  dt[is.na(best_candidate_2), best_candidate_2 := "notAnnotated"]
  dt[
    best_candidate_2 == "notConfident notConfident",
    best_candidate_2 := "notConfident"
  ]
  dt[is.na(best_candidate_3), best_candidate_3 := "notAnnotated notAnnotated"]
  dt[
    best_candidate_3 == "notConfident notConfident notConfident",
    best_candidate_3 := "notConfident notConfident"
  ]
  dt[
    best_candidate_3 == "notClassified",
    best_candidate_3 := "notClassified notClassified"
  ]
  dt
}

#' Map biological scores to taxonomic occurrence tiers and microshade colors
#'
#' @keywords internal
#' @noRd
assign_taxonomic_tiers <- function(score_biological) {
  sb <- as_numeric_clean(score_biological)
  tiers <- c("Other", "Kingdom", "Family", "Genus", "Species")
  idx <- rep(1L, length(sb))
  fin_sb <- !is.na(sb)
  idx[fin_sb] <- findInterval(sb[fin_sb], c(0.2, 0.6, 0.8, 0.9)) + 1L
  name_2 <- tiers[idx]
  tier_colors <- c(
    Species = microshades[[9L]][[1L]],
    Genus = microshades[[9L]][[2L]],
    Family = microshades[[9L]][[3L]],
    Kingdom = microshades[[9L]][[4L]],
    Other = microshades_grey[[1L]][[2L]]
  )
  list(name_2 = name_2, color_2 = unname(tier_colors[name_2]))
}

#' Prepare feature comparison table for pseudochromatogram bar plots
#'
#' @param dataframe Data frame or `data.table` of features.
#'
#' @return A `data.table` with chemical class colors and biological source
#'   levels ready for `plot_histograms_confident()` and
#'   `plot_histograms_taxo()`.
#' @keywords internal
#' @noRd
prepare_plot_2 <- function(dataframe) {
  dt <- data.table::copy(data.table::as.data.table(dataframe))
  dt <- dt[!is.na(inchikey_2D)]
  dt <- unique(
    dt,
    by = c(
      "peak_id",
      "inchikey_2D",
      "best_candidate_1",
      "best_candidate_2",
      "best_candidate_3"
    )
  )
  if (nrow(dt) == 0L) {
    return(dt)
  }

  has_pk <- !is.na(dt$peak_id)
  if (any(has_pk)) {
    dt[has_pk, peak_area := peak_area / .N, by = "peak_id"]
  }
  dt <- normalize_plot2_classes(dt)
  dt[, sum := sum(peak_area, na.rm = TRUE), by = "best_candidate_1"]
  data.table::setorder(dt, -sum, na.last = TRUE)
  dt[,
    group := as.integer(factor(
      best_candidate_1,
      levels = unique(best_candidate_1)
    ))
  ]
  dt[,
    subgroup := as.integer(factor(
      best_candidate_2,
      levels = unique(best_candidate_2)
    )),
    by = "group"
  ]

  data.table::setorder(dt, group, subgroup, na.last = TRUE)
  is_other <- grepl("Other", dt$best_candidate_1, fixed = TRUE)
  dt[, `:=`(
    color = assign_microshade_colors(dt$group, dt$subgroup, is_other),
    name = paste(best_candidate_1, best_candidate_2, sep = " - ")
  )]

  dataframe_prep <- dt[, list(
    sample = sample,
    sample_organism = species,
    peak_id = peak_id,
    peak_rt = peak_rt_apex,
    peak_area = peak_area,
    feature_id = feature_id,
    feature_area = feature_area,
    feature_rt = rt,
    feature_mz = mz,
    comparison_score = comparison_score,
    smiles_2D = smiles_2D,
    inchikey_2D = inchikey_2D,
    score_biological = score_biological,
    score_chemical = score_chemical,
    score_final = score_final,
    nearest_organism = best_candidate_organism,
    best_candidate_1 = best_candidate_1,
    best_candidate_2 = best_candidate_2,
    best_candidate_3 = best_candidate_3,
    group = group,
    subgroup = subgroup,
    color = color,
    name = name,
    sum = sum
  )]

  tiers <- assign_taxonomic_tiers(dataframe_prep$score_biological)
  dataframe_prep[, `:=`(
    name_2 = tiers$name_2,
    color_2 = tiers$color_2,
    color = fct_reorder2_base(color, sum, group, desc = TRUE),
    name = fct_reorder2_base(name, sum, group, desc = TRUE)
  )]
  sb_num <- as_numeric_clean(dataframe_prep$score_biological)
  dataframe_prep[, `:=`(
    color_2 = fct_reorder2_base(
      color_2,
      sb_num,
      sb_num,
      desc = TRUE
    ),
    name_2 = fct_reorder2_base(
      name_2,
      sb_num,
      sb_num,
      desc = TRUE
    )
  )]

  dataframe_prep
}

#' Normalize pseudochromatogram trace and bar heights for plotting
#'
#' @keywords internal
#' @noRd
normalize_pseudo_plot_data <- function(
  dataframe,
  chromatogram,
  level = "max",
  mode = "pos",
  fill_col = "name"
) {
  dt <- data.table::copy(data.table::as.data.table(dataframe))
  chrom <- data.table::copy(data.table::as.data.table(chromatogram))

  if (mode == "neg") {
    dt[, `:=`(
      peak_area = -1 * peak_area,
      feature_area = -1 * feature_area
    )]
    chrom[, intensity := -1 * intensity]
  }

  chrom_denom <- if (nrow(chrom) > 0L) {
    max(abs(chrom$intensity), na.rm = TRUE)
  } else {
    1
  }
  if (!is.finite(chrom_denom) || chrom_denom <= 0) {
    chrom_denom <- 1
  }
  chrom[, y_val := intensity / chrom_denom]

  if (nrow(dt) > 0L) {
    x_vec <- if (level == "max") dt$peak_rt else dt$feature_rt
    raw_y <- if (level == "max") dt$peak_area else dt$feature_area
    dt[, x_val := x_vec]
    ok_x <- !is.na(x_vec)
    stack_h <- if (any(ok_x)) {
      tapply(abs(raw_y[ok_x]), x_vec[ok_x], sum, na.rm = TRUE)
    } else {
      numeric(0L)
    }
    bar_denom <- if (length(stack_h) > 0L) max(stack_h, na.rm = TRUE) else 1
    if (!is.finite(bar_denom) || bar_denom <= 0) {
      bar_denom <- 1
    }
    dt[, `:=`(
      y_val = raw_y / bar_denom,
      fill_val = get(fill_col)
    )]
  } else {
    dt[, `:=`(
      x_val = numeric(0L),
      y_val = numeric(0L),
      fill_val = factor(character(0L))
    )]
  }

  list(dt = dt, chrom = chrom)
}

#' Build shared pseudochromatogram ggplot from normalized trace and feature bars
#'
#' @keywords internal
#' @noRd
build_pseudochromatogram_plot <- function(
  norm_data,
  palette_values,
  legend_title,
  time_min,
  time_max,
  legend_guide = ggplot2::waiver()
) {
  ggplot2::ggplot() +
    ggplot2::geom_line(
      data = norm_data$chrom,
      mapping = ggplot2::aes(x = rtime, y = y_val),
      col = "black",
      linewidth = 0.1
    ) +
    ggplot2::geom_bar(
      data = norm_data$dt,
      mapping = ggplot2::aes(x = x_val, y = y_val, fill = fill_val),
      stat = "identity",
      width = 1
    ) +
    ggplot2::scale_fill_manual(
      values = as.character(palette_values),
      guide = legend_guide
    ) +
    ggplot2::labs(fill = legend_title) +
    theme_pseudochromatogram(time_min, time_max)
}

#' Plot pseudochromatogram colored by chemical pathway and superclass
#'
#' @param dataframe Prepared `data.table` from `prepare_plot_2()`.
#' @param chromatogram Chromatogram `data.table` with `rtime` and `intensity`.
#' @param level Either `"max"` (peak level) or `"min"` (feature level).
#' @param mode Ionization mode (`"pos"` or `"neg"`).
#' @param time_min Minimum retention time (minutes).
#' @param time_max Maximum retention time (minutes).
#'
#' @return A `ggplot` object.
#' @keywords internal
#' @noRd
plot_histograms_confident <- function(
  dataframe,
  chromatogram,
  level = "max",
  mode = "pos",
  time_min,
  time_max
) {
  norm <- normalize_pseudo_plot_data(
    dataframe = dataframe,
    chromatogram = chromatogram,
    level = level,
    mode = mode,
    fill_col = "name"
  )
  build_pseudochromatogram_plot(
    norm_data = norm,
    palette_values = levels(norm$dt$color),
    legend_title = "Chemical Pathway - Superclass",
    time_min = time_min,
    time_max = time_max,
    legend_guide = ggplot2::guide_legend(ncol = 1)
  )
}

#' Plot pseudochromatogram colored by closest taxonomic occurrence
#'
#' @param dataframe Prepared `data.table` from `prepare_plot_2()`.
#' @param chromatogram Chromatogram `data.table` with `rtime` and `intensity`.
#' @param level Either `"max"` (peak level) or `"min"` (feature level).
#' @param mode Ionization mode (`"pos"` or `"neg"`).
#' @param time_min Minimum retention time (minutes).
#' @param time_max Maximum retention time (minutes).
#'
#' @return A `ggplot` object.
#' @keywords internal
#' @noRd
plot_histograms_taxo <- function(
  dataframe,
  chromatogram,
  level = "max",
  mode = "pos",
  time_min,
  time_max
) {
  norm <- normalize_pseudo_plot_data(
    dataframe = dataframe,
    chromatogram = chromatogram,
    level = level,
    mode = mode,
    fill_col = "name_2"
  )
  build_pseudochromatogram_plot(
    norm_data = norm,
    palette_values = levels(norm$dt$color_2),
    legend_title = "Already reported in",
    time_min = time_min,
    time_max = time_max
  )
}

#' Plot horizontal stacked bar chart of chemical classes across samples/taxa
#'
#' @param dataframe Prepared `data.table` from `prepare_plot()`.
#' @param label X-axis label.
#' @param y Column name for bar heights (default `"values"`).
#' @param xlab Logical; whether to display discrete X-axis labels.
#'
#' @return A `ggplot` object.
#' @keywords internal
#' @noRd
plot_histograms_litt <- function(
  dataframe,
  label,
  y = "values",
  xlab = TRUE
) {
  ggplot2::ggplot(
    dataframe,
    ggplot2::aes(x = sample, y = get(y), fill = ids)
  ) +
    ggplot2::geom_bar(
      stat = "identity",
      position = ggplot2::position_stack(reverse = TRUE)
    ) +
    ggplot2::scale_fill_manual(
      values = as.character(levels(dataframe$color)),
      guide = ggplot2::guide_legend(ncol = 1)
    ) +
    (if (xlab) ggplot2::scale_x_discrete(labels = levels(dataframe$sample))) +
    ggplot2::labs(fill = "Chemical class") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.title = ggplot2::element_text(face = "bold"),
      axis.text.y = ggplot2::element_text(face = "italic")
    ) +
    ggplot2::xlab(label) +
    ggplot2::ylab("Count") +
    ggplot2::coord_flip()
}

#' Generate pseudochromatogram plot suite across taxonomic and confidence levels
#'
#' @param list Output list from `prepare_comparison()`.
#' @param chromatogram Baseline-corrected chromatogram `data.table`.
#' @param mode Ionization mode (`"pos"` or `"neg"`).
#' @param time_min Minimum retention time (minutes).
#' @param time_max Maximum retention time (minutes).
#'
#' @return Named list of 8 `ggplot` pseudochromatograms.
#' @keywords internal
#' @noRd
plot_results_1 <- function(
  list,
  chromatogram,
  mode = "pos",
  time_min,
  time_max
) {
  message("preparing histograms")
  maj_other <- make_other(list$peaks_maj_precor_taxo_cor)
  min_other <- make_other(list$peaks_min_precor_taxo_cor)

  df_histogram_maj <- prepare_plot_2(maj_other)
  df_histogram_min <- prepare_plot_2(min_other)
  df_histogram_maj_conf <- prepare_plot_2(no_other(maj_other))
  df_histogram_min_conf <- prepare_plot_2(no_other(min_other))

  message("plotting histograms...")
  message("... taxo")
  histograms_taxo_maj <- plot_histograms_taxo(
    df_histogram_maj,
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )
  histograms_taxo_min <- plot_histograms_taxo(
    df_histogram_min,
    level = "min",
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )

  message("... confident features")
  histograms_conf_maj <- plot_histograms_confident(
    df_histogram_maj_conf,
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )
  histograms_conf_min <- plot_histograms_confident(
    df_histogram_min_conf,
    level = "min",
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )

  message("... unique structures")
  histograms_unique_maj <- plot_histograms_confident(
    unique(df_histogram_maj, by = c("peak_id", "inchikey_2D")),
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )
  histograms_unique_min <- plot_histograms_confident(
    unique(df_histogram_min, by = c("peak_id", "inchikey_2D")),
    level = "min",
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )

  message("... confident structures")
  histograms_unique_conf_maj <- plot_histograms_confident(
    unique(df_histogram_maj_conf, by = c("peak_id", "inchikey_2D")),
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )
  histograms_unique_conf_min <- plot_histograms_confident(
    unique(df_histogram_min_conf, by = c("peak_id", "inchikey_2D")),
    level = "min",
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )

  list(
    histograms_taxo_maj = histograms_taxo_maj,
    histograms_taxo_min = histograms_taxo_min,
    histograms_conf_maj = histograms_conf_maj,
    histograms_conf_min = histograms_conf_min,
    histograms_unique_maj = histograms_unique_maj,
    histograms_unique_min = histograms_unique_min,
    histograms_unique_conf_maj = histograms_unique_conf_maj,
    histograms_unique_conf_min = histograms_unique_conf_min
  )
}

#' Generate signal-based sunburst plots from peak comparison tables
#'
#' @param list Output list from `prepare_comparison()`.
#'
#' @return A named list of two `plotly` sunburst widgets:
#'   `sunburst_signal_based_duo` and `sunburst_conf_signal_based_duo`.
#' @keywords internal
#' @noRd
plot_results_2 <- function(list) {
  dedup_peaks <- function(df, colname = "peak_rt_apex") {
    dt <- data.table::copy(data.table::as.data.table(df))
    if (nrow(dt) == 0L) {
      return(dt)
    }
    data.table::setorder(dt, -comparison_score, na.last = TRUE)
    unique(
      dt,
      by = c(
        colname,
        "inchikey_2D",
        "best_candidate_1",
        "best_candidate_2",
        "best_candidate_3"
      )
    )
  }

  strip_posneg <- function(df) {
    dt <- data.table::copy(data.table::as.data.table(df))
    if (nrow(dt) == 0L) {
      return(dt)
    }
    dt[, `:=`(
      newrt = round(peak_rt_apex, 1),
      sample = gsub("_(pos|neg)", "", sample, ignore.case = TRUE),
      id = gsub("_(pos|neg)", "", id, ignore.case = TRUE)
    )]
    dt
  }

  message("preparing hierarchies...")
  message("... on everything")
  table_taxo_maj_cor_signal_2 <- prepare_hierarchy(
    dedup_peaks(
      strip_posneg(list$peaks_maj_precor_taxo_cor),
      colname = "newrt"
    ),
    detector = "cad"
  )

  message("... on confident")
  tbl_taxo_maj_cor_conf_sig2 <- prepare_hierarchy(
    dedup_peaks(
      strip_posneg(no_other(list$peaks_maj_precor_taxo_cor)),
      colname = "newrt"
    ),
    detector = "cad"
  )

  index_signal_duo <- table_taxo_maj_cor_signal_2[parents == ""]
  if (nrow(index_signal_duo) > 0L) {
    data.table::setorder(index_signal_duo, -values, na.last = TRUE)
    index_signal_duo <- unique(index_signal_duo, by = c("ids", "labels"))
  }

  sb_grey_signal_duo <- microshades_colors
  index_s_duo <- which(index_signal_duo$ids == "Other")
  if (length(index_s_duo) > 0L) {
    sb_grey_signal_duo[index_s_duo] <- microshades_grey[[1L]][[5L]]
  }

  sunburst_signal_based_duo <- plotly::layout(
    add_hierarchy_trace(data = table_taxo_maj_cor_signal_2, type = "sunburst"),
    colorway = sb_grey_signal_duo
  )

  sunburst_conf_signal_based_duo <- plotly::layout(
    add_hierarchy_trace(data = tbl_taxo_maj_cor_conf_sig2, type = "sunburst"),
    colorway = microshades_colors
  )

  list(
    sunburst_signal_based_duo = sunburst_signal_based_duo,
    sunburst_conf_signal_based_duo = sunburst_conf_signal_based_duo
  )
}

#' Build interactive plotly treemaps with structure count titles
#'
#' @param xs Character vector of hierarchy names.
#' @param type Plotly trace type (default `"treemap"`).
#' @param hierarchies Named list of hierarchy `data.table` objects.
#' @param tables Named list of compound-taxon `data.table` objects used to
#'   count distinct structures for the plot title.
#' @param show_title Logical(1) whether to include a structure-count title in
#'   the layout (default `TRUE`).
#'
#' @return A named list of `plotly` treemap/sunburst widgets.
#' @keywords internal
#' @noRd
treemaps_progress <- function(
  xs,
  type = "treemap",
  hierarchies,
  tables = NULL,
  show_title = TRUE
) {
  count_structures <- function(nm) {
    if (is.null(tables) || is.null(tables[[nm]])) {
      return(0L)
    }
    t_dt <- data.table::as.data.table(tables[[nm]])
    if (!"structure" %in% names(t_dt)) {
      return(nrow(t_dt))
    }
    nrow(unique(t_dt[, list(structure)]))
  }

  drop_not_classified_sub <- function(tbl) {
    if (nrow(tbl) == 0L || !any(tbl$labels == "notClassified sub")) {
      return(tbl)
    }
    drop_rows <- tbl$labels == "notClassified sub" &
      !(tbl$ids %in% tbl$parents)
    if (!any(drop_rows)) {
      return(tbl)
    }
    dropped <- tbl[drop_rows]
    kept <- data.table::copy(tbl[!drop_rows])
    for (i in seq_len(nrow(dropped))) {
      p_id <- dropped$parents[i]
      p_val <- dropped$values[i]
      p_sp <- dropped$species[i]
      p_sm <- dropped$sample[i]
      while (!is.na(p_id) && nzchar(p_id)) {
        hit <- which(
          kept$ids == p_id &
            (is.na(p_sp) | kept$species == p_sp) &
            (is.na(p_sm) | kept$sample == p_sm)
        )
        if (length(hit) == 0L) {
          break
        }
        kept[hit, values := pmax(0, values - p_val)]
        p_id <- kept$parents[hit[1L]]
      }
    }
    kept
  }

  lapply(stats::setNames(xs, xs), function(x) {
    h_dt <- data.table::as.data.table(hierarchies[[x]])
    if (x == "special") {
      sp_vals <- unique(h_dt$species)
      sp_vals <- sp_vals[!is.na(sp_vals) & nzchar(sp_vals)]
      panel_dt <- function(sp) {
        src <- if (!is.null(hierarchies[[sp]])) {
          data.table::as.data.table(hierarchies[[sp]])
        } else {
          h_dt[species == sp]
        }
        drop_not_classified_sub(src)
      }
      if (length(sp_vals) == 0L) {
        return(
          add_hierarchy_trace(data = h_dt[0L], type = type) |>
            plotly::layout(
              colorway = microshades_colors,
              margin = list(t = 40)
            )
        )
      }
      if (length(sp_vals) == 1L) {
        p <- add_hierarchy_trace(
          data = panel_dt(sp_vals[1L]),
          type = type
        ) |>
          plotly::layout(
            colorway = microshades_colors,
            margin = list(t = 40)
          )
        if (isTRUE(show_title)) {
          p <- plotly::layout(
            p,
            title = paste(
              "Comparative analysis",
              "\n",
              sp_vals[1L],
              "(",
              count_structures(sp_vals[1L]),
              ")"
            )
          )
        }
        return(p)
      }
      d1 <- panel_dt(sp_vals[1L])
      d2 <- panel_dt(sp_vals[2L])
      p <- plotly::plot_ly() |>
        add_hierarchy_trace(
          data = d1,
          type = type,
          domain = list(row = 0, column = 0)
        ) |>
        add_hierarchy_trace(
          data = d2,
          type = type,
          domain = list(row = 0, column = 1)
        ) |>
        plotly::layout(
          grid = list(rows = 1, columns = 2),
          colorway = microshades_colors,
          margin = list(t = 40)
        )
      if (isTRUE(show_title)) {
        p <- plotly::layout(
          p,
          title = paste(
            "Comparative analysis",
            "\n",
            sp_vals[1L],
            "(",
            count_structures(sp_vals[1L]),
            ")",
            "                                 ",
            sp_vals[2L],
            "(",
            count_structures(sp_vals[2L]),
            ")"
          )
        )
      }
      p
    } else {
      p <- add_hierarchy_trace(
        data = drop_not_classified_sub(h_dt),
        type = type
      ) |>
        plotly::layout(
          colorway = microshades_colors,
          margin = list(t = 40)
        )
      if (isTRUE(show_title)) {
        p <- plotly::layout(p, title = paste(x, "(", count_structures(x), ")"))
      }
      p
    }
  })
}
