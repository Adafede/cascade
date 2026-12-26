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
    ggplot2::coord_cartesian(xlim = c(max(time_min), min(time_max)))
  )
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
#' @param score_biological Vector of TIMA biological scores.
#' @param taxonomic_tiers Increasing lower score bounds named `Kingdom`,
#'   `Family`, `Genus`, and `Species`.
#'
#' @keywords internal
#' @noRd
assign_taxonomic_tiers <- function(
  score_biological,
  taxonomic_tiers = .default_taxonomic_tiers()
) {
  sb <- as_numeric_clean(score_biological)
  tiers <- c("Other", names(taxonomic_tiers))
  idx <- rep(1L, length(sb))
  fin_sb <- !is.na(sb)
  idx[fin_sb] <- findInterval(sb[fin_sb], taxonomic_tiers) + 1L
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
#' @param taxonomic_tiers Passed to `assign_taxonomic_tiers()`.
#' @param confident_only Logical; keep only confidently classified features.
#' @param value_col Column used to rank and collapse top-4 superclasses into
#'   `"Other"` (`"peak_area"` for major views, `"feature_area"` for minor
#'   views).
#'
#' A peak's area is split across all of its features before unannotated (and,
#' with `confident_only`, unclassified or low-confidence) ones are dropped.
#'
#' @return A `data.table` with chemical class colors and biological source
#'   levels ready for `plot_histograms_confident()` and
#'   `plot_histograms_taxo()`.
#' @keywords internal
#' @noRd
prepare_plot_2 <- function(
  dataframe,
  taxonomic_tiers = .default_taxonomic_tiers(),
  confident_only = FALSE,
  value_col = c("peak_area", "feature_area")
) {
  value_col <- match.arg(value_col)
  dt <- as_dt_copy(dataframe)
  pk_cols <- intersect(c("sample", "mode", "peak_id"), names(dt))
  if (value_col == "feature_area") {
    dt <- dt[order(
      -as_numeric_clean(dt$comparison_score),
      abs(as_numeric_clean(dt$rt) - as_numeric_clean(dt$peak_rt_apex)),
      as_numeric_clean(dt$peak_id),
      na.last = TRUE
    )]
    dedup_cols <- c(
      intersect(c("sample", "mode", "feature_id"), names(dt)),
      "inchikey_2D",
      "best_candidate_1",
      "best_candidate_2",
      "best_candidate_3"
    )
  } else {
    dedup_cols <- c(
      pk_cols,
      intersect("feature_id", names(dt)),
      "inchikey_2D",
      "best_candidate_1",
      "best_candidate_2",
      "best_candidate_3"
    )
  }
  dt <- unique(dt, by = dedup_cols)
  has_pk <- !is.na(dt$peak_id)
  if (any(has_pk)) {
    dt[has_pk, peak_area := peak_area / .N, by = pk_cols]
  }
  dt <- dt[!is.na(inchikey_2D)]
  if (confident_only) {
    dt <- no_other(dt)
  }
  if (nrow(dt) == 0L) {
    return(dt)
  }
  dt <- normalize_plot2_classes(dt)
  dt <- make_other(dt, value = value_col)
  dt[, sum := sum(get(value_col), na.rm = TRUE), by = "best_candidate_1"]
  dt[,
    subgroup_area := sum(get(value_col), na.rm = TRUE),
    by = c("best_candidate_1", "best_candidate_2")
  ]
  data.table::setorder(
    dt,
    -sum,
    best_candidate_1,
    -subgroup_area,
    best_candidate_2,
    na.last = TRUE
  )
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
    subgroup_area = subgroup_area,
    color = color,
    name = name,
    sum = sum
  )]

  u_nc <- unique(dataframe_prep[, list(name, color, sum, subgroup_area)])
  data.table::setorder(u_nc, -sum, -subgroup_area, name, na.last = TRUE)

  tiers <- assign_taxonomic_tiers(
    dataframe_prep$score_biological,
    taxonomic_tiers
  )
  dataframe_prep[, `:=`(
    name_2 = tiers$name_2,
    color_2 = tiers$color_2,
    name = factor(name, levels = u_nc$name),
    color = factor(color, levels = unique(u_nc$color))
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
  dt <- as_dt_copy(dataframe)
  chrom <- as_dt_copy(chromatogram)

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
      fill_val = dt[[fill_col]]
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
  legend_guide = "legend"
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
      values = palette_values,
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
  pal <- build_named_fill_palette(norm$dt, "name", "color")
  build_pseudochromatogram_plot(
    norm_data = norm,
    palette_values = pal,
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
  pal <- build_named_fill_palette(norm$dt, "name_2", "color_2")
  build_pseudochromatogram_plot(
    norm_data = norm,
    palette_values = pal,
    legend_title = "Already reported in",
    time_min = time_min,
    time_max = time_max
  )
}

#' Merge the features of a peak that share a structure into one bar
#'
#' @param dt Prepared `data.table` from `prepare_plot_2()`.
#'
#' @return One row per peak, structure, and class, with the summed `peak_area`
#'   of its features.
#' @keywords internal
#' @noRd
merge_structure_areas <- function(dt) {
  if (nrow(dt) == 0L) {
    return(dt)
  }
  by_structure <- c("peak_id", "inchikey_2D", "name")
  out <- data.table::copy(dt)
  out[, peak_area := sum(peak_area), by = by_structure]
  unique(out, by = by_structure)
}

#' Merge minor features sharing a structure within a peak, keeping unpeaked RTs
#'
#' @param dt Prepared `data.table` from `prepare_plot_2()`.
#'
#' @return One row per `(peak_id, inchikey_2D, name)` when `peak_id` is not
#'   `NA` (with summed `feature_area` and `peak_area`), plus all rows with
#'   `is.na(peak_id)` kept separate at their own retention times.
#' @keywords internal
#' @noRd
merge_minor_structure_areas <- function(dt) {
  if (nrow(dt) == 0L) {
    return(dt)
  }
  out <- data.table::copy(dt)
  has_pk <- !is.na(out$peak_id)
  if (!any(has_pk)) {
    return(out)
  }
  by_structure <- c("peak_id", "inchikey_2D", "name")
  peaked <- out[has_pk]
  peaked[,
    `:=`(
      feature_area = sum(feature_area),
      peak_area = sum(peak_area)
    ),
    by = by_structure
  ]
  peaked <- unique(peaked, by = by_structure)
  if (all(has_pk)) {
    return(peaked)
  }
  data.table::rbindlist(list(peaked, out[!has_pk]), use.names = TRUE)
}

#' Generate pseudochromatogram plot suite across taxonomic and confidence levels
#'
#' @param list Output list from `prepare_comparison()`.
#' @param chromatogram Baseline-corrected chromatogram `data.table`.
#' @param mode Ionization mode (`"pos"` or `"neg"`).
#' @param time_min Minimum retention time (minutes).
#' @param time_max Maximum retention time (minutes).
#' @param taxonomic_tiers Passed to `prepare_plot_2()`.
#'
#' @return Named list of 8 `ggplot` pseudochromatograms.
#' @keywords internal
#' @noRd
plot_results_1 <- function(
  list,
  chromatogram,
  mode = "pos",
  time_min,
  time_max,
  taxonomic_tiers = .default_taxonomic_tiers()
) {
  message("preparing hierarchies")
  df_histogram_maj <- prepare_plot_2(
    list$peaks_maj_precor_taxo_cor,
    taxonomic_tiers
  )
  df_histogram_min <- prepare_plot_2(
    list$peaks_min_precor_taxo_cor,
    taxonomic_tiers,
    value_col = "feature_area"
  )
  df_histogram_maj_conf <- prepare_plot_2(
    list$peaks_maj_precor_taxo_cor,
    taxonomic_tiers,
    TRUE
  )
  df_histogram_min_conf <- prepare_plot_2(
    list$peaks_min_precor_taxo_cor,
    taxonomic_tiers,
    TRUE,
    value_col = "feature_area"
  )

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
    merge_structure_areas(df_histogram_maj),
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )
  histograms_unique_min <- plot_histograms_confident(
    merge_minor_structure_areas(df_histogram_min),
    level = "min",
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )

  message("... confident structures")
  histograms_unique_conf_maj <- plot_histograms_confident(
    merge_structure_areas(df_histogram_maj_conf),
    chromatogram = chromatogram,
    mode = mode,
    time_min = time_min,
    time_max = time_max
  )
  histograms_unique_conf_min <- plot_histograms_confident(
    merge_minor_structure_areas(df_histogram_min_conf),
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
