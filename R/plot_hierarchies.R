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
    fallback <- grDevices::hcl.colors(length(uniq_keys), palette = "Dark 3")
    colors[na_idx] <- fallback[match(keys, uniq_keys)]
  }
  colors
}

#' Build a named fill palette from unique label-color pairs
#'
#' @param dt `data.table` containing `label_col` and `color_col`.
#' @param label_col Character(1) column name for discrete fill labels.
#' @param color_col Character(1) column name for hex colors.
#'
#' @return Named character vector mapping each unique label to its hex color.
#' @keywords internal
#' @noRd
build_named_fill_palette <- function(dt, label_col, color_col) {
  if (nrow(dt) == 0L) {
    return(character(0L))
  }
  u <- unique(data.table::data.table(
    lbl = as.character(dt[[label_col]]),
    col = as.character(dt[[color_col]])
  ))
  lvls <- levels(dt[[label_col]])
  if (!is.null(lvls)) {
    u <- u[order(match(u$lbl, lvls), na.last = TRUE)]
  }
  stats::setNames(u$col, u$lbl)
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
  dt <- as_dt_copy(dataframe)
  root_ids <- unique(dt[parents == "", ids])
  presamples <- dt[
    parents %in% root_ids & !is.na(dt[[organism]])
  ]
  if (nrow(presamples) == 0L) {
    return(presamples)
  }

  presamples[, species := presamples[[organism]]]
  presamples[, valuez := sum(values), by = "parents"]
  data.table::setorder(presamples, -valuez, -values, ids, na.last = TRUE)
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
  df <- as_dt_copy(dataframe)
  df[, .y_val := df[[y]]]
  pal <- build_named_fill_palette(df, "ids", "color")

  ggplot2::ggplot(
    df,
    ggplot2::aes(x = sample, y = .y_val, fill = ids)
  ) +
    ggplot2::geom_bar(
      stat = "identity",
      position = ggplot2::position_stack(reverse = TRUE)
    ) +
    ggplot2::scale_fill_manual(
      values = pal,
      guide = ggplot2::guide_legend(ncol = 1)
    ) +
    (if (xlab) ggplot2::scale_x_discrete(labels = levels(df$sample))) +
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
    dt <- as_dt_copy(df)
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
    dt <- as_dt_copy(df)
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
      strip_posneg(list$peaks_maj_precor_taxo_cor),
      colname = "newrt"
    ),
    detector = "cad",
    confident_only = TRUE
  )

  index_signal_duo <- table_taxo_maj_cor_signal_2[parents == ""]
  if (nrow(index_signal_duo) > 0L) {
    data.table::setorder(index_signal_duo, -values, ids, na.last = TRUE)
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
