#' Fetch a SPARQL query template from a remote URL or local file
#'
#' @param query_url Character(1) URL (`http://`/`https://`) or local file path.
#'
#' @return Character(1) query template string.
#' @keywords internal
#' @noRd
fetch_query_template <- function(query_url) {
  if (grepl("^https?://", query_url, ignore.case = TRUE)) {
    resp <- tryCatch(
      curl::curl_fetch_memory(query_url),
      error = function(e) {
        stop(
          "Failed to fetch SPARQL query from: ",
          query_url,
          "\nError: ",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )
    if (resp$status_code >= 400L) {
      stop(
        "Failed to fetch SPARQL query from: ",
        query_url,
        "\nHTTP status: ",
        resp$status_code,
        call. = FALSE
      )
    }
    return(rawToChar(resp$content))
  }
  if (!file.exists(query_url)) {
    stop(
      "Failed to fetch SPARQL query from: ",
      query_url,
      "\nError: File does not exist.",
      call. = FALSE
    )
  }
  paste(readLines(query_url, warn = FALSE), collapse = "\n")
}

#' Build default Wikidata chemotaxonomic SPARQL query template
#'
#' @keywords internal
#' @noRd
default_wikidata_template <- function(start, end) {
  unbounded_dates <- identical(as.character(start), "0") &&
    identical(as.character(end), "9999")
  date_clause <- if (unbounded_dates) {
    "    OPTIONAL { ?references wdt:P577 ?art_date. }\n"
  } else {
    "    ?references wdt:P577 ?art_date.\n"
  }
  date_filter <- if (unbounded_dates) {
    ""
  } else {
    "  FILTER(((YEAR(?art_date)) >= 0 ) && ((YEAR(?art_date)) <= 9999 ))\n"
  }
  paste0(
    "SELECT DISTINCT ?structure ?structureLabel ?structure_id ",
    "?structureSmiles ?taxaLabels ?taxa ?referencesLabels ",
    "?references_ids ?references WHERE {\n",
    "  ?taxa (wdt:P171*) wd:Q158572;\n",
    "  wdt:P225 ?taxaLabels.\n",
    "  ?structure wdt:P235 ?structure_id;\n",
    "  wdt:P233 ?structureSmiles;\n",
    "  p:P703 ?statement.\n",
    "  ?statement ps:P703 ?taxa;\n",
    "  prov:wasDerivedFrom ?ref.\n",
    "  FILTER NOT EXISTS { ",
    "?statement wikibase:rank wikibase:DeprecatedRank }\n",
    "  ?ref pr:P248 ?references.\n",
    "  SERVICE <https://query-scholarly.wikidata.org/sparql> {\n",
    "    ?references wdt:P1476 ?referencesLabels.\n",
    "    OPTIONAL { ?references wdt:P356 ?references_ids. }\n",
    date_clause,
    "  }\n",
    date_filter,
    "  SERVICE wikibase:label { ",
    "bd:serviceParam wikibase:language \"[AUTO_LANGUAGE], mul, en\". }\n",
    "}\nLIMIT 1000000"
  )
}

#' Build parameterized SPARQL queries for a list of taxon QIDs
#'
#' @param xs Named list of taxon QIDs.
#' @param start Start year for publication date filter (character).
#' @param end End year for publication date filter (character).
#' @param limit Maximum number of results per query (character).
#' @param query_url Optional URL or file path to a SPARQL query template.
#' @param query_part_1 Optional legacy query prefix.
#' @param query_part_2 Optional legacy query segment 2.
#' @param query_part_3 Optional legacy query segment 3.
#' @param query_part_4 Optional legacy query suffix.
#'
#' @return A named list of SPARQL query strings.
#' @keywords internal
#' @noRd
queries_progress <- function(
  xs,
  start = "0",
  end = "9999",
  limit = "1000000",
  query_url = NULL,
  query_part_1 = NULL,
  query_part_2 = NULL,
  query_part_3 = NULL,
  query_part_4 = NULL
) {
  if (
    !is.null(query_part_1) &&
      !is.null(query_part_2) &&
      !is.null(query_part_3) &&
      !is.null(query_part_4)
  ) {
    return(lapply(xs, function(x) {
      paste0(
        query_part_1,
        x,
        query_part_2,
        start,
        query_part_3,
        end,
        query_part_4,
        "\nLIMIT ",
        limit
      )
    }))
  }

  query_template <- if (!is.null(query_url)) {
    fetch_query_template(query_url)
  } else {
    default_wikidata_template(start, end)
  }

  lapply(xs, function(taxon_qid) {
    q <- gsub("Q158572", taxon_qid, query_template, fixed = TRUE)
    q <- gsub(" 0 ", paste0(" ", start, " "), q, fixed = TRUE)
    q <- gsub(" 9999 ", paste0(" ", end, " "), q, fixed = TRUE)
    gsub("LIMIT 1000000", paste0("LIMIT ", limit), q, fixed = TRUE)
  })
}

#' Execute a list of SPARQL queries against Wikidata
#'
#' @param xs Named list of SPARQL query strings.
#'
#' @return A named list of `data.table` query results.
#' @keywords internal
#' @noRd
wiki_progress <- function(xs) {
  lapply(xs, query_wikidata)
}

#' Join Wikidata query results with LOTUS chemical classifications
#'
#' @param xs Named list of `data.table` results from `wiki_progress()`.
#' @param structures_classified `data.table` of LOTUS classified structures.
#'
#' @return A named list of cleaned and classified `data.table` objects.
#' @keywords internal
#' @noRd
tables_progress <- function(xs, structures_classified) {
  sc_dt <- data.table::as.data.table(structures_classified)
  # LOTUS lists some InChIKeys more than once, with and without a
  # classification; keep one row per key, classified first.
  sc_dt <- unique(
    sc_dt[order(is.na(chemical_pathway) | !nzchar(chemical_pathway))],
    by = "structure_id"
  )

  lapply(xs, function(x) {
    dt <- data.table::as.data.table(x)
    if (nrow(dt) > 0L) {
      joined <- dt_left_join(dt, sc_dt, by = "structure_id")
      joined[,
        structureImage := encode_smiles(
          structureSmiles,
          empty = NA_character_,
          reserved = TRUE
        )
      ]

      drop_cols <- intersect(
        c("references_ids", "structure_id", "structureSmiles"),
        names(joined)
      )
      if (length(drop_cols) > 0L) {
        joined[, (drop_cols) := NULL]
      }

      first_cols <- intersect(
        c("structureLabel", "structure", "structureImage"),
        names(joined)
      )
      data.table::setcolorder(
        joined,
        c(first_cols, setdiff(names(joined), first_cols))
      )

      grp_cols <- intersect(
        c(
          "structureLabel",
          "chemical_class",
          "chemical_superclass",
          "chemical_pathway"
        ),
        names(joined)
      )
      if (length(grp_cols) > 0L) {
        tmp_cols <- paste0(".tmp_n_", seq_along(grp_cols))
        for (i in seq_along(grp_cols)) {
          gcol <- grp_cols[i]
          joined[, (tmp_cols[i]) := .N, by = gcol]
        }
        data.table::setorderv(
          joined,
          cols = rev(tmp_cols),
          order = rep(-1L, length(tmp_cols)),
          na.last = TRUE
        )
        joined[, (tmp_cols) := NULL]
      }

      unique(joined)
    } else {
      data.table::data.table(
        structureLabel = NA_character_,
        structure = NA_character_,
        structureImage = NA_character_,
        taxaLabels = NA_character_,
        taxa = NA_character_,
        referencesLabels = NA_character_,
        references = NA_character_,
        chemical_pathway = NA_character_,
        chemical_superclass = NA_character_,
        chemical_class = NA_character_
      )
    }
  })
}

#' Format a Wikidata compound-taxon-reference table as an interactive gt table
#'
#' Converts `structure`, `taxa`, and `references` columns into clickable HTML
#' links and renders `structureImage` SMILES strings as 2D chemical depictions
#' via `molinfo()`.
#'
#' @param table Data frame or `data.table` from `tables_progress()`.
#' @param title Table header title (default `""`).
#' @param subtitle Table header subtitle (default `""`).
#'
#' @return A `gt_tbl` object.
#' @keywords internal
#' @noRd
format_gt <- function(table, title = "", subtitle = "") {
  df <- as.data.frame(table, stringsAsFactors = FALSE)
  escape_html <- function(s) {
    s <- gsub("&", "&amp;", s, fixed = TRUE)
    s <- gsub("<", "&lt;", s, fixed = TRUE)
    s <- gsub(">", "&gt;", s, fixed = TRUE)
    s <- gsub('"', "&quot;", s, fixed = TRUE)
    gsub("'", "&#39;", s, fixed = TRUE)
  }
  make_wd_links <- function(vals) {
    lapply(as.character(vals), function(v) {
      if (is.na(v) || !nzchar(v)) {
        return(gt::html(""))
      }
      href <- if (grepl("^https?://", v)) {
        v
      } else {
        paste0("http://www.wikidata.org/entity/", v)
      }
      gt::html(sprintf(
        '<a href="%s">%s</a>',
        escape_html(href),
        escape_html(v)
      ))
    })
  }

  for (col in intersect(c("structure", "taxa", "references"), names(df))) {
    df[[col]] <- I(make_wd_links(df[[col]]))
  }

  gt_out <- gt::gt(df) |>
    gt::tab_header(
      title = gt::md(title),
      subtitle = gt::md(subtitle)
    )

  if ("structureImage" %in% names(df)) {
    gt_out <- gt::text_transform(
      gt_out,
      locations = gt::cells_body(columns = structureImage),
      fn = molinfo
    )
  }

  gt_out
}
