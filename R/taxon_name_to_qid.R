#' Convert a scientific taxon name to its Wikidata QID
#'
#' Queries Wikidata for the item whose taxon name (`wdt:P225`) matches
#' `taxon_name` and returns the corresponding Wikidata entity identifier
#' (e.g., `"Q158572"`).
#'
#' @export
#'
#' @param taxon_name Character(1). Scientific name of the taxon (e.g.,
#'   `"Gentiana lutea"` or `"Swertia"`).
#'
#' @return Character vector of matching Wikidata QID(s).
#'
#' @concept EDAM:operation_0224 Query and retrieval
#' @concept EDAM:operation_3460 Taxonomic classification
#' @concept EDAM:data_1872 Taxonomic classification
#' @concept EDAM:topic_0637 Taxonomy
#'
#' @examples
#' \donttest{
#' try(taxon_name_to_qid(taxon_name = "Gentiana lutea"))
#' }
taxon_name_to_qid <- function(taxon_name) {
  valid <- is.character(taxon_name) &&
    length(taxon_name) == 1L &&
    !is.na(taxon_name)
  stopifnot(
    "`taxon_name` must be a single non-missing character string." = valid
  )

  query <- sprintf(
    paste0(
      "PREFIX wd: <http://www.wikidata.org/entity/>\n",
      "PREFIX wdt: <http://www.wikidata.org/prop/direct/>\n",
      "SELECT DISTINCT ?taxon ",
      "(BOUND(?is_taxon_v) AS ?is_taxon) ",
      "(BOUND(?parent_v) AS ?has_parent) WHERE {\n",
      "  ?taxon wdt:P225 \"%s\" .\n",
      "  OPTIONAL { ?taxon wdt:P31 wd:Q16521 . BIND(1 AS ?is_taxon_v) }\n",
      "  OPTIONAL { ?taxon wdt:P171 ?parent_v . }\n",
      "}\n",
      "ORDER BY DESC(?is_taxon) DESC(?has_parent) ASC(?taxon)"
    ),
    gsub('"', '\\"', gsub("\\", "\\\\", taxon_name, fixed = TRUE), fixed = TRUE)
  )

  res <- query_wikidata(sparql_query = query)
  if (!("taxon" %in% names(res)) || nrow(res) == 0L) {
    return(character(0L))
  }
  qids <- sub("^https?://www\\.wikidata\\.org/entity/", "", res$taxon)
  is_t <- if ("is_taxon" %in% names(res)) {
    tolower(as.character(res$is_taxon)) %in% c("true", "1")
  } else {
    rep(FALSE, length(qids))
  }
  has_p <- if ("has_parent" %in% names(res)) {
    tolower(as.character(res$has_parent)) %in% c("true", "1")
  } else {
    rep(FALSE, length(qids))
  }
  qid_num <- as_numeric_clean(sub("^Q", "", qids))
  ord <- order(!is_t, !has_p, qid_num, qids, na.last = TRUE)
  unique(qids[ord])
}
