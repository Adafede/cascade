library(tinytest)
library(cascade)

queries_progress <- utils::getFromNamespace("queries_progress", "cascade")
wiki_progress <- utils::getFromNamespace("wiki_progress", "cascade")
tables_progress <- utils::getFromNamespace("tables_progress", "cascade")
format_gt <- utils::getFromNamespace("format_gt", "cascade")

expect_error(
  query_wikidata(character(0L)),
  pattern = "`sparql_query` must be a single non-missing character string"
)
expect_error(
  query_wikidata(NA_character_),
  pattern = "`sparql_query` must be a single non-missing character string"
)
expect_error(
  query_wikidata("SELECT * WHERE {}", remove_url = NA),
  pattern = "`remove_url` must be a single non-missing logical value"
)
expect_error(
  query_wikidata("SELECT * WHERE {}", endpoint = 123),
  pattern = "`endpoint` must be a single non-missing character string"
)
expect_error(
  query_wikidata("SELECT * WHERE {}", agent = NA_character_),
  pattern = "`agent` must be a single non-missing character string"
)
expect_error(
  query_wikidata("SELECT * WHERE {}", headers = c("a", "b")),
  pattern = "`headers` must be NULL or a single non-missing character string"
)
expect_error(
  query_wikidata("SELECT * WHERE {}", timeout = 0),
  pattern = "`timeout` must be a single positive numeric value"
)
expect_error(
  query_wikidata("SELECT * WHERE {}", fallback = NA),
  pattern = "`fallback` must be a single non-missing logical value"
)
expect_error(
  query_wikidata("SELECT * WHERE {}", post = "TRUE"),
  pattern = "`post` must be a single non-missing logical value"
)

local({
  curl_ns <- asNamespace("curl")
  orig_dl <- get("curl_download", envir = curl_ns)
  unlockBinding("curl_download", curl_ns)
  on.exit(
    {
      assign("curl_download", orig_dl, envir = curl_ns)
      lockBinding("curl_download", curl_ns)
    },
    add = TRUE
  )

  # 2a. CSV success with remove_url = TRUE vs remove_url = FALSE, GET with '?'
  # in endpoint
  state <- new.env(parent = emptyenv())
  state$last_url <- NULL
  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      state$last_url <- url
      writeLines(
        c(
          "taxon,label,count",
          "http://www.wikidata.org/entity/Q158572,Swertia,10",
          "https://www.wikidata.org/entity/Q12345,Gentiana,20"
        ),
        destfile
      )
      invisible(destfile)
    },
    envir = curl_ns
  )

  res_strip <- query_wikidata(
    "SELECT * WHERE {}",
    remove_url = TRUE,
    endpoint = "https://example.org/sparql?format=csv",
    fallback = FALSE
  )
  expect_true(grepl("&query=", state$last_url, fixed = TRUE))
  expect_identical(res_strip$taxon, c("Q158572", "Q12345"))
  expect_identical(res_strip$label, c("Swertia", "Gentiana"))
  expect_identical(res_strip$count, c(10L, 20L))

  res_keep_url <- query_wikidata(
    "SELECT * WHERE {}",
    remove_url = FALSE,
    endpoint = "https://example.org/sparql",
    post = TRUE,
    fallback = FALSE
  )
  expect_identical(state$last_url, "https://example.org/sparql")
  expect_identical(
    res_keep_url$taxon,
    c(
      "http://www.wikidata.org/entity/Q158572",
      "https://www.wikidata.org/entity/Q12345"
    )
  )

  # 2b. Legacy argument shims: character timeout -> headers, numeric headers ->
  # timeout
  res_shim1 <- query_wikidata(
    "SELECT * WHERE {}",
    timeout = "text/csv",
    fallback = FALSE
  )
  expect_identical(nrow(res_shim1), 2L)

  res_shim2 <- query_wikidata(
    "SELECT * WHERE {}",
    timeout = FALSE,
    headers = 30L
  )
  expect_identical(nrow(res_shim2), 2L)

  # 2c. HTML/XML error response detection + TSV fallback with RDF literal/URI
  # stripping
  state$call_idx <- 0L
  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      state$call_idx <- state$call_idx + 1L
      if (state$call_idx == 1L) {
        writeLines("  <html><body>Error 502</body></html>", destfile)
      } else {
        writeLines(
          c(
            "?taxon\t?label",
            "<http://www.wikidata.org/entity/Q158572>\tSwertia",
            "<https://www.wikidata.org/entity/Q999>\tGentiana"
          ),
          destfile
        )
      }
      invisible(destfile)
    },
    envir = curl_ns
  )
  res_tsv_fb <- query_wikidata(
    "SELECT ?taxon ?label WHERE {}",
    fallback = FALSE
  )
  expect_identical(names(res_tsv_fb), c("taxon", "label"))
  expect_identical(res_tsv_fb$taxon, c("Q158572", "Q999"))
  expect_identical(res_tsv_fb$label, c("Swertia", "Gentiana"))

  # 0-row TSV response still strips leading '?' and escaped quotes unescape
  state$call_idx <- 0L
  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      state$call_idx <- state$call_idx + 1L
      if (state$call_idx == 1L) {
        writeLines("<html>Error</html>", destfile)
      } else {
        writeLines("?taxon\t?label", destfile)
      }
      invisible(destfile)
    },
    envir = curl_ns
  )
  res_tsv_empty <- query_wikidata(
    "SELECT ?taxon ?label WHERE {}",
    fallback = FALSE
  )
  expect_identical(nrow(res_tsv_empty), 0L)
  expect_identical(names(res_tsv_empty), c("taxon", "label"))

  state$call_idx <- 0L
  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      state$call_idx <- state$call_idx + 1L
      if (state$call_idx == 1L) {
        writeLines("<html>Error</html>", destfile)
      } else {
        writeLines(
          c(
            "?taxon\t?label",
            "<http://www.wikidata.org/entity/Q1>\t\"Quoted \\\"Name\\\"\"@en"
          ),
          destfile
        )
      }
      invisible(destfile)
    },
    envir = curl_ns
  )
  expect_silent(
    res_tsv_quote <- query_wikidata(
      "SELECT ?taxon ?label WHERE {}",
      fallback = FALSE
    )
  )
  expect_identical(res_tsv_quote$label, 'Quoted "Name"')

  # 2d. Primary endpoint fails -> warns and succeeds on QLever fallback endpoint
  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      if (!grepl("qlever", url, fixed = TRUE)) {
        stop("Primary connection timeout")
      }
      writeLines(c("taxon", "http://www.wikidata.org/entity/Q777"), destfile)
      invisible(destfile)
    },
    envir = curl_ns
  )
  expect_warning(
    res_qlever <- query_wikidata("SELECT ?taxon WHERE {}", fallback = TRUE),
    pattern = "Primary endpoint failed.*Retrying with fallback"
  )
  expect_identical(res_qlever$taxon, "Q777")

  # 2e. Both primary and fallback endpoints fail -> stops with combined message
  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      stop("Network unreachable")
    },
    envir = curl_ns
  )
  expect_warning(
    expect_error(
      query_wikidata("SELECT ?taxon WHERE {}", fallback = TRUE),
      pattern = "Both endpoints failed"
    ),
    pattern = "Primary endpoint failed"
  )
  expect_error(
    query_wikidata("SELECT ?taxon WHERE {}", fallback = FALSE),
    pattern = "Network unreachable"
  )

  expect_error(
    taxon_name_to_qid(123),
    pattern = "`taxon_name` must be a single non-missing character string"
  )
  expect_error(
    taxon_name_to_qid(c("Swertia", "Gentiana")),
    pattern = "`taxon_name` must be a single non-missing character string"
  )
  expect_error(
    taxon_name_to_qid(NA_character_),
    pattern = "`taxon_name` must be a single non-missing character string"
  )

  # Successful QID resolution and empty result handling
  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      writeLines(c("taxon", "http://www.wikidata.org/entity/Q158572"), destfile)
      invisible(destfile)
    },
    envir = curl_ns
  )
  expect_identical(taxon_name_to_qid("Swertia"), "Q158572")

  # Deterministic homonym ordering: valid taxon + parent first, then numeric QID
  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      writeLines(
        c(
          "taxon",
          "http://www.wikidata.org/entity/Q999999",
          "http://www.wikidata.org/entity/Q158572"
        ),
        destfile
      )
      invisible(destfile)
    },
    envir = curl_ns
  )
  expect_identical(taxon_name_to_qid("Swertia"), c("Q158572", "Q999999"))

  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      writeLines(
        c(
          "taxon,is_taxon,has_parent",
          "http://www.wikidata.org/entity/Q100,false,false",
          "http://www.wikidata.org/entity/Q500,true,false",
          "http://www.wikidata.org/entity/Q900,true,true"
        ),
        destfile
      )
      invisible(destfile)
    },
    envir = curl_ns
  )
  expect_identical(
    taxon_name_to_qid("HomonymTaxon"),
    c("Q900", "Q500", "Q100")
  )

  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      writeLines("taxon", destfile)
      invisible(destfile)
    },
    envir = curl_ns
  )
  expect_identical(taxon_name_to_qid("NonExistentTaxon"), character(0L))

  # Backslashes and quotes in taxon names are escaped in the SPARQL literal
  query_store <- new.env()
  orig_qw <- get("query_wikidata", envir = asNamespace("cascade"))
  make_capture <- function(store) {
    force(store)
    function(sparql_query, ...) {
      store$q <- sparql_query
      data.frame(taxon = character(0L))
    }
  }
  unlockBinding("query_wikidata", asNamespace("cascade"))
  assign(
    "query_wikidata",
    make_capture(query_store),
    envir = asNamespace("cascade")
  )
  taxon_name_to_qid('a\\" } #')
  assign("query_wikidata", orig_qw, envir = asNamespace("cascade"))
  expect_true(grepl('wdt:P225 "a\\\\\\" } #"', query_store$q, fixed = TRUE))

  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      writeLines(c("structure", "Q415869"), destfile)
      invisible(destfile)
    },
    envir = curl_ns
  )
  wp_out <- wiki_progress(list(Swertia = "SELECT ?structure WHERE {}"))
  expect_identical(names(wp_out), "Swertia")
  expect_identical(wp_out$Swertia$structure, "Q415869")
})

local({
  # 5a. Default unbounded template (start = "0", end = "9999"): excludes
  # deprecated P703 statements and makes DOI/publication date OPTIONAL
  qp_unbounded <- queries_progress(list(Swertia = "Q158572"))
  expect_true(grepl(
    "FILTER NOT EXISTS { ?statement wikibase:rank wikibase:DeprecatedRank }",
    qp_unbounded$Swertia,
    fixed = TRUE
  ))
  expect_true(grepl(
    "OPTIONAL { ?references wdt:P356 ?references_ids. }",
    qp_unbounded$Swertia,
    fixed = TRUE
  ))
  expect_true(grepl(
    "OPTIONAL { ?references wdt:P577 ?art_date. }",
    qp_unbounded$Swertia,
    fixed = TRUE
  ))
  expect_false(grepl("YEAR(?art_date)", qp_unbounded$Swertia, fixed = TRUE))

  # 5b. Bounded date template: still excludes deprecated P703 and keeps
  # optional DOI, while applying the year filter
  qp_def <- queries_progress(
    list(Swertia = "Q158572", Gentiana = "Q158500"),
    start = "1950",
    end = "2025",
    limit = "500"
  )
  expect_identical(names(qp_def), c("Swertia", "Gentiana"))
  expect_true(grepl("wd:Q158572;", qp_def$Swertia, fixed = TRUE))
  expect_true(grepl("wd:Q158500;", qp_def$Gentiana, fixed = TRUE))
  expect_true(grepl(
    "FILTER NOT EXISTS { ?statement wikibase:rank wikibase:DeprecatedRank }",
    qp_def$Swertia,
    fixed = TRUE
  ))
  expect_true(grepl(
    "OPTIONAL { ?references wdt:P356 ?references_ids. }",
    qp_def$Swertia,
    fixed = TRUE
  ))
  expect_true(grepl(">= 1950 )", qp_def$Swertia, fixed = TRUE))
  expect_true(grepl("<= 2025 )", qp_def$Swertia, fixed = TRUE))
  expect_true(grepl("LIMIT 500$", qp_def$Swertia))

  # 5b. Custom query_url from local file
  tmpl_file <- tempfile(fileext = ".sparql")
  on.exit(unlink(tmpl_file), add = TRUE)
  writeLines(
    c(
      paste0(
        "SELECT * WHERE { ?x wdt:P171* wd:Q158572 . ",
        "FILTER(YEAR(?d) >= 0 && YEAR(?d) <= 9999 ) }"
      ),
      "LIMIT 1000000"
    ),
    tmpl_file
  )
  qp_url <- queries_progress(
    list(Test = "Q99999"),
    start = "2000",
    end = "2020",
    limit = "10",
    query_url = tmpl_file
  )
  expect_true(grepl("wd:Q99999", qp_url$Test, fixed = TRUE))
  expect_true(grepl(">= 2000 ", qp_url$Test, fixed = TRUE))
  expect_true(grepl("<= 2020 ", qp_url$Test, fixed = TRUE))
  expect_true(grepl("LIMIT 10$", qp_url$Test))

  # 5c. Failing query_url throws informative error without readLines warnings
  expect_silent(
    expect_error(
      queries_progress(
        list(Test = "Q1"),
        query_url = "/nonexistent/path/to/query.sparql"
      ),
      pattern = "Failed to fetch SPARQL query from"
    )
  )

  # 5d. Legacy 4-part query construction
  qp_leg <- queries_progress(
    list(A = "Q123"),
    start = "1990",
    end = "2010",
    limit = "25",
    query_part_1 = "P1:",
    query_part_2 = ":P2:",
    query_part_3 = ":P3:",
    query_part_4 = ":P4"
  )
  expect_identical(qp_leg$A, "P1:Q123:P2:1990:P3:2010:P4\nLIMIT 25")
})

sc_mock <- data.table::data.table(
  structure_id = c("IK1", "IK2"),
  chemical_pathway = c("Terpenoids", "Alkaloids"),
  chemical_superclass = c("Monoterpenoids", "Indole alkaloids"),
  chemical_class = c("Secoiridoids", "Simple indole")
)
wiki_nonempty <- data.table::data.table(
  structure = c("Q1", "Q2", "Q3"),
  structureLabel = c("CompA", "CompB", "CompC"),
  structure_id = c("IK1", "IK2", "IK1"),
  structureSmiles = c("C=C", NA_character_, "CC#N"),
  taxaLabels = c("Swertia chirayita", "Swertia perennis", "Swertia alpina"),
  taxa = c("Q10", "Q11", "Q12"),
  referencesLabels = c("Ref1", "Ref2", "Ref3"),
  references_ids = c("10.1/1", "10.1/2", "10.1/3"),
  references = c("Q100", "Q101", "Q102")
)
wiki_empty <- data.table::data.table()

tp_res <- tables_progress(
  list(nonempty = wiki_nonempty, empty = wiki_empty),
  structures_classified = sc_mock
)
expect_identical(nrow(tp_res$nonempty), 3L)

# A structure listed twice in LOTUS (classified and unclassified) joins once,
# keeping the classified row
sc_dup <- data.table::rbindlist(list(
  sc_mock,
  data.table::data.table(
    structure_id = "IK1",
    chemical_pathway = "",
    chemical_superclass = "",
    chemical_class = ""
  )
))
tp_dup <- tables_progress(
  list(nonempty = wiki_nonempty),
  structures_classified = sc_dup
)
expect_identical(nrow(tp_dup$nonempty), 3L)
expect_true(all(nzchar(tp_dup$nonempty$chemical_pathway)))
expect_false(any(
  c("references_ids", "structure_id", "structureSmiles") %in%
    names(tp_res$nonempty)
))
expect_identical(
  names(tp_res$nonempty)[1:3],
  c("structureLabel", "structure", "structureImage")
)
expect_true(anyNA(tp_res$nonempty$structureImage))
expect_true(any(
  tp_res$nonempty$structureImage == utils::URLencode("C=C", reserved = TRUE)
))
expect_true(any(tp_res$nonempty$structureImage == "CC%23N"))

# Empty table branch returns 1-row NA template
expect_identical(nrow(tp_res$empty), 1L)
expect_true(all(is.na(tp_res$empty$structure)))
expect_identical(
  names(tp_res$empty),
  c(
    "structureLabel",
    "structure",
    "structureImage",
    "taxaLabels",
    "taxa",
    "referencesLabels",
    "references",
    "chemical_pathway",
    "chemical_superclass",
    "chemical_class"
  )
)

df_gt_edge <- data.frame(
  structureLabel = c("CompA", "CompB"),
  structure = c("https://www.wikidata.org/entity/Q1", NA_character_),
  taxaLabels = c("Swertia", "Gentiana"),
  taxa = c("Q158572", ""),
  referencesLabels = c("Ref1", "Ref2"),
  references = c("Q999", "http://example.org/ref"),
  stringsAsFactors = FALSE
)
gt_no_img <- format_gt(df_gt_edge, title = "Title", subtitle = "Sub")
expect_inherits(gt_no_img, "gt_tbl")

# Offline SPARQL error handling: empty response, JSON error, HTTP 429, remote
# query_url
local({
  curl_ns <- asNamespace("curl")
  orig_dl <- get("curl_download", envir = curl_ns)
  orig_fetch <- get("curl_fetch_memory", envir = curl_ns)
  unlockBinding("curl_download", curl_ns)
  unlockBinding("curl_fetch_memory", curl_ns)
  on.exit(
    {
      if (bindingIsLocked("curl_download", curl_ns)) {
        unlockBinding("curl_download", curl_ns)
      }
      if (bindingIsLocked("curl_fetch_memory", curl_ns)) {
        unlockBinding("curl_fetch_memory", curl_ns)
      }
      assign("curl_download", orig_dl, envir = curl_ns)
      assign("curl_fetch_memory", orig_fetch, envir = curl_ns)
      lockBinding("curl_download", curl_ns)
      lockBinding("curl_fetch_memory", curl_ns)
    },
    add = TRUE
  )

  make_writer <- function(lines) {
    force(lines)
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      if (length(lines) == 0L) {
        file.create(destfile)
      } else {
        writeLines(lines, destfile)
      }
      invisible(destfile)
    }
  }
  assign("curl_download", make_writer(character(0L)), envir = curl_ns)
  expect_error(
    query_wikidata("SELECT * WHERE {}", fallback = FALSE),
    pattern = "empty response"
  )

  assign(
    "curl_download",
    make_writer('{"status": "ERROR", "message": "Malformed query"}'),
    envir = curl_ns
  )
  expect_error(
    query_wikidata("SELECT * WHERE {}", fallback = FALSE),
    pattern = "HTML/XML/JSON"
  )

  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      stop("HTTP error 429: Too Many Requests")
    },
    envir = curl_ns
  )
  expect_error(
    query_wikidata("SELECT * WHERE {}", fallback = FALSE),
    pattern = "Rate limited \\(HTTP 429\\)"
  )

  make_fetch <- function(status, txt) {
    force(status)
    force(txt)
    function(url, handle = NULL) {
      list(status_code = status, content = charToRaw(txt))
    }
  }
  assign(
    "curl_fetch_memory",
    make_fetch(
      200L,
      paste0(
        "SELECT * WHERE { ?x wd:Q158572 . ",
        "FILTER(YEAR(?d) >= 0 && YEAR(?d) <= 9999 ) }\nLIMIT 1000000"
      )
    ),
    envir = curl_ns
  )
  expect_silent(
    qp_http <- queries_progress(
      list(Swertia = "Q158572"),
      start = "2000",
      end = "2020",
      limit = "50",
      query_url = "https://example.org/query.sparql"
    )
  )
  expect_true(grepl("wd:Q158572", qp_http$Swertia, fixed = TRUE))
  expect_true(grepl("LIMIT 50$", qp_http$Swertia))

  assign(
    "curl_fetch_memory",
    make_fetch(429L, "Too Many Requests"),
    envir = curl_ns
  )
  expect_silent(
    expect_error(
      queries_progress(
        list(Swertia = "Q158572"),
        query_url = "https://example.org/query.sparql"
      ),
      pattern = "HTTP status: 429"
    )
  )

  assign(
    "curl_fetch_memory",
    function(url, handle = NULL) stop("simulated network failure"),
    envir = curl_ns
  )
  expect_error(
    queries_progress(
      list(Swertia = "Q158572"),
      query_url = "https://example.org/query.sparql"
    ),
    pattern = "Failed to fetch SPARQL query.*simulated network failure"
  )

  # configure_sparql_handle retains Accept and User-Agent headers on POST
  cfg_handle <- utils::getFromNamespace("configure_sparql_handle", "cascade")
  get_hdrs <- utils::getFromNamespace("handle_getheaders", "curl")
  h_get <- cfg_handle(
    ep = "https://example.org/sparql",
    sparql_query = "SELECT * WHERE {}",
    agent = "cascade-test-agent",
    timeout = 10,
    accept = "text/csv",
    use_post = FALSE
  )
  hdrs_get <- get_hdrs(h_get$handle)
  expect_true(any(grepl("Accept: text/csv", hdrs_get, fixed = TRUE)))
  expect_true(any(grepl(
    "User-Agent: cascade-test-agent",
    hdrs_get,
    fixed = TRUE
  )))

  h_post <- cfg_handle(
    ep = "https://example.org/sparql",
    sparql_query = "SELECT * WHERE {}",
    agent = "cascade-test-agent",
    timeout = 10,
    accept = "text/tab-separated-values",
    use_post = TRUE
  )
  hdrs_post <- get_hdrs(h_post$handle)
  expect_true(any(grepl(
    "Accept: text/tab-separated-values",
    hdrs_post,
    fixed = TRUE
  )))
  expect_true(any(grepl(
    "User-Agent: cascade-test-agent",
    hdrs_post,
    fixed = TRUE
  )))
  expect_true(any(grepl(
    "Content-Type: application/x-www-form-urlencoded",
    hdrs_post,
    fixed = TRUE
  )))
})
