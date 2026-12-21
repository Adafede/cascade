#' Validate arguments for query_wikidata()
#'
#' @keywords internal
#' @noRd
validate_sparql_args <- function(
  sparql_query,
  remove_url,
  endpoint,
  agent,
  timeout,
  fallback,
  headers,
  post
) {
  chr_args <- list(
    sparql_query = sparql_query,
    endpoint = endpoint,
    agent = agent
  )
  for (nm in names(chr_args)) {
    val <- chr_args[[nm]]
    if (!is.character(val) || length(val) != 1L || is.na(val)) {
      stop(
        "`",
        nm,
        "` must be a single non-missing character string.",
        call. = FALSE
      )
    }
  }
  lgl_args <- list(remove_url = remove_url, fallback = fallback, post = post)
  for (nm in names(lgl_args)) {
    val <- lgl_args[[nm]]
    if (!is.logical(val) || length(val) != 1L || is.na(val)) {
      stop(
        "`",
        nm,
        "` must be a single non-missing logical value.",
        call. = FALSE
      )
    }
  }
  valid_headers <- is.null(headers) ||
    (is.character(headers) && length(headers) == 1L && !is.na(headers))
  if (!valid_headers) {
    stop(
      "`headers` must be NULL or a single non-missing character string.",
      call. = FALSE
    )
  }
  if (
    !is.numeric(timeout) ||
      length(timeout) != 1L ||
      is.na(timeout) ||
      timeout <= 0
  ) {
    stop(
      "`timeout` must be a single positive numeric value (seconds).",
      call. = FALSE
    )
  }
  if (!is.finite(timeout)) {
    stop("`timeout` must be finite.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Build SPARQL GET URL
#'
#' @keywords internal
#' @noRd
build_sparql_url <- function(ep, sparql_query) {
  sep <- if (grepl("?", ep, fixed = TRUE)) "&" else "?"
  paste0(ep, sep, "query=", curl::curl_escape(sparql_query))
}

#' Strip Wikidata entity URI prefixes from character columns
#'
#' @keywords internal
#' @noRd
strip_wikidata_prefix <- function(dt) {
  wd <- "^https?://www\\.wikidata\\.org/entity/"
  for (j in which(vapply(dt, is.character, logical(1L)))) {
    v <- dt[[j]]
    if (any(grepl(wd, v, perl = TRUE), na.rm = TRUE)) {
      data.table::set(dt, j = j, value = sub(wd, "", v, perl = TRUE))
    }
  }
  dt
}

#' Configure curl handle and request URL for a SPARQL query
#'
#' @keywords internal
#' @noRd
configure_sparql_handle <- function(
  ep,
  sparql_query,
  agent,
  timeout,
  accept,
  use_post
) {
  validate_scalar_numeric(timeout, "timeout", min = 0, strict_min = TRUE)
  h <- curl::new_handle()
  hdrs <- list("Accept" = accept, "User-Agent" = agent)
  curl::handle_setopt(
    h,
    timeout_ms = as.integer(ceiling(timeout * 1000)),
    followlocation = 1L,
    accept_encoding = "gzip, deflate"
  )
  if (use_post) {
    hdrs[["Content-Type"]] <- "application/x-www-form-urlencoded"
    curl::handle_setheaders(h, .list = hdrs)
    curl::handle_setopt(
      h,
      post = 1L,
      postfields = paste0("query=", curl::curl_escape(sparql_query))
    )
    return(list(handle = h, url = ep))
  }
  curl::handle_setheaders(h, .list = hdrs)
  list(handle = h, url = build_sparql_url(ep, sparql_query))
}

#' Clean SPARQL TSV literal formatting and leading `?` header prefixes
#'
#' @keywords internal
#' @noRd
clean_sparql_tsv_literals <- function(dt) {
  unescape_tsv <- function(v) {
    esc_idx <- which(!is.na(v) & grepl("\\", v, fixed = TRUE))
    if (length(esc_idx) == 0L) {
      return(v)
    }
    esc_map <- c(
      '\\"' = '"',
      "\\t" = "\t",
      "\\n" = "\n",
      "\\r" = "\r",
      "\\\\" = "\\"
    )
    hits <- gregexpr('\\\\["tnr\\\\]', v[esc_idx])
    regmatches(v[esc_idx], hits) <- lapply(
      regmatches(v[esc_idx], hits),
      function(toks) unname(esc_map[toks])
    )
    v
  }

  data.table::setnames(dt, sub("^\\?", "", names(dt)))
  if (nrow(dt) > 0L) {
    for (j in which(vapply(dt, is.character, logical(1L)))) {
      v <- dt[[j]]
      v <- sub("^<(.+)>$", "\\1", v)
      v <- sub('^"(.*)"(@[a-zA-Z0-9-]+|\\^\\^<[^>]+>)?$', "\\1", v)
      v <- unescape_tsv(v)
      data.table::set(dt, j = j, value = v)
    }
  }
  dt
}

#' Download and parse a CSV or TSV SPARQL response
#'
#' @keywords internal
#' @noRd
parse_sparql_delimited <- function(
  ep,
  sparql_query,
  agent,
  timeout,
  remove_url,
  accept = "text/csv",
  sep = ",",
  use_post = FALSE
) {
  tmp <- tempfile(fileext = if (sep == "\t") ".tsv" else ".csv")
  on.exit(unlink(tmp), add = TRUE)

  req <- configure_sparql_handle(
    ep = ep,
    sparql_query = sparql_query,
    agent = agent,
    timeout = timeout,
    accept = accept,
    use_post = use_post
  )
  curl::curl_download(
    req$url,
    destfile = tmp,
    handle = req$handle,
    quiet = TRUE
  )

  first_line <- if (file.exists(tmp) && file.size(tmp) > 0L) {
    readLines(tmp, n = 1L, warn = FALSE)
  } else {
    character(0L)
  }
  if (length(first_line) == 0L) {
    stop("Endpoint returned an empty response.", call. = FALSE)
  }
  trimmed_first <- trimws(first_line)
  if (
    startsWith(trimmed_first, "<") ||
      startsWith(trimmed_first, "{") ||
      startsWith(trimmed_first, "[")
  ) {
    stop(
      "Endpoint returned non-tabular response (HTML/XML/JSON). ",
      "Check the URL or query syntax.",
      call. = FALSE
    )
  }

  dt <- data.table::fread(
    tmp,
    sep = sep,
    quote = if (sep == "\t") "" else "\"",
    header = TRUE,
    encoding = "UTF-8",
    showProgress = FALSE,
    data.table = TRUE
  )

  if (sep == "\t") {
    dt <- clean_sparql_tsv_literals(dt)
  }
  if (remove_url && nrow(dt) > 0L) {
    dt <- strip_wikidata_prefix(dt)
  }
  dt
}

#' @keywords internal
#' @noRd
format_endpoint_error <- function(err) {
  msg <- conditionMessage(err)
  if (grepl("429|Too Many Requests", msg, ignore.case = TRUE)) {
    paste0("Rate limited (HTTP 429): ", msg)
  } else {
    msg
  }
}

#' Test whether an endpoint error is a parse/format error warranting TSV retry
#'
#' @keywords internal
#' @noRd
is_sparql_format_error <- function(err) {
  msg <- conditionMessage(err)
  grepl(
    paste(
      "non-tabular response",
      "empty response",
      "fread",
      "parse",
      "format",
      "column",
      "quote",
      sep = "|"
    ),
    msg,
    ignore.case = TRUE
  )
}

#' Execute a SPARQL query against one endpoint with CSV->TSV retry
#'
#' Retries with TSV only on parse, format, empty, or non-tabular responses;
#' rate-limit (HTTP 429), timeout, and network errors propagate directly.
#'
#' @keywords internal
#' @noRd
execute_sparql_endpoint <- function(
  ep,
  sparql_query,
  agent,
  timeout,
  remove_url,
  headers = NULL,
  use_post = FALSE
) {
  primary_accept <- if (!is.null(headers) && nzchar(headers)) {
    headers
  } else {
    "text/csv"
  }
  tryCatch(
    parse_sparql_delimited(
      ep = ep,
      sparql_query = sparql_query,
      agent = agent,
      timeout = timeout,
      remove_url = remove_url,
      accept = primary_accept,
      sep = ",",
      use_post = use_post
    ),
    error = function(e) {
      if (!is_sparql_format_error(e)) {
        stop(e)
      }
      message(
        "CSV attempt failed on ",
        ep,
        " (",
        conditionMessage(e),
        ") - retrying with TSV format."
      )
      parse_sparql_delimited(
        ep = ep,
        sparql_query = sparql_query,
        agent = agent,
        timeout = timeout,
        remove_url = remove_url,
        accept = "text/tab-separated-values",
        sep = "\t",
        use_post = use_post
      )
    }
  )
}

#' Normalize legacy positional arguments for `query_wikidata()`
#'
#' @keywords internal
#' @noRd
normalize_legacy_query_args <- function(timeout, headers, fallback) {
  if (
    is.character(timeout) &&
      length(timeout) == 1L &&
      !is.na(timeout) &&
      grepl("/", timeout, fixed = TRUE) &&
      is.null(headers)
  ) {
    headers <- timeout
    timeout <- 3600L
  }
  if (
    !is.null(headers) &&
      is.numeric(headers) &&
      (is.logical(timeout) || is.numeric(timeout))
  ) {
    fallback <- as.logical(timeout)[1L]
    timeout <- headers
    headers <- NULL
  }
  list(timeout = timeout, headers = headers, fallback = fallback)
}

#' Query a SPARQL endpoint
#'
#' Performs a SPARQL query against Wikidata (or another SPARQL 1.1 endpoint)
#' and returns a `data.table`. Requests gzip-compressed CSV (falling back to
#' TSV) streamed directly to disk via `curl` and parsed with
#' [data.table::fread()]. Automatically retries against the QLever Wikidata
#' endpoint (`https://qlever.dev/api/wikidata`) when `fallback = TRUE`.
#'
#' @param sparql_query Character(1). SPARQL query string.
#' @param remove_url Logical(1). Strip `http(s)://www.wikidata.org/entity/`
#'   prefix from character columns (default `TRUE`).
#' @param endpoint Character(1). SPARQL endpoint URL. Default is
#'   `"https://query.wikidata.org/sparql"`.
#' @param agent Character(1). HTTP `User-Agent` header string.
#' @param timeout Numeric(1). Total request timeout in seconds (default
#'   `3600L`).
#' @param fallback Logical(1). Retry with QLever Wikidata endpoint on failure
#'   (default `TRUE`).
#' @param headers Character(1) or `NULL`. Optional `Accept` header for backward
#'   compatibility.
#' @param post Logical(1). Send the SPARQL query as an HTTP POST request body
#'   (`application/x-www-form-urlencoded`) rather than a GET query parameter
#'   (default `FALSE`).
#'
#' @return A `data.table` containing the query results.
#' @export
#'
#' @concept EDAM:operation_0224 Query and retrieval
#' @concept EDAM:data_1086 Compound identifier
#' @concept EDAM:format_3790 SPARQL
#' @concept EDAM:topic_3172 Metabolomics
#'
#' @examples
#' \donttest{
#' q <- paste0(
#'   "SELECT ?taxon WHERE { ",
#'   "?taxon <http://www.wikidata.org/prop/direct/P225> 'Gentiana lutea' . }"
#' )
#' try(query_wikidata(q, timeout = 15L))
#' }
query_wikidata <- function(
  sparql_query,
  remove_url = TRUE,
  endpoint = "https://query.wikidata.org/sparql",
  agent = "https://github.com/adafede/cascade",
  timeout = 3600L,
  fallback = TRUE,
  headers = NULL,
  post = FALSE
) {
  legacy <- normalize_legacy_query_args(timeout, headers, fallback)
  timeout <- legacy$timeout
  headers <- legacy$headers
  fallback <- legacy$fallback

  validate_sparql_args(
    sparql_query = sparql_query,
    remove_url = remove_url,
    endpoint = endpoint,
    agent = agent,
    timeout = timeout,
    fallback = fallback,
    headers = headers,
    post = post
  )

  fallback_ep <- "https://qlever.dev/api/wikidata"

  tryCatch(
    execute_sparql_endpoint(
      ep = endpoint,
      sparql_query = sparql_query,
      agent = agent,
      timeout = timeout,
      remove_url = remove_url,
      headers = headers,
      use_post = post
    ),
    error = function(e) {
      err_msg <- format_endpoint_error(e)
      if (fallback && !identical(endpoint, fallback_ep)) {
        warning(
          "Primary endpoint failed: ",
          err_msg,
          "\nRetrying with fallback: ",
          fallback_ep,
          call. = FALSE
        )
        tryCatch(
          execute_sparql_endpoint(
            ep = fallback_ep,
            sparql_query = sparql_query,
            agent = agent,
            timeout = timeout,
            remove_url = remove_url,
            headers = headers,
            use_post = TRUE
          ),
          error = function(e2) {
            stop(
              "Both endpoints failed.\n",
              "Primary : ",
              err_msg,
              "\n",
              "Fallback: ",
              format_endpoint_error(e2),
              call. = FALSE
            )
          }
        )
      } else {
        stop(err_msg, call. = FALSE)
      }
    }
  )
}
