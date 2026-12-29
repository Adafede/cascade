#' Create an export directory if missing
#'
#' @param dir Character(1) directory path to create if missing.
#'
#' @return Invisibly returns `dir`.
#' @keywords internal
#' @noRd
check_export_dir <- function(dir) {
  if (!dir.exists(dir)) {
    if (
      !dir.create(dir, recursive = TRUE, showWarnings = FALSE) &&
        !dir.exists(dir)
    ) {
      stop("Could not create directory: ", dir, call. = FALSE)
    }
  }
  invisible(dir)
}

#' Read a delimited file, transparently decompressing .gz via base R zlib
#'
#' @param file Character(1) path to a delimited text or `.gz` file.
#' @param ... Additional arguments passed to [data.table::fread()].
#'
#' @return A `data.table`.
#' @keywords internal
#' @noRd
fread_gz <- function(file, ...) {
  if (grepl("\\.gz$", file, ignore.case = TRUE)) {
    info <- file.info(file)
    tmp <- tempfile(pattern = "cascade_gz_", fileext = ".csv")
    on.exit(unlink(tmp), add = TRUE)
    if (is.na(info$size) || info$size < 18) {
      stop("'", file, "' is truncated or corrupt.", call. = FALSE)
    }
    magic <- local({
      con <- file(file, open = "rb")
      on.exit(close(con), add = TRUE)
      readBin(con, what = "raw", n = 2L)
    })
    if (!identical(magic, as.raw(c(0x1f, 0x8b)))) {
      stop("'", file, "' is truncated or corrupt.", call. = FALSE)
    }
    n_bytes <- local({
      con_in <- gzfile(file, open = "rb")
      on.exit(close(con_in), add = TRUE)
      con_out <- file(tmp, open = "wb")
      on.exit(close(con_out), add = TRUE)
      n <- 0
      repeat {
        buf <- readBin(con_in, what = "raw", n = 16777216L)
        if (length(buf) == 0L) {
          break
        }
        writeBin(buf, con_out)
        n <- n + length(buf)
      }
      n
    })
    # gzfile() can silently read a truncated stream. ISIZE covers only
    # the final member (RFC 1952, section 2.3.1), so a mismatch needs a
    # full integrity check before accepting concatenated members.
    trailer <- local({
      con <- file(file, open = "rb")
      on.exit(close(con), add = TRUE)
      seek(con, info$size - 4)
      readBin(con, what = "raw", n = 4L)
    })
    if (sum(as.numeric(trailer) * 256^(0:3)) != n_bytes %% 2^32) {
      gzip <- Sys.which("gzip")
      if (!nzchar(gzip)) {
        stop(
          "File may be truncated or corrupt. Install gzip to verify concatenated archives: ",
          file,
          call. = FALSE
        )
      }
      status <- system2(
        gzip,
        args = c("-t", "--", shQuote(normalizePath(file))),
        stderr = FALSE
      )
      if (status != 0L) {
        stop("'", file, "' is truncated or corrupt.", call. = FALSE)
      }
    }
    file <- tmp
  }
  data.table::fread(file = file, showProgress = FALSE, ...)
}

#' Materialize a cached file at `dest` via symlink or copy
#'
#' @keywords internal
#' @noRd
materialize_cached_file <- function(src, dest) {
  check_export_dir(dirname(dest))
  link_target <- Sys.readlink(dest)
  is_link <- !is.na(link_target) && nzchar(link_target)
  if (!file.exists(dest) && is_link) {
    unlink(dest)
    is_link <- FALSE
  }
  can_symlink <- identical(.Platform$OS.type, "unix") &&
    !file.exists(dest) &&
    !is_link
  if (!can_symlink || !file.symlink(src, dest)) {
    if (!file.copy(src, dest, overwrite = TRUE)) {
      stop("Could not copy cached file to ", dest, call. = FALSE)
    }
  }
  invisible(dest)
}

#' Build a configured curl handle with download timeout
#'
#' @keywords internal
#' @noRd
new_timeout_handle <- function(timeout_s) {
  h <- curl::new_handle()
  curl::handle_setopt(h, timeout = as.integer(timeout_s), followlocation = 1L)
  h
}

#' Resolve matching Zenodo file download URL from record metadata
#'
#' @keywords internal
#' @noRd
resolve_zenodo_download_url <- function(record_id, doi, pattern, timeout_s) {
  api_url <- paste0("https://zenodo.org/api/records/", record_id)
  resp <- curl::curl_fetch_memory(
    api_url,
    handle = new_timeout_handle(timeout_s)
  )
  if (resp$status_code >= 400L) {
    stop(
      sprintf(
        "Zenodo API request failed (HTTP %d) for %s",
        resp$status_code,
        api_url
      ),
      call. = FALSE
    )
  }
  txt <- rawToChar(resp$content)
  pat_escaped <- gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", pattern)
  url_regex <- paste0(
    "https://zenodo[.]org/api/records/[0-9]+/files/[^\"]*",
    pat_escaped,
    '(?=/content"|")'
  )
  m <- regmatches(txt, regexpr(url_regex, txt, perl = TRUE))
  if (length(m) == 0L || !nzchar(m)) {
    stop(
      sprintf(
        "Could not find file matching '%s' in Zenodo record %s",
        pattern,
        doi
      ),
      call. = FALSE
    )
  }
  # A record can list the file metadata link before the content link.
  paste0(m, "/content")
}

#' Download or locate the latest matching file from a Zenodo record DOI
#'
#' @param doi Character(1) Zenodo DOI (default `"10.5281/zenodo.5794106"`).
#' @param pattern Character(1) filename suffix pattern to match in the record.
#' @param path Character(1) destination file path.
#' @param timeout_s Integer(1) download timeout in seconds (default `300L`).
#'
#' @return Invisibly returns `path`.
#' @keywords internal
#' @noRd
get_zenodo_file <- function(
  doi = "10.5281/zenodo.5794106",
  pattern = "frozen_metadata.csv.gz",
  path = .default_lotus_path(),
  timeout_s = 300L
) {
  if (dir.exists(path)) {
    stop("Expected a file, got a directory: ", path, call. = FALSE)
  }
  if (file.exists(path) && file.size(path) > 0) {
    message("Using existing local file: ", path)
    return(invisible(path))
  }

  cache_key <- if (
    identical(doi, "10.5281/zenodo.5794106") &&
      identical(pattern, "frozen_metadata.csv.gz")
  ) {
    "zenodo_lotus_path"
  } else {
    paste0("zenodo_", doi, "_", pattern)
  }
  session_cached <- .cascade_env[[cache_key]]
  if (
    !is.null(session_cached) &&
      file.exists(session_cached) &&
      !dir.exists(session_cached) &&
      file.size(session_cached) > 0
  ) {
    message("Using session-cached Zenodo file: ", session_cached)
    return(materialize_cached_file(session_cached, path))
  }

  record_id <- sub("^.*zenodo\\.", "", doi)
  cache_dir <- tools::R_user_dir("cascade", which = "cache")
  cache_name <- paste0(
    gsub("[^A-Za-z0-9._-]", "_", record_id),
    "_",
    gsub("[^A-Za-z0-9._-]", "_", pattern)
  )
  cache_file <- file.path(cache_dir, cache_name)
  if (dir.exists(cache_file)) {
    stop("Cache file is a directory: ", cache_file, call. = FALSE)
  }
  if (file.exists(cache_file) && file.size(cache_file) > 0) {
    message("Using cached Zenodo file: ", cache_file)
    .cascade_env[[cache_key]] <- normalizePath(cache_file)
    return(materialize_cached_file(cache_file, path))
  }

  dl_url <- resolve_zenodo_download_url(record_id, doi, pattern, timeout_s)
  message("Downloading Zenodo file from ", dl_url)
  check_export_dir(cache_dir)
  tmp_dl <- tempfile(pattern = "zenodo_", tmpdir = cache_dir)
  on.exit(
    if (file.exists(tmp_dl)) {
      unlink(tmp_dl)
    },
    add = TRUE
  )
  curl::curl_download(
    url = dl_url,
    destfile = tmp_dl,
    quiet = TRUE,
    handle = new_timeout_handle(timeout_s)
  )
  if (!isTRUE(file.size(tmp_dl) > 0)) {
    stop("Empty Zenodo download from ", dl_url, call. = FALSE)
  }
  if (!file.rename(tmp_dl, cache_file)) {
    stop("Could not save Zenodo file to ", cache_file, call. = FALSE)
  }
  materialize_cached_file(cache_file, path)
  .cascade_env[[cache_key]] <- normalizePath(cache_file, mustWork = FALSE)
  invisible(path)
}

#' Fetch the LOTUS frozen metadata archive from Zenodo or local cache
#'
#' @param lotus_path Character(1) destination path.
#'
#' @return Invisibly returns `lotus_path`.
#' @keywords internal
#' @noRd
fetch_lotus_file <- function(
  lotus_path = .default_lotus_path()
) {
  message("Getting last LOTUS version")
  get_zenodo_file(
    doi = "10.5281/zenodo.5794106",
    pattern = "frozen_metadata.csv.gz",
    path = lotus_path
  )
}

#' Load annotations
#'
#' @param file Character(1) path to a TIMA annotation TSV/CSV file.
#' @param show_example Logical(1); load bundled `cascade_annotations` dataset.
#' @param mode Character(1) ionization mode (`"pos"` or `"neg"`).
#'
#' @return A `data.table` of structural annotations.
#' @keywords internal
#' @noRd
load_annotations <- function(
  file = NULL,
  show_example = FALSE,
  mode = c("pos", "neg")
) {
  mode <- match.arg(mode)
  if (show_example) {
    cached <- .cascade_env[["example_annotations"]]
    if (is.null(cached)) {
      utils::data(
        "cascade_annotations",
        package = "cascade",
        envir = environment()
      )
      cached <- data.table::as.data.table(cascade_annotations)
      .cascade_env[["example_annotations"]] <- cached
    }
    dt <- data.table::copy(cached)
    data.table::set(dt, j = "mode", value = mode)
    return(dt)
  }

  dt <- fread_gz(file)
  tax_cols <- grepv(
    "candidate_structure_tax",
    names(dt),
    fixed = TRUE
  )
  for (col in tax_cols) {
    v <- dt[[col]]
    if (is.character(v)) {
      v <- gsub("\\$", "or", v)
      v <- gsub("u00A7", "$", v, fixed = TRUE)
      data.table::set(dt, j = col, value = v)
    }
  }
  data.table::set(dt, j = "mode", value = mode)
  dt
}

#' Update mzML chromatogram time-unit parser state for a single XML token
#'
#' @keywords internal
#' @noRd
update_mzml_unit_state <- function(tok, st) {
  if (grepl("^<chromatogram([[:space:]>]|$)", tok)) {
    st$in_chrom <- TRUE
    st$current_id <- NULL
    st$in_time_array <- FALSE
  }
  if (st$in_chrom && is.null(st$current_id)) {
    m <- regmatches(
      tok,
      regexec("(^|[[:space:]])id=[\"']([^\"']+)[\"']", tok)
    )[[1L]]
    if (length(m) >= 3L) {
      st$current_id <- m[3L]
    }
  }
  if (st$in_chrom && grepl("^<cvParam([[:space:]>]|$)", tok)) {
    st$in_time_array <- FALSE
  }
  if (st$in_chrom && grepl("MS:1000595|time array", tok)) {
    st$in_time_array <- TRUE
  }
  if (!is.null(st$current_id) && st$in_time_array) {
    if (
      grepl("UO:0000010", tok, fixed = TRUE) ||
        grepl("unitName=[\"']seconds?[\"']", tok, ignore.case = TRUE)
    ) {
      st$units[[st$current_id]] <- "second"
    } else if (
      grepl("UO:0000031", tok, fixed = TRUE) ||
        grepl("unitName=[\"']minutes?[\"']", tok, ignore.case = TRUE)
    ) {
      st$units[[st$current_id]] <- "minute"
    }
  }
  if (st$in_time_array && grepl("/>|</cvParam>", tok)) {
    st$in_time_array <- FALSE
  }
  if (grepl("</chromatogram>", tok, fixed = TRUE)) {
    st$in_chrom <- FALSE
    st$current_id <- NULL
    st$in_time_array <- FALSE
  }
  invisible(st)
}

#' Detect chromatogram time-array units from an mzML file
#'
#' @param file Character(1) path to an `.mzML` file.
#'
#' @return Named character vector mapping `chromatogramId` to `"second"` or
#'   `"minute"`.
#' @keywords internal
#' @noRd
detect_mzml_chrom_time_units <- function(file) {
  if (is.null(file) || !nzchar(file) || !file.exists(file)) {
    return(character(0L))
  }
  con <- gzfile(file, open = "rt")
  on.exit(close(con), add = TRUE)

  st <- new.env(parent = emptyenv())
  st$units <- character(0L)
  st$in_chrom <- FALSE
  st$current_id <- NULL
  st$in_time_array <- FALSE
  repeat {
    chunk <- readLines(con, n = 4096L, warn = FALSE)
    if (length(chunk) == 0L) {
      break
    }
    if (!st$in_chrom && !any(grepl("<chromatogram", chunk, fixed = TRUE))) {
      next
    }
    tagged <- gsub(
      "</chromatogram>",
      "\n</chromatogram>\n",
      gsub("<(chromatogram|cvParam)([[:space:]>])", "\n<\\1\\2", chunk),
      fixed = FALSE
    )
    tokens <- unlist(strsplit(tagged, "\n", fixed = TRUE), use.names = FALSE)
    for (tok in tokens[nzchar(tokens)]) {
      update_mzml_unit_state(tok, st)
    }
  }
  st$units
}

#' Load chromatograms
#'
#' @param file Character(1) path to an `.mzML` file.
#' @param headers Named character vector mapping detector keys (`"bpi"`,
#'   `"pda"`, `"cad"`) to chromatogram header IDs.
#' @param show_example Logical(1); load bundled example chromatograms.
#' @param example_polarity Character(1) polarity (`"pos"` or `"neg"`) when
#'   `show_example = TRUE`.
#'
#' @return Named list of chromatogram `data.frame`s (`rtime`, `intensity`).
#' @keywords internal
#' @noRd
load_chromatograms <- function(
  file = NULL,
  headers = .default_headers(),
  show_example = FALSE,
  example_polarity = "pos"
) {
  example_polarity <- match.arg(example_polarity, c("pos", "neg"))
  if (show_example) {
    dataset_name <- switch(
      example_polarity,
      "pos" = "cascade_chromatograms_positive",
      "neg" = "cascade_chromatograms_negative"
    )
    utils::data(list = dataset_name, package = "cascade", envir = environment())
    chromatograms_df <- get(dataset_name, envir = environment())
    chrom_col <- chromatograms_df$chromatogram
    rtime_col <- chromatograms_df$rtime
    int_col <- chromatograms_df$intensity
    chromatograms <- lapply(
      names(headers),
      function(chrom_name) {
        sel <- chrom_col == chrom_name
        data.frame(
          rtime = rtime_col[sel],
          intensity = int_col[sel]
        )
      }
    )
    names(chromatograms) <- names(headers)
    return(chromatograms)
  }

  file_pointer <- mzR::openMSfile(file)
  on.exit(mzR::close(file_pointer), add = TRUE)
  file_headers <- mzR::chromatogramHeader(file_pointer)
  matched <- match(headers, file_headers$chromatogramId)
  valid <- !is.na(matched)
  indices <- file_headers$chromatogramIndex[matched[valid]]
  chrom_ids <- file_headers$chromatogramId[matched[valid]]
  if (length(indices) == 0L) {
    return(stats::setNames(list(), character(0L)))
  }
  chromatograms <- mzR::chromatograms(file_pointer, chrom = indices)
  if (is.data.frame(chromatograms)) {
    chromatograms <- list(chromatograms)
  }
  time_units <- detect_mzml_chrom_time_units(file)
  for (i in seq_along(chromatograms)) {
    cid <- chrom_ids[i]
    if (
      cid %in% names(time_units) && identical(unname(time_units[cid]), "second")
    ) {
      chromatograms[[i]]$rtime <- chromatograms[[i]]$rtime / 60
    }
  }
  names(chromatograms) <- names(headers)[valid]
  chromatograms
}

#' Load features
#'
#' @param file Character(1) path to a feature CSV/TSV file.
#' @param show_example Logical(1); load bundled `cascade_features`.
#'
#' @return A `data.table` of MS features.
#' @keywords internal
#' @noRd
load_features <- function(file = NULL, show_example = FALSE) {
  load_example_features_table(
    file = file,
    show_example = show_example,
    dataset_name = "cascade_features"
  )
}

#' @keywords internal
#' @noRd
load_example_features_table <- function(
  file = NULL,
  show_example = FALSE,
  dataset_name
) {
  if (show_example) {
    env <- new.env(parent = emptyenv())
    utils::data(list = dataset_name, package = "cascade", envir = env)
    return(data.table::as.data.table(get(
      dataset_name,
      envir = env,
      inherits = FALSE
    )))
  }
  fread_gz(file)
}

#' Load informed features
#'
#' @param file Character(1) path to an informed feature TSV/CSV file.
#' @param show_example Logical(1); load bundled `cascade_features_informed`.
#'
#' @return A `data.table` of informed MS features.
#' @keywords internal
#' @noRd
load_features_informed <- function(file = NULL, show_example = FALSE) {
  load_example_features_table(
    file = file,
    show_example = show_example,
    dataset_name = "cascade_features_informed"
  )
}

#' Load non-informed features
#'
#' @param file Character(1) path to a non-informed feature TSV/CSV file.
#' @param show_example Logical(1); load bundled `cascade_features_not_informed`.
#'
#' @return A `data.table` of non-informed MS features.
#' @keywords internal
#' @noRd
load_features_not_informed <- function(file = NULL, show_example = FALSE) {
  load_example_features_table(
    file = file,
    show_example = show_example,
    dataset_name = "cascade_features_not_informed"
  )
}

#' Load MS1 spectral data
#'
#' @param file Character(1) path to an `.mzML` file.
#' @param show_example Logical(1); load bundled `cascade_ms_data`.
#' @param polarity Polarity filter (`"pos"`, `"neg"`, or `NULL` for a file with
#'   a single polarity).
#'
#' @return Named list with elements `rt` (numeric vector), `mz` (list of numeric
#'   vectors), and `intensity` (list of numeric vectors).
#' @keywords internal
#' @noRd
load_ms_data <- function(file = NULL, show_example = FALSE, polarity = NULL) {
  if (!is.null(polarity)) {
    polarity <- match.arg(polarity, c("pos", "neg"))
  }
  if (show_example) {
    message(
      "Loading example MS data from package data, ",
      "doing it on disk will be more efficient"
    )
    cached <- .cascade_env[["example_ms_spectra"]]
    if (!is.null(cached)) {
      return(cached)
    }
    utils::data(
      list = "cascade_ms_data",
      package = "cascade",
      envir = environment()
    )
    parsed <- parse_ms_spectra(cascade_ms_data)
    .cascade_env[["example_ms_spectra"]] <- parsed
    return(parsed)
  }

  fh <- mzR::openMSfile(file)
  on.exit(mzR::close(fh), add = TRUE)
  hdr <- mzR::header(fh)
  keep_scan <- hdr$msLevel == 1L
  if (!is.null(polarity)) {
    target_pol <- if (polarity == "pos") 1L else 0L
    keep_scan <- keep_scan & (hdr$polarity == target_pol)
  }
  ms1_idx <- which(keep_scan)
  if (all(0:1 %in% hdr$polarity[ms1_idx])) {
    stop(
      "The file holds MS1 scans of both polarities; set `polarity` to 'pos' ",
      "or 'neg'.",
      call. = FALSE
    )
  }
  if (length(ms1_idx) == 0L) {
    return(list(rt = numeric(0L), mz = list(), intensity = list()))
  }
  rts <- hdr$retentionTime[ms1_idx]
  ord <- order(rts)
  ms1_idx <- ms1_idx[ord]
  rts <- rts[ord]
  pks <- mzR::peaks(fh, scans = ms1_idx)
  if (is.matrix(pks)) {
    pks <- list(pks)
  }
  list(
    rt = rts,
    mz = lapply(pks, function(m) m[, 1L]),
    intensity = lapply(pks, function(m) m[, 2L])
  )
}

#' Validate pre-parsed spectral container
#'
#' @param ms_data Named list with elements `rt`, `mz`, and `intensity`.
#'
#' @return Validated named list with `rt`, `mz`, and `intensity`.
#' @keywords internal
#' @noRd
parse_ms_spectra <- function(ms_data) {
  if (is.list(ms_data) && all(c("rt", "mz", "intensity") %in% names(ms_data))) {
    return(ms_data)
  }
  stop("Unsupported `ms_data` object format.", call. = FALSE)
}

#' Load sample name
#'
#' @param file Character(1) file path.
#' @param default Character(1) default sample name when `show_example = TRUE`.
#' @param show_example Logical(1); return `default` instead of `basename(file)`.
#'
#' @return Character(1) sample filename.
#' @keywords internal
#' @noRd
load_name <- function(
  file = NULL,
  default = "210619_AR_06_V_03_2_01.mzML",
  show_example = FALSE
) {
  if (show_example) default else basename(file)
}
