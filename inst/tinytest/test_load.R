library(tinytest)
library(cascade)

check_export_dir <- utils::getFromNamespace("check_export_dir", "cascade")
fread_gz <- utils::getFromNamespace("fread_gz", "cascade")
get_zenodo_file <- utils::getFromNamespace("get_zenodo_file", "cascade")
load_annotations <- utils::getFromNamespace("load_annotations", "cascade")
load_chromatograms <- utils::getFromNamespace("load_chromatograms", "cascade")
load_features <- utils::getFromNamespace("load_features", "cascade")
load_features_informed <- utils::getFromNamespace(
  "load_features_informed",
  "cascade"
)
load_features_not_informed <- utils::getFromNamespace(
  "load_features_not_informed",
  "cascade"
)
load_ms_data <- utils::getFromNamespace("load_ms_data", "cascade")
parse_ms_spectra <- utils::getFromNamespace("parse_ms_spectra", "cascade")
load_name <- utils::getFromNamespace("load_name", "cascade")
cascade_env <- utils::getFromNamespace(".cascade_env", "cascade")
lotus_cache_name <- "5794106_frozen_metadata.csv.gz"

local({
  work_dir <- tempfile("cascade_load_test_")
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)

  withr::local_envvar(
    c(R_USER_CACHE_DIR = file.path(work_dir, "r_user_cache"))
  )
  withr::local_dir(work_dir)
  nested_dir <- file.path(work_dir, "a", "b", "c")
  expect_false(dir.exists(nested_dir))
  ret_dir <- check_export_dir(nested_dir)
  expect_identical(ret_dir, nested_dir)
  expect_true(dir.exists(nested_dir))
  # Idempotent when directory already exists
  expect_identical(check_export_dir(nested_dir), nested_dir)

  plain_csv <- file.path(work_dir, "plain.csv")
  writeLines(c("id,val", "1,10.5", "2,20.5"), plain_csv)
  expect_error(
    check_export_dir(file.path(plain_csv, "x")),
    pattern = "Could not create"
  )
  expect_error(get_zenodo_file(path = work_dir), pattern = "directory")
  dt_plain <- fread_gz(plain_csv)
  expect_identical(dt_plain$id, c(1L, 2L))
  expect_equal(dt_plain$val, c(10.5, 20.5), tolerance = 1e-12)

  gz_path <- file.path(work_dir, "sample.csv.gz")
  gz_con <- gzfile(gz_path, open = "wb")
  writeLines(c("id,val", "3,30.25", "4,40.75"), gz_con)
  close(gz_con)

  dt_gz1 <- fread_gz(gz_path)
  expect_identical(dt_gz1$id, c(3L, 4L))
  expect_equal(dt_gz1$val, c(30.25, 40.75), tolerance = 1e-12)
  # Replacing a file can preserve both its size and modification time.
  stamp <- file.mtime(gz_path)
  gz_con2 <- gzfile(gz_path, open = "wb")
  writeLines(c("id,val", "5,30.25", "6,40.75"), gz_con2)
  close(gz_con2)
  Sys.setFileTime(gz_path, stamp)
  expect_identical(fread_gz(gz_path)$id, c(5L, 6L))

  orig_session_lotus <- cascade_env[["zenodo_lotus_path"]]
  on.exit(
    {
      cascade_env[["zenodo_lotus_path"]] <- orig_session_lotus
    },
    add = TRUE
  )

  # 3a. Existing non-empty file at destination returns immediately
  existing_dest <- file.path(work_dir, "existing_lotus.csv.gz")
  writeLines("dummy_content", existing_dest)
  expect_message(
    res_exist <- get_zenodo_file(path = existing_dest),
    pattern = "Using existing local file"
  )
  expect_identical(res_exist, existing_dest)

  # 3b. Session cache hit (.cascade_env[["zenodo_lotus_path"]])
  cascade_env[["zenodo_lotus_path"]] <- existing_dest
  session_dest <- file.path(work_dir, "sub_session", "from_session.csv.gz")
  expect_message(
    res_sess <- get_zenodo_file(path = session_dest),
    pattern = "Using session-cached Zenodo file"
  )
  expect_identical(res_sess, session_dest)
  expect_true(file.exists(session_dest))
  expect_identical(readLines(session_dest), "dummy_content")
  # Pre-existing 0-byte file forces file.symlink() to fail -> file.copy()
  session_dest_0 <- file.path(
    work_dir,
    "sub_session",
    "zero_session.csv.gz"
  )
  file.create(session_dest_0)
  expect_identical(get_zenodo_file(path = session_dest_0), session_dest_0)
  expect_identical(readLines(session_dest_0), "dummy_content")
  materialize <- utils::getFromNamespace("materialize_cached_file", "cascade")
  expect_error(
    materialize(file.path(work_dir, "evicted.gz"), session_dest_0),
    pattern = "Could not copy cached file"
  )
  expect_identical(readLines(session_dest_0), "dummy_content")

  # 3c. Persistent user cache directory hit keyed by <record_id>_<pattern>
  cascade_env[["zenodo_lotus_path"]] <- NULL
  user_cache_dir <- tools::R_user_dir("cascade", which = "cache")
  dir.create(user_cache_dir, recursive = TRUE, showWarnings = FALSE)
  uc_rec <- "8888888"
  uc_pat <- paste0("test_uc_", Sys.getpid(), ".csv.gz")
  user_cache_file <- file.path(user_cache_dir, paste0(uc_rec, "_", uc_pat))
  dir.create(user_cache_file)
  expect_error(
    get_zenodo_file(
      doi = paste0("10.5281/zenodo.", uc_rec),
      pattern = uc_pat,
      path = file.path(work_dir, "blocked.csv.gz")
    ),
    pattern = "directory"
  )
  unlink(user_cache_file, recursive = TRUE)
  writeLines("user_cached_content", user_cache_file)
  on.exit(unlink(user_cache_file), add = TRUE)

  uc_key <- paste0("zenodo_10.5281/zenodo.", uc_rec, "_", uc_pat)
  uc_dest <- file.path(work_dir, "sub_uc", "lotus.csv.gz")
  expect_message(
    res_uc <- get_zenodo_file(
      doi = paste0("10.5281/zenodo.", uc_rec),
      pattern = uc_pat,
      path = uc_dest
    ),
    pattern = "Using cached Zenodo file"
  )
  expect_identical(res_uc, uc_dest)
  expect_true(file.exists(uc_dest))
  expect_identical(readLines(uc_dest), "user_cached_content")
  cascade_env[[uc_key]] <- NULL

  # 3d. Zenodo API download & error paths (isolated via mocked curl bindings)
  local({
    cascade_env[["zenodo_lotus_path"]] <- NULL
    curl_ns <- asNamespace("curl")
    orig_fetch <- get("curl_fetch_memory", envir = curl_ns)
    orig_dl <- get("curl_download", envir = curl_ns)
    unlockBinding("curl_fetch_memory", curl_ns)
    unlockBinding("curl_download", curl_ns)
    on.exit(
      {
        if (bindingIsLocked("curl_fetch_memory", curl_ns)) {
          unlockBinding("curl_fetch_memory", curl_ns)
        }
        if (bindingIsLocked("curl_download", curl_ns)) {
          unlockBinding("curl_download", curl_ns)
        }
        assign("curl_fetch_memory", orig_fetch, envir = curl_ns)
        assign("curl_download", orig_dl, envir = curl_ns)
        lockBinding("curl_fetch_memory", curl_ns)
        lockBinding("curl_download", curl_ns)
      },
      add = TRUE
    )

    # HTTP 500 error branch (and verify timeout curl_handle creation)
    assign(
      "curl_fetch_memory",
      function(url, handle = NULL) {
        stopifnot(inherits(handle, "curl_handle"))
        list(status_code = 500L, content = charToRaw("Internal Server Error"))
      },
      envir = curl_ns
    )
    expect_error(
      get_zenodo_file(path = file.path(work_dir, "err500.csv.gz")),
      pattern = "Zenodo API request failed \\(HTTP 500\\)"
    )

    # Pattern not found in Zenodo record JSON branch
    assign(
      "curl_fetch_memory",
      function(url, handle = NULL) {
        list(
          status_code = 200L,
          content = charToRaw(paste0(
            '{"files": [{"links": {"self": ',
            '"https://zenodo.org/api/records/123/files/',
            'frozen_metadata.csv.gz.md5"}}]}'
          ))
        )
      },
      envir = curl_ns
    )
    expect_error(
      get_zenodo_file(
        pattern = "frozen_metadata.csv.gz",
        path = file.path(work_dir, "notfound.csv.gz")
      ),
      pattern = "Could not find file matching 'frozen_metadata.csv.gz'"
    )

    # Successful Zenodo JSON match + curl_download (handle + error cleanup)
    assign(
      "curl_fetch_memory",
      function(url, handle = NULL) {
        stopifnot(inherits(handle, "curl_handle"))
        list(
          status_code = 200L,
          content = charToRaw(paste0(
            '{"links":{"self":"https://zenodo.org/api/records/5794106/',
            'files/230101_frozen_metadata.csv.gz",',
            '"content":"https://zenodo.org/api/records/5794106/',
            'files/230101_frozen_metadata.csv.gz/content"}}'
          ))
        )
      },
      envir = curl_ns
    )
    assign(
      "curl_download",
      function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
        stopifnot(inherits(handle, "curl_handle"))
        writeLines("partial_download", destfile)
        stop("simulated transfer failure")
      },
      envir = curl_ns
    )
    expect_error(
      get_zenodo_file(path = file.path(work_dir, "dl", "fail_dl.csv.gz")),
      pattern = "simulated transfer failure"
    )
    expect_identical(
      list.files(user_cache_dir, pattern = "^zenodo_"),
      character(0L)
    )

    assign(
      "curl_download",
      function(url, destfile, ...) file.create(destfile),
      envir = curl_ns
    )
    expect_error(
      get_zenodo_file(path = file.path(work_dir, "empty.csv.gz")),
      pattern = "Empty Zenodo download"
    )

    # A competing writer can claim the cache path during the download.
    lotus_uc <- file.path(user_cache_dir, lotus_cache_name)
    assign(
      "curl_download",
      function(url, destfile, ...) {
        writeLines("download", destfile)
        dir.create(file.path(dirname(destfile), lotus_cache_name))
      },
      envir = curl_ns
    )
    expect_error(
      suppressWarnings(get_zenodo_file(path = file.path(work_dir, "race.gz"))),
      pattern = "Could not save Zenodo file"
    )
    expect_identical(list.files(user_cache_dir, "^zenodo_"), character())
    expect_null(cascade_env[["zenodo_lotus_path"]])
    unlink(lotus_uc, recursive = TRUE)

    assign(
      "curl_download",
      function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
        stopifnot(inherits(handle, "curl_handle"))
        writeLines(paste("downloaded_from", url), destfile)
        invisible(destfile)
      },
      envir = curl_ns
    )
    dl_dest <- file.path(work_dir, "dl", "zenodo_dl.csv.gz")
    expect_message(
      res_dl <- get_zenodo_file(path = dl_dest),
      pattern = "Downloading Zenodo file"
    )
    expect_identical(res_dl, dl_dest)
    expect_identical(
      readLines(dl_dest),
      paste0(
        "downloaded_from https://zenodo.org/api/records/5794106/",
        "files/230101_frozen_metadata.csv.gz/content"
      )
    )
    expect_true(file.exists(lotus_uc))

    # Clearing session cache hits the persistent <record_id>_<pattern> cache
    # without touching the network
    cascade_env[["zenodo_lotus_path"]] <- NULL
    dl_dest2 <- file.path(work_dir, "dl2", "lotus.csv.gz")
    expect_message(
      res_dl2 <- get_zenodo_file(path = dl_dest2),
      pattern = "Using cached Zenodo file"
    )
    expect_identical(res_dl2, dl_dest2)
    expect_identical(readLines(dl_dest2), readLines(dl_dest))

    # Non-LOTUS (doi, pattern) persists under its own <record_id>_<pattern>
    # key even when basename(path) matches
    other_dest <- file.path(work_dir, "dl", "lotus.csv.gz")
    expect_message(
      res_other <- get_zenodo_file(
        doi = "10.5281/zenodo.9999999",
        pattern = "frozen_metadata.csv.gz",
        path = other_dest
      ),
      pattern = "Downloading Zenodo file"
    )
    expect_identical(res_other, other_dest)
    other_uc <- file.path(user_cache_dir, "9999999_frozen_metadata.csv.gz")
    expect_true(file.exists(other_uc))
    other_key <- "zenodo_10.5281/zenodo.9999999_frozen_metadata.csv.gz"
    expect_identical(
      cascade_env[[other_key]],
      normalizePath(other_uc, mustWork = FALSE)
    )
    expect_true(file.exists(other_dest))
    cascade_env[[other_key]] <- NULL
    unlink(c(lotus_uc, other_uc))
  })
  cascade_env[["zenodo_lotus_path"]] <- orig_session_lotus

  ann_file <- file.path(work_dir, "custom_annotations.tsv")
  writeLines(
    c(
      "feature_id\tcandidate_structure_tax_npc_01pat\tother_col",
      "1\tAlkaloids$Terpenoidsu00A7Sub\tkeep$u00A7"
    ),
    ann_file
  )
  dt_ann <- load_annotations(ann_file, show_example = FALSE, mode = "neg")
  expect_identical(
    dt_ann$candidate_structure_tax_npc_01pat,
    "AlkaloidsorTerpenoids$Sub"
  )
  expect_identical(dt_ann$other_col, "keep$u00A7")
  expect_identical(dt_ann$mode, "neg")

  # show_example = TRUE sets requested mode on a copy without mutating data
  dt_ex_neg <- load_annotations(show_example = TRUE, mode = "neg")
  expect_identical(unique(dt_ex_neg$mode), "neg")
  expect_true(all(cascade_annotations$mode == "pos"))

  expect_identical(
    load_name("/some/dir/sample_run.mzML", show_example = FALSE),
    "sample_run.mzML"
  )
  expect_identical(
    load_name(
      "/some/dir/sample_run.mzML",
      default = "def.mzML",
      show_example = TRUE
    ),
    "def.mzML"
  )

  feat_tsv <- file.path(work_dir, "feat.tsv")
  writeLines(c("id\trt\tmz", "10\t5.5\t250.1"), feat_tsv)
  dt_feat <- load_features(feat_tsv, show_example = FALSE)
  expect_identical(dt_feat$id, 10L)

  # show_example = TRUE returns bundled data even when an exported TSV exists
  # under the working directory
  dir.create(file.path(work_dir, "data/interim/peaks"), recursive = TRUE)
  writeLines(
    c("peak_id\tfeature_id", "1\t99"),
    file.path(
      work_dir,
      "data/interim/peaks/210619_AR_06_V_03_2_01_featuresInformed_cad.tsv"
    )
  )
  dt_inf_pkg <- load_features_informed(show_example = TRUE)
  expect_identical(nrow(dt_inf_pkg), 4078L)
  dt_ninf_pkg <- load_features_not_informed(show_example = TRUE)
  expect_identical(nrow(dt_ninf_pkg), 667L)

  # Explicit file path when show_example = FALSE and show_example = TRUE
  inf_custom <- file.path(work_dir, "inf_custom.tsv")
  writeLines(c("peak_id\tfeature_id", "1\t99"), inf_custom)
  expect_identical(
    load_features_informed(inf_custom, show_example = FALSE)$feature_id,
    99L
  )
  expect_identical(
    nrow(load_features_informed(inf_custom, show_example = TRUE)),
    4078L
  )
  expect_identical(
    load_features_not_informed(inf_custom, show_example = FALSE)$feature_id,
    99L
  )
  expect_identical(
    nrow(load_features_not_informed(inf_custom, show_example = TRUE)),
    667L
  )

  # Fallback when file is non-existent and show_example = FALSE (calls
  # fread_gz(file))
  expect_error(
    load_features_informed(
      file = "/nonexistent/inf.tsv",
      show_example = FALSE
    )
  )
  expect_error(
    load_features_not_informed(
      file = "/nonexistent/ninf.tsv",
      show_example = FALSE
    )
  )

  # Invalid ms_data object throws informative error
  expect_error(
    parse_ms_spectra(list(wrong = 1)),
    pattern = "Unsupported `ms_data` object format"
  )

  # 7b. Cold cache vs warm cache in load_ms_data(show_example = TRUE)
  orig_ms_cache <- cascade_env[["example_ms_spectra"]]
  on.exit(
    {
      cascade_env[["example_ms_spectra"]] <- orig_ms_cache
    },
    add = TRUE
  )
  cascade_env[["example_ms_spectra"]] <- NULL
  ms_cold <- load_ms_data(show_example = TRUE)
  expect_true(is.list(ms_cold))
  expect_identical(names(ms_cold), c("rt", "mz", "intensity"))
  ms_warm <- load_ms_data(show_example = TRUE)
  expect_identical(ms_warm$rt, ms_cold$rt)

  # 7c. Real mzML file loading for load_ms_data and load_chromatograms
  # Base64-encoded 64-bit little-endian IEEE754 floats for 100/200, 10/20, 1/2:
  mzml_1scan <- paste0(
    "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n",
    "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\">\n",
    "  <run id=\"r1\">\n",
    "    <spectrumList count=\"1\">\n",
    "      <spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"2\">\n",
    "        <cvParam cvRef=\"MS\" accession=\"MS:1000511\"",
    " name=\"ms level\" value=\"1\"/>\n",
    "        <scanList count=\"1\"><scan>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000016\"",
    " name=\"scan start time\" value=\"15.0\"",
    " unitCvRef=\"UO\" unitAccession=\"UO:0000010\"",
    " unitName=\"second\"/></scan></scanList>\n",
    "        <binaryDataArrayList count=\"2\">\n",
    "          <binaryDataArray encodedLength=\"24\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000514\" name=\"m/z array\"/>",
    "<binary>AAAAAAAAWUAAAAAAAABpQA==</binary></binaryDataArray>\n",
    "          <binaryDataArray encodedLength=\"24\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\"/>",
    "<binary>AAAAAAAAJEAAAAAAAAA0QA==</binary></binaryDataArray>\n",
    "        </binaryDataArrayList>\n",
    "      </spectrum>\n",
    "    </spectrumList>\n",
    "    <chromatogramList count=\"1\">\n",
    "      <chromatogram index=\"0\" id=\"UV#1_CAD_1_0\"",
    " defaultArrayLength=\"2\">\n",
    "        <binaryDataArrayList count=\"2\">\n",
    "          <binaryDataArray encodedLength=\"24\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000595\" name=\"time array\"/>",
    "<binary>AAAAAAAA8D8AAAAAAAAAQA==</binary></binaryDataArray>\n",
    "          <binaryDataArray encodedLength=\"24\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\"/>",
    "<binary>AAAAAAAAJEAAAAAAAAA0QA==</binary></binaryDataArray>\n",
    "        </binaryDataArrayList>\n",
    "      </chromatogram>\n",
    "    </chromatogramList>\n",
    "  </run>\n",
    "</mzML>"
  )
  mzml_file <- file.path(work_dir, "single.mzML")
  writeLines(mzml_1scan, mzml_file)

  ms_from_file <- load_ms_data(mzml_file, show_example = FALSE)
  expect_equal(ms_from_file$rt, 15.0, tolerance = 1e-12)
  expect_equal(ms_from_file$mz[[1L]], c(100, 200), tolerance = 1e-12)
  expect_equal(ms_from_file$intensity[[1L]], c(10, 20), tolerance = 1e-12)

  chrom_from_file <- load_chromatograms(mzml_file, show_example = FALSE)
  expect_identical(names(chrom_from_file), "cad")
  expect_equal(chrom_from_file$cad$rtime, c(1, 2), tolerance = 1e-12)
  expect_equal(chrom_from_file$cad$intensity, c(10, 20), tolerance = 1e-12)

  # Negative polarity filter on positive-only mzML returns empty lists
  ms_neg_empty <- load_ms_data(
    mzml_file,
    show_example = FALSE,
    polarity = "neg"
  )
  expect_identical(
    ms_neg_empty,
    list(rt = numeric(0L), mz = list(), intensity = list())
  )

  # 7d. mzML chromatogram time-array unit conversion and polarity filtering
  # 64-bit floats: c(60, 120) -> AAAAAAAATkAAAAAAAABeQA==
  # 64-bit floats: c(1, 2) -> AAAAAAAA8D8AAAAAAAAAQA==
  # 64-bit floats: 100 -> AAAAAAAAWUA=, 10 -> AAAAAAAAJEA=
  mzml_multi <- paste0(
    "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n",
    "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\">\n",
    "  <run id=\"r1\">\n",
    "    <spectrumList count=\"2\">\n",
    "      <spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"1\">\n",
    "        <cvParam cvRef=\"MS\" accession=\"MS:1000511\"",
    " name=\"ms level\" value=\"1\"/>\n",
    "        <cvParam cvRef=\"MS\" accession=\"MS:1000130\"",
    " name=\"positive scan\"/>\n",
    "        <scanList count=\"1\"><scan>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000016\"",
    " name=\"scan start time\" value=\"10.0\"",
    " unitCvRef=\"UO\" unitAccession=\"UO:0000010\"",
    " unitName=\"second\"/></scan></scanList>\n",
    "        <binaryDataArrayList count=\"2\">\n",
    "          <binaryDataArray encodedLength=\"12\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000514\" name=\"m/z array\"/>",
    "<binary>AAAAAAAAWUA=</binary></binaryDataArray>\n",
    "          <binaryDataArray encodedLength=\"12\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\"/>",
    "<binary>AAAAAAAAJEA=</binary></binaryDataArray>\n",
    "        </binaryDataArrayList>\n",
    "      </spectrum>\n",
    "      <spectrum index=\"1\" id=\"scan=2\" defaultArrayLength=\"1\">\n",
    "        <cvParam cvRef=\"MS\" accession=\"MS:1000511\"",
    " name=\"ms level\" value=\"1\"/>\n",
    "        <cvParam cvRef=\"MS\" accession=\"MS:1000129\"",
    " name=\"negative scan\"/>\n",
    "        <scanList count=\"1\"><scan>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000016\"",
    " name=\"scan start time\" value=\"20.0\"",
    " unitCvRef=\"UO\" unitAccession=\"UO:0000010\"",
    " unitName=\"second\"/></scan></scanList>\n",
    "        <binaryDataArrayList count=\"2\">\n",
    "          <binaryDataArray encodedLength=\"12\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000514\" name=\"m/z array\"/>",
    "<binary>AAAAAAAAWUA=</binary></binaryDataArray>\n",
    "          <binaryDataArray encodedLength=\"12\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\"/>",
    "<binary>AAAAAAAAJEA=</binary></binaryDataArray>\n",
    "        </binaryDataArrayList>\n",
    "      </spectrum>\n",
    "    </spectrumList>\n",
    "    <chromatogramList count=\"2\">\n",
    "      <chromatogram index=\"0\" id=\"UV#1_CAD_1_0\"",
    " defaultArrayLength=\"2\">\n",
    "        <binaryDataArrayList count=\"2\">\n",
    "          <binaryDataArray encodedLength=\"24\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000595\" name=\"time array\"",
    " unitCvRef=\"UO\" unitAccession=\"UO:0000010\"",
    " unitName=\"second\"/>",
    "<binary>AAAAAAAATkAAAAAAAABeQA==</binary></binaryDataArray>\n",
    "          <binaryDataArray encodedLength=\"24\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\"/>",
    "<binary>AAAAAAAAJEAAAAAAAAA0QA==</binary></binaryDataArray>\n",
    "        </binaryDataArrayList>\n",
    "      </chromatogram>\n",
    "      <chromatogram index=\"1\" id=\"BasePeak_0\"",
    " defaultArrayLength=\"2\">\n",
    "        <binaryDataArrayList count=\"2\">\n",
    "          <binaryDataArray encodedLength=\"24\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000595\" name=\"time array\"",
    " unitCvRef=\"UO\" unitAccession=\"UO:0000031\"",
    " unitName=\"minute\"/>",
    "<binary>AAAAAAAA8D8AAAAAAAAAQA==</binary></binaryDataArray>\n",
    "          <binaryDataArray encodedLength=\"24\">",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\"/>",
    "<binary>AAAAAAAAJEAAAAAAAAA0QA==</binary></binaryDataArray>\n",
    "        </binaryDataArrayList>\n",
    "      </chromatogram>\n",
    "    </chromatogramList>\n",
    "  </run>\n",
    "</mzML>"
  )
  mzml_multi_file <- file.path(work_dir, "multi.mzML")
  writeLines(mzml_multi, mzml_multi_file)

  chrom_units <- load_chromatograms(mzml_multi_file, show_example = FALSE)
  expect_equal(chrom_units$cad$rtime, c(1, 2), tolerance = 1e-12)
  expect_equal(chrom_units$bpi$rtime, c(1, 2), tolerance = 1e-12)

  expect_error(
    load_ms_data(mzml_multi_file, polarity = NULL),
    pattern = "both polarities"
  )
  expect_equal(
    load_ms_data(mzml_multi_file, polarity = "pos")$rt,
    10,
    tolerance = 1e-12
  )
  expect_equal(
    load_ms_data(mzml_multi_file, polarity = "neg")$rt,
    20,
    tolerance = 1e-12
  )

  # Negative polarity example chromatograms
  chrom_neg <- load_chromatograms(
    show_example = TRUE,
    example_polarity = "neg"
  )
  expect_identical(names(chrom_neg), c("bpi", "pda", "cad"))
  expect_true(nrow(chrom_neg$cad) > 0L)

  multi <- file.path(work_dir, "two members.csv.gz")
  for (mode in c("wb", "ab")) {
    con <- gzfile(multi, open = mode)
    writeLines(if (mode == "wb") c("id,val", "1,10") else "2,11", con)
    close(con)
  }
  if (nzchar(Sys.which("gzip"))) {
    expect_identical(fread_gz(multi)$val, c(10L, 11L))
  }
  withr::with_envvar(c(PATH = ""), {
    expect_error(fread_gz(multi), pattern = "Install gzip")
  })

  whole_gz <- file.path(work_dir, "whole.csv.gz")
  local({
    con <- gzfile(whole_gz, open = "wb")
    on.exit(close(con))
    writeLines(c("a,b", paste(1:5000, stats::runif(5000L), sep = ",")), con)
  })
  expect_identical(nrow(fread_gz(whole_gz)), 5000L)
  truncated_gz <- file.path(work_dir, "truncated.csv.gz")
  writeBin(
    readBin(whole_gz, "raw", file.size(whole_gz) %/% 2L),
    truncated_gz
  )
  before <- list.files(tempdir(), pattern = "^cascade_gz_")
  expect_error(fread_gz(truncated_gz), pattern = "truncated or corrupt")
  expect_identical(list.files(tempdir(), pattern = "^cascade_gz_"), before)

  # Zero-byte, too-short, and non-gzip .gz files must fail as truncated/corrupt
  zero_gz <- file.path(work_dir, "zero.csv.gz")
  file.create(zero_gz)
  expect_error(fread_gz(zero_gz), pattern = "truncated or corrupt")

  tiny_gz <- file.path(work_dir, "tiny.csv.gz")
  writeBin(as.raw(c(0x1f, 0x8b)), tiny_gz)
  expect_error(fread_gz(tiny_gz), pattern = "truncated or corrupt")

  fake_gz <- file.path(work_dir, "fake.csv.gz")
  writeLines("not a gzip archive at all, just plain text", fake_gz)
  expect_error(fread_gz(fake_gz), pattern = "truncated or corrupt")

  # detect_mzml_chrom_time_units() missing/empty file and compact XML tags
  detect_units <- utils::getFromNamespace(
    "detect_mzml_chrom_time_units",
    "cascade"
  )
  expect_identical(detect_units(NULL), character(0L))
  expect_identical(detect_units(""), character(0L))
  expect_identical(
    detect_units(file.path(work_dir, "does_not_exist.mzML")),
    character(0L)
  )
  compact_mzml <- file.path(work_dir, "compact.mzML")
  writeLines(
    paste0(
      "<mzML><run><chromatogramList count=\"2\">",
      "<chromatogram id=\"c1\"><cvParam accession=\"MS:1000595\" ",
      "unitAccession=\"UO:0000010\"/></chromatogram>",
      "<chromatogram id=\"c2\"><cvParam accession=\"MS:1000595\" ",
      "unitAccession=\"UO:0000031\"/></chromatogram>",
      "</chromatogramList></run></mzML>"
    ),
    compact_mzml
  )
  expect_identical(
    detect_units(compact_mzml),
    c(c1 = "second", c2 = "minute")
  )

  # Chunk (> 4096 lines) without <chromatogram is skipped before unit parsing
  padded_mzml <- file.path(work_dir, "padded.mzML")
  writeLines(
    c(
      rep("<!-- header padding -->", 4100L),
      "<mzML><run><chromatogramList count=\"1\">",
      "<chromatogram id=\"c1\"><cvParam accession=\"MS:1000595\" ",
      "unitAccession=\"UO:0000010\"/></chromatogram>",
      "</chromatogramList></run></mzML>"
    ),
    padded_mzml
  )
  expect_identical(detect_units(padded_mzml), c(c1 = "second"))

  # load_chromatograms() returns empty named list when no headers match
  expect_identical(
    load_chromatograms(mzml_file, headers = c(missing = "NO_SUCH_CHROM")),
    stats::setNames(list(), character(0L))
  )
})
