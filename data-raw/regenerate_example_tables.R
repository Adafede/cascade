# Reproducible script to regenerate `data/cascade_features_informed.rda`
# and `data/cascade_features_not_informed.rda` directly from
# `process_compare_peaks(show_example = TRUE)`.

pkgload::load_all(".", export_all = FALSE, helpers = FALSE, quiet = TRUE)

tmp_export <- tempfile("cascade_regen_")
dir.create(tmp_export, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(tmp_export, recursive = TRUE), add = TRUE)

res <- process_compare_peaks(show_example = TRUE, export_dir = tmp_export)

to_plain_df <- function(dt) {
  df <- as.data.frame(dt, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  stopifnot(inherits(df, "data.frame"), !inherits(df, "data.table"))
  df
}

cascade_features_informed <- to_plain_df(res$features_informed)
cascade_features_not_informed <- to_plain_df(res$features_not_informed)

dir.create("data", showWarnings = FALSE)
out_inf <- "data/cascade_features_informed.rda"
out_ninf <- "data/cascade_features_not_informed.rda"

save(cascade_features_informed, file = out_inf, compress = "bzip2", version = 3)
save(
  cascade_features_not_informed,
  file = out_ninf,
  compress = "bzip2",
  version = 3
)

report_table <- function(df, name, path) {
  num_cols <- vapply(df, is.numeric, logical(1L))
  num_sums <- vapply(
    df[num_cols],
    function(v) sum(v, na.rm = TRUE),
    numeric(1L)
  )
  cat(
    sprintf(
      "%s: %d rows x %d cols | md5=%s | size=%d bytes\n",
      name,
      nrow(df),
      ncol(df),
      unname(tools::md5sum(path)),
      as.integer(file.size(path))
    )
  )
  cat("  cols:", paste(names(df), collapse = ", "), "\n")
  cat(
    "  numeric sums:",
    paste(sprintf("%s=%.6f", names(num_sums), num_sums), collapse = "; "),
    "\n"
  )
}

report_table(cascade_features_informed, "cascade_features_informed", out_inf)
report_table(
  cascade_features_not_informed,
  "cascade_features_not_informed",
  out_ninf
)
