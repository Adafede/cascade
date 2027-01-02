library(tinytest)
library(cascade)

compare_peaks_fn <- utils::getFromNamespace("compare_peaks", "cascade")
get_peaks_fn <- utils::getFromNamespace("get_peaks", "cascade")

# Regression test 1: compare_peaks() must return 0 (not crash with NaN
# tolerance)
# when the detector peak has <= 1 retention time point.
peaks_prelist_single <- list(
  list_chromato_peaks = list(
    list(rtime = 0.5, intensity = 1.0),
    list(rtime = numeric(0L), intensity = numeric(0L))
  )
)
list_ms_peaks_multi <- list(
  list(list(rtime = c(0.0, 0.5, 1.0), intensity = c(0.2, 1.0, 0.3))),
  list(list(rtime = c(0.0, 0.5, 1.0), intensity = c(0.2, 1.0, 0.3)))
)
expect_identical(
  compare_peaks_fn(1L, list_ms_peaks_multi, peaks_prelist_single),
  list(0)
)
expect_identical(
  compare_peaks_fn(2L, list_ms_peaks_multi, peaks_prelist_single),
  list(0)
)

# Regression test 2: get_peaks(lambdas = "max") on a multi-column matrix must
# select the column with the global maximum rather than indexing by linear
# offset.
rt_grid <- seq(1, 10, by = 1)
col_254 <- c(0, 1, 5, 1, 0, 0, 0, 0, 0, 0)
col_280 <- c(0, 0, 0, 0, 0, 2, 15, 2, 0, 0)
mat_multi <- cbind("254" = col_254, "280" = col_280)
rownames(mat_multi) <- as.character(rt_grid)

res_max <- get_peaks_fn(
  list(sample1 = mat_multi),
  lambdas = "max",
  fit = "raw",
  smooth_type = "none"
)
expect_inherits(res_max, "peak_list")
expect_identical(res_max$sample1$max$rt, 7)
expect_identical(res_max$sample1$max$height, 15)
expect_identical(res_max$sample1$max$start, 5)
expect_identical(res_max$sample1$max$end, 9)

# Regression test 3: get_peaks() on a flat chromatogram with 0 detected peaks
# must return a 0-row data.frame instead of coercing noPeaksMat to a character
# matrix via cbind() and failing with 'non-numeric argument to binary operator'.
mat_flat <- matrix(
  rep(1, 20L),
  ncol = 1L,
  dimnames = list(as.character(1:20), "254")
)
res_flat <- get_peaks_fn(list(s1 = mat_flat), lambdas = "254", fit = "egh")
expect_inherits(res_flat$s1[["254"]], "data.frame")
expect_identical(nrow(res_flat$s1[["254"]]), 0L)

# Regression test 4: get_peaks() when sd.max filters out all detected peaks
# must return a 0-row data.frame instead of failing in cbind() with
# 'arguments imply differing number of rows: 1, 0'.
res_sd_filtered <- get_peaks_fn(
  list(s1 = mat_multi),
  lambdas = "280",
  fit = "gaussian",
  sd.max = 0.01,
  smooth_type = "none"
)
expect_inherits(res_sd_filtered$s1[["280"]], "data.frame")
expect_identical(nrow(res_sd_filtered$s1[["280"]]), 0L)

# Regression test 5: filter_fft() must preserve the DC component when
# round(n * components) < 2L and must not reverse the index range when
# components >= 0.5 or n <= 2L.
filter_fft_fn <- utils::getFromNamespace("filter_fft", "cascade")
expect_equal(
  filter_fft_fn(rep(10, 50L), components = 0.01),
  rep(10, 50L),
  tolerance = 1e-12
)
expect_equal(
  filter_fft_fn(c(2, 4, 6, 8), components = 1.0),
  c(2, 4, 6, 8),
  tolerance = 1e-12
)
expect_equal(
  filter_fft_fn(c(3, 7), components = 0.01),
  c(3, 7),
  tolerance = 1e-12
)
# Zero-mean alternating signal filtered at low cutoff retains zero mean and
# strictly real conjugate symmetry
alt_out <- filter_fft_fn(c(1, 5, -1, -5), components = 0.01)
expect_equal(mean(alt_out), 0, tolerance = 1e-12)
expect_true(sum(alt_out^2) < sum(c(1, 5, -1, -5)^2))

# Regression tests: alignment, TIMA sorting, pseudochromatogram stacking,
# polarity forwarding, and multi-group ordering.

# process_alignment_trace() avoids double normalize_time;
# check_chromatograms_alignment() applies shift in minutes before time
# normalization and forwards normalize_intensity = FALSE.
process_alignment_trace_fn <- utils::getFromNamespace(
  "process_alignment_trace",
  "cascade"
)
rt_seq <- seq(0, 20, by = 0.05)
bpi_df <- data.frame(
  rtime = rt_seq,
  intensity = 100 * exp(-0.5 * ((rt_seq - 10.05) / 0.3)^2)
)
cad_df <- data.frame(
  rtime = rt_seq,
  intensity = 100 * exp(-0.5 * ((rt_seq - 10.00) / 0.3)^2)
)
pat_res <- process_alignment_trace_fn(
  chromatogram_df = cad_df,
  time_min = 0,
  time_max = 20,
  fourier_components = 0.5,
  frequency = 1,
  resample = 1,
  intensity_floor = 0,
  k2 = 250,
  k4 = 1250000,
  sigma = 0,
  smoothing_width = 3,
  baseline_method = "irls",
  improve_signal = FALSE,
  normalize_intensity = FALSE
)
expect_equal(max(pat_res$improved$intensity), 100, tolerance = 1e-12)
expect_equal(max(pat_res$improved$rtime), 20, tolerance = 1e-12)
expect_equal(max(pat_res$baselined$rtime), 20, tolerance = 1e-12)

check_chroms_fn <- utils::getFromNamespace("check_chromatograms", "cascade")
p_align <- check_chroms_fn(
  chromatograms = c("bpi_pos", "cad_pos"),
  chromatograms_list = list(
    chromatogram_bpi_pos_improved = bpi_df,
    chromatogram_cad_pos_improved = cad_df
  ),
  normalize_time = TRUE,
  normalize_intensity = FALSE,
  shift_cad = 0.05,
  type = "improved"
)
pb <- plotly::plotly_build(p_align)
# Trace 1 = CAD (shifted +0.05 -> 10.05 / 20.05), Trace 2 = BPI (10.05 / 20.0)
cad_apex_norm <- pb$x$data[[1L]]$x[which.max(pb$x$data[[1L]]$y)]
bpi_apex_norm <- pb$x$data[[2L]]$x[which.max(pb$x$data[[2L]]$y)]
expect_true(abs(cad_apex_norm - bpi_apex_norm) * 20 < 0.05)
expect_equal(max(pb$x$data[[1L]]$y), 100, tolerance = 1e-12)
expect_equal(max(pb$x$data[[2L]]$y), 100, tolerance = 1e-12)

# prepare_tima_annotations() sorts score_final numerically (not as char)
prep_tima_fn <- utils::getFromNamespace("prepare_tima_annotations", "cascade")
tima_dup <- data.table::data.table(
  feature_id = rep(1L, 5L),
  feature_mz = rep(300, 5L),
  feature_rt = rep(5, 5L),
  candidate_structure_smiles_no_stereo = paste0("C", 1:5),
  candidate_structure_inchikey_connectivity_layer = paste0("IK", 1:5),
  candidate_structure_molecular_formula = rep("CH4", 5L),
  candidate_count_similarity_peaks_matched = rep(5L, 5L),
  feature_spectrum_peaks = rep(10L, 5L),
  candidate_score_similarity = rep(0.8, 5L),
  candidate_library = rep("gnps", 5L),
  score_initial = rep(0.8, 5L),
  score_biological = rep(0.5, 5L),
  score_chemical = rep(0.5, 5L),
  score_final = c("2.0", "1e-05", "10.0", "0.95", "0.5"),
  candidate_structure_organism_occurrence_closest = rep("Sp", 5L),
  feature_pred_tax_npc_01pat_val = rep("P", 5L),
  feature_pred_tax_npc_02sup_val = rep("S", 5L),
  feature_pred_tax_npc_03cla_val = rep("C", 5L),
  feature_pred_tax_npc_01pat_score = rep(0.9, 5L),
  feature_pred_tax_npc_02sup_score = rep(0.9, 5L),
  feature_pred_tax_npc_03cla_score = rep(0.9, 5L),
  candidate_structure_tax_npc_01pat = rep("P", 5L),
  candidate_structure_tax_npc_02sup = rep("S", 5L),
  candidate_structure_tax_npc_03cla = rep("C", 5L)
)
tima_res <- prep_tima_fn(annotations = list(s1 = tima_dup))
expect_identical(tima_res$s1$score_final, "10.0")

# Missing candidate_library with predicted_classes = FALSE returns 0 rows
filter_tima_fn <- utils::getFromNamespace("filter_tima_candidates", "cascade")
tima_no_lib <- data.table::copy(tima_dup)[, candidate_library := NULL]
expect_identical(
  nrow(filter_tima_fn(
    tima_no_lib,
    predicted_classes = FALSE,
    min_score_initial = 0,
    min_score_biological = 0,
    min_score_chemical = 0,
    min_score_final = 0,
    min_matched_peaks_absolute = 0,
    min_matched_peaks_percentage = 0,
    min_peaks = 0,
    libraries = c("gnps")
  )),
  0L
)
# Piped candidates missing optional columns do not crash
tima_piped_no_lib <- data.table::copy(tima_no_lib)
tima_piped_no_lib[, feature_spectrum_peaks := NULL]
tima_piped_no_lib[1L, score_final := "0.8|0.9"]
expect_identical(
  nrow(filter_tima_fn(
    tima_piped_no_lib,
    predicted_classes = FALSE,
    min_score_initial = 0,
    min_score_biological = 0,
    min_score_chemical = 0,
    min_score_final = 0,
    min_matched_peaks_absolute = 0,
    min_matched_peaks_percentage = 0,
    min_peaks = 0,
    libraries = c("gnps")
  )),
  0L
)

# prepare_plot_2() skips peak_area split for NA peak_id, sums equal areas
# without unique(), sorts score_biological numerically, handles >10 pathways
prepare_plot_2_fn <- utils::getFromNamespace("prepare_plot_2", "cascade")
plot_hist_conf_fn <- utils::getFromNamespace(
  "plot_histograms_confident",
  "cascade"
)
pp2_na_in <- data.table::data.table(
  sample = rep("S", 4L),
  species = rep("Sp", 4L),
  peak_id = rep(NA_integer_, 4L),
  peak_rt_apex = c(1, 2, 3, 4),
  peak_area = rep(0.001, 4L),
  feature_id = 1:4,
  feature_area = rep(10, 4L),
  rt = c(1, 2, 3, 4),
  mz = 100 + 1:4,
  comparison_score = rep(0.9, 4L),
  smiles_2D = paste0("C", 1:4),
  inchikey_2D = paste0("IK", 1:4),
  score_biological = c("0.1", "0.9", "0.7", "0.3"),
  score_chemical = rep(0.5, 4L),
  score_final = rep(0.5, 4L),
  best_candidate_organism = rep("Sp", 4L),
  best_candidate_1 = rep("Terpenoids", 4L),
  best_candidate_2 = rep("Mono", 4L),
  best_candidate_3 = rep("C", 4L)
)
pp2_na <- prepare_plot_2_fn(pp2_na_in)
expect_equal(pp2_na$peak_area, rep(0.001, 4L), tolerance = 1e-12)
expect_equal(unique(pp2_na$sum), 0.004, tolerance = 1e-12)

pp2_11_in <- data.table::data.table(
  sample = rep("S", 11L),
  species = rep("Sp", 11L),
  peak_id = 1:11,
  peak_rt_apex = as.numeric(1:11),
  peak_area = seq(1, 11),
  feature_id = 1:11,
  feature_area = rep(10, 11L),
  rt = as.numeric(1:11),
  mz = 100 + 1:11,
  comparison_score = rep(0.9, 11L),
  smiles_2D = paste0("C", 1:11),
  inchikey_2D = paste0("IK", 1:11),
  score_biological = rep(0.5, 11L),
  score_chemical = rep(0.5, 11L),
  score_final = rep(0.5, 11L),
  best_candidate_organism = rep("Sp", 11L),
  best_candidate_1 = paste0("Path", 1:11),
  best_candidate_2 = paste0("Sup", 1:11),
  best_candidate_3 = paste0("Cla", 1:11)
)
pp2_11 <- prepare_plot_2_fn(pp2_11_in)
expect_identical(sum(is.na(pp2_11$color)), 0L)
expect_identical(nlevels(pp2_11$color), 11L)
p11 <- plot_hist_conf_fn(
  pp2_11,
  chromatogram = data.table::data.table(rtime = c(0, 12), intensity = c(0, 1)),
  mode = "neg",
  time_min = 0,
  time_max = 12
)
gb11 <- ggplot2::ggplot_build(p11)
expect_true(all(gb11$data[[2L]]$y <= 0))

# normalize_pseudo_plot_data() groups stack heights by x_val
norm_pseudo_fn <- utils::getFromNamespace(
  "normalize_pseudo_plot_data",
  "cascade"
)
np_distinct <- norm_pseudo_fn(
  dataframe = data.table::data.table(
    peak_rt = c(1, 2, 3, 4),
    feature_rt = c(1, 2, 3, 4),
    peak_area = rep(0.001, 4L),
    feature_area = rep(0.001, 4L),
    name = factor(letters[1:4])
  ),
  chromatogram = data.table::data.table(rtime = c(0, 5), intensity = c(0, 1)),
  level = "max",
  mode = "pos",
  fill_col = "name"
)
expect_equal(np_distinct$dt$y_val, rep(1, 4L), tolerance = 1e-12)

np_stacked <- norm_pseudo_fn(
  dataframe = data.table::data.table(
    peak_rt = c(1, 1, 2),
    feature_rt = c(1, 1, 2),
    peak_area = rep(0.001, 3L),
    feature_area = rep(0.001, 3L),
    name = factor(letters[1:3])
  ),
  chromatogram = data.table::data.table(rtime = c(0, 5), intensity = c(0, 1)),
  level = "max",
  mode = "pos",
  fill_col = "name"
)
expect_equal(np_stacked$dt$y_val, c(0.5, 0.5, 0.5), tolerance = 1e-12)

# load_detector_chromatogram() forwards example_polarity
load_det_fn <- utils::getFromNamespace("load_detector_chromatogram", "cascade")
det_pos <- load_det_fn(
  NULL,
  "cad",
  headers = c(cad = "UV#1_CAD_1_0"),
  show_example = TRUE,
  example_polarity = "pos"
)
det_neg <- load_det_fn(
  NULL,
  "cad",
  headers = c(cad = "UV#1_CAD_1_0"),
  show_example = TRUE,
  example_polarity = "neg"
)
expect_false(identical(det_pos$cad$intensity, det_neg$cad$intensity))

# prepare_plot() orders >10 groups numerically with Other last
prepare_plot_fn <- utils::getFromNamespace("prepare_plot", "cascade")
p12_roots <- c(paste0("P", 1:11), "Other")
ph_12 <- data.table::data.table(
  parents = c(rep("", 12L), p12_roots),
  ids = c(p12_roots, paste0(p12_roots, "-S")),
  labels = c(p12_roots, paste0("S", 1:11), "O"),
  sample = rep("s1", 24L),
  species = rep("sp1", 24L),
  values = c(seq(12, 2), 1, seq(12, 2), 1)
)
pp_12 <- prepare_plot_fn(ph_12)
lvls_12 <- levels(pp_12$ids)
expect_identical(lvls_12[length(lvls_12)], "Other-S")
expect_true(which(lvls_12 == "P2-S") < which(lvls_12 == "P10-S"))

# Signal & peak math invariants
runmean_center_fn <- utils::getFromNamespace("runmean_center", "cascade")
expect_true(all(is.finite(runmean_center_fn(c(1, Inf, 3, NaN, 5), k = 3L))))
expect_true(all(is.finite(filter_fft_fn(c(1, Inf, 3, NaN, 5), 0.1))))

sharpen_fn <- utils::getFromNamespace("signal_sharpening", "cascade")
expect_error(
  sharpen_fn(time = 1:5, intensity = 1:4),
  pattern = "same length"
)

est_shift_fn <- utils::getFromNamespace("estimate_rt_shift", "cascade")
ref_g <- data.frame(rtime = 1:20, intensity = dnorm(1:20, 10, 2))
tgt_g <- data.frame(rtime = 1:20, intensity = dnorm(1:20, 11, 2))
expect_error(est_shift_fn(ref_g, tgt_g, max_shift = -1), pattern = "max_shift")
expect_error(est_shift_fn(ref_g, tgt_g, grid_step = 0), pattern = "grid_step")
expect_identical(est_shift_fn(ref_g, tgt_g, max_shift = 0), 0)
expect_identical(
  est_shift_fn(data.frame(rtime = 1, intensity = 1), tgt_g),
  0
)

improve_fn <- utils::getFromNamespace("improve_signal", "cascade")
df_sorted <- data.frame(
  rtime = seq(0, 5, by = 0.05),
  intensity = dnorm(seq(0, 5, by = 0.05), 2.5, 0.3)
)
df_unsorted <- df_sorted[rev(seq_len(nrow(df_sorted))), ]
expect_equal(
  improve_fn(df_unsorted, frequency = 1, smoothing_width = 3),
  improve_fn(df_sorted, frequency = 1, smoothing_width = 3),
  tolerance = 1e-12
)

# savgol non-integer smooth_window rounds cleanly (no +1 apex shift)
find_peaks_1d_fn <- utils::getFromNamespace("find_peaks_1d", "cascade")
y_gauss <- exp(-0.5 * ((seq_len(2401L) - 1200) / 50)^2)
pk_sg <- find_peaks_1d_fn(
  y_gauss,
  smooth_type = "savgol",
  smooth_window = 0.001
)
expect_identical(pk_sg$pos, 1200L)

# estimate_half_height_bounds handles flat zero plateau without NaN
hh_fn <- utils::getFromNamespace("estimate_half_height_bounds", "cascade")
hh_res <- hh_fn(
  x_obs = 1:5,
  y_obs = c(0, 0, 0, 0, 0),
  apex_obs = 3L,
  row_pos = c(3, 1, 5)
)
expect_true(is.finite(hh_res$t_left) && is.finite(hh_res$t_right))
expect_true(is.finite(hh_res$b_half) && is.finite(hh_res$a_half))

# resolve_lambda_index rejects unknown lambda on named 1-col matrix
mat_1col_named <- matrix(
  c(0, 1, 5, 1, 0),
  ncol = 1L,
  dimnames = list(1:5, "254")
)
expect_error(
  get_peaks_fn(list(s1 = mat_1col_named), lambdas = "999", fit = "raw"),
  pattern = "could not be found"
)
mat_1col_unnamed <- matrix(
  c(0, 1, 5, 1, 0),
  ncol = 1L,
  dimnames = list(1:5, NULL)
)
expect_silent(
  get_peaks_fn(list(s1 = mat_1col_unnamed), lambdas = "999", fit = "raw")
)

# trapz_integral ignores Inf/NaN
trapz_fn <- utils::getFromNamespace("trapz_integral", "cascade")
expect_equal(trapz_fn(c(0, 1, 2), c(1, Inf, 1)), 2, tolerance = 1e-12)

# join_peaks does not mutate callers and keys on id when present in both
join_peaks_fn <- utils::getFromNamespace("join_peaks", "cascade")
ch_multi <- data.table::data.table(
  id = c("s1", "s1", "s2", "s2"),
  rt_1 = c(1, 2, 1, 2),
  rt_2 = c(1, 2, 1, 2),
  intensity = c(10, 10, 20, 20)
)
pk_multi <- data.table::data.table(
  id = c("s1", "s2"),
  peak_id = c(1L, 1L),
  peak_max = c(10, 20),
  rt_apex = c(1.5, 1.5),
  rt_min = c(1, 1),
  rt_max = c(2, 2)
)
ch_orig_key <- data.table::key(ch_multi)
pk_orig_key <- data.table::key(pk_multi)
jp_multi <- join_peaks_fn(ch_multi, pk_multi, min_area = 0)
expect_identical(nrow(jp_multi), 2L)
expect_identical(data.table::key(ch_multi), ch_orig_key)
expect_identical(data.table::key(pk_multi), pk_orig_key)

# prepare_features validates required columns
prep_feat_fn <- utils::getFromNamespace("prepare_features", "cascade")
expect_error(
  prep_feat_fn(data.frame(id = 1), min_intensity = 0, name = "s1"),
  pattern = "Missing required feature column"
)

# transform_ms handles NA rtime and Inf intensity
trans_ms_fn <- utils::getFromNamespace("transform_ms", "cascade")
tm_out <- trans_ms_fn(
  list(list(rtime = c(1, NA, 3, 4), intensity = c(0, 5, 10, Inf)))
)
expect_true(all(is.finite(tm_out[[1L]]$rtime)))
expect_true(all(is.finite(tm_out[[1L]]$intensity)))

# extract_ms_progress handles unsorted rt & mz and honors intensity_threshold
ext_ms_fn <- utils::getFromNamespace("extract_ms_progress", "cascade")
ms_unsorted <- list(
  rt = c(3, 1, 2),
  mz = list(c(200, 100), c(200, 100), c(200, 100)),
  intensity = list(c(1, 5), c(1, 10), c(1, 2))
)
ext_u <- ext_ms_fn(
  xs = 1L,
  ms_data = ms_unsorted,
  rts = list(cbind(rtmin = 0.5, rtmax = 3.5)),
  mzs = list(list(cbind(mzmin = 99, mzmax = 101))),
  intensity_threshold = 0.5
)
expect_equal(ext_u[[1L]][[1L]]$intensity, c(1, 0, 0))

# compare_peaks returns 0 for duplicate retention times (< 2 unique points)
expect_identical(
  compare_peaks_fn(
    1L,
    list(list(list(rtime = c(1, 1, 1), intensity = c(0.1, 0.5, 1)))),
    list(
      list_chromato_peaks = list(list(
        rtime = c(1, 2, 3),
        intensity = c(0, 1, 0)
      ))
    )
  ),
  list(0)
)

# Annotations: no_other keeps Monoterpenoids
no_other_fn <- utils::getFromNamespace("no_other", "cascade")
no_df <- data.table::data.table(
  best_candidate_1 = c(
    "Monoterpenoids",
    "notAnnotated",
    "notClassified",
    "notConfident",
    NA
  )
)
expect_identical(no_other_fn(no_df)$best_candidate_1, "Monoterpenoids")

# apply_acn_correction does not mutate caller & validates acn_time > 0
acn_fn <- utils::getFromNamespace("apply_acn_correction", "cascade")
acn_in <- data.table::data.table(peak_rt_apex = 25, peak_area = 100)
acn_before <- data.table::copy(acn_in)
invisible(acn_fn(acn_in))
expect_identical(acn_in, acn_before)
expect_error(acn_fn(acn_in, acn_time = 0), pattern = "acn_time")

# prepare_literature_hierarchy does not mutate caller
prep_lit_fn <- utils::getFromNamespace(
  "prepare_literature_hierarchy",
  "cascade"
)
lit_in <- data.table::data.table(
  taxa = "Q1",
  taxaLabels = "Sp a",
  references = "R1",
  referencesLabels = "Ref1",
  chemical_pathway = "Terpenoids",
  chemical_superclass = "Mono",
  chemical_class = "Irids"
)
lit_cols_before <- names(lit_in)
invisible(prep_lit_fn(lit_in))
expect_identical(names(lit_in), lit_cols_before)

# dt_left_join disambiguates non-key column colliding with by_x
lj_fn <- utils::getFromNamespace("dt_left_join", "cascade")
lj_res <- lj_fn(
  data.table::data.table(a = 1:2, x = c("p", "q")),
  data.table::data.table(c = 1:2, a = c(10, 20)),
  by = c("a" = "c")
)
expect_identical(lj_res$a, 1:2)
expect_identical(lj_res$a.y, c(10, 20))

# validate_sparql_args & configure_sparql_handle reject Inf timeout
val_sparql_fn <- utils::getFromNamespace("validate_sparql_args", "cascade")
cfg_handle_fn <- utils::getFromNamespace("configure_sparql_handle", "cascade")
expect_error(
  val_sparql_fn("SELECT * {}", TRUE, "https://x", "ag", Inf, TRUE, NULL, FALSE),
  pattern = "finite"
)
expect_error(
  cfg_handle_fn("https://x", "SELECT * {}", "ag", Inf, "text/csv", FALSE),
  pattern = "finite"
)

# format_gt HTML-escapes special characters
fmt_gt_fn <- utils::getFromNamespace("format_gt", "cascade")
gt_esc <- fmt_gt_fn(data.frame(
  structure = '<script>"x"&\'y\'</script>',
  stringsAsFactors = FALSE
))
rendered_html <- as.character(gt::as_raw_html(gt_esc))
expect_false(grepl("<script>", rendered_html, fixed = TRUE))
expect_true(grepl("&lt;script&gt;", rendered_html, fixed = TRUE))

# materialize_cached_file replaces dangling symlink cleanly
local({
  mat_fn <- utils::getFromNamespace("materialize_cached_file", "cascade")
  td_link <- tempfile("link_test_")
  on.exit(unlink(td_link, recursive = TRUE), add = TRUE)
  dir.create(td_link)
  src_f <- file.path(td_link, "src.txt")
  writeLines("hello", src_f)
  dest_l <- file.path(td_link, "dest.txt")
  file.symlink(file.path(td_link, "missing_target"), dest_l)
  mat_fn(src_f, dest_l)
  expect_true(file.exists(dest_l))
  expect_identical(readLines(dest_l), "hello")
})

# detect_mzml_chrom_time_units supports single-quoted attributes
local({
  det_units_fn <- utils::getFromNamespace(
    "detect_mzml_chrom_time_units",
    "cascade"
  )
  mzml_sq <- tempfile(fileext = ".mzML")
  on.exit(unlink(mzml_sq), add = TRUE)
  writeLines(
    c(
      "<mzML>",
      "<spectrumList></spectrumList>",
      "<chromatogram id='CAD1'>",
      paste0(
        "<cvParam accession='MS:1000595' name='time array' ",
        "unitAccession='UO:0000010' unitName='second'/>"
      ),
      "</chromatogram>",
      "</mzML>"
    ),
    mzml_sq
  )
  expect_identical(det_units_fn(mzml_sq), c(CAD1 = "second"))
})

# treemaps_progress preserves parent-child total when dropping notClassified sub
tm_prog_fn <- utils::getFromNamespace("treemaps_progress", "cascade")
lit_nc <- data.table::data.table(
  taxa = c("Q1", "Q2"),
  taxaLabels = c("Sp a", "Sp a"),
  references = c("R1", "R2"),
  referencesLabels = c("Ref1", "Ref2"),
  chemical_pathway = c("Terpenoids", "Terpenoids"),
  chemical_superclass = c("notClassified", "notClassified"),
  chemical_class = c("OtherClass", "notClassified")
)
h_nc <- prep_lit_fn(lit_nc)
expect_true(any(h_nc$labels == "notClassified sub"))
tm_nc <- tm_prog_fn("t1", hierarchies = list(t1 = h_nc), show_title = FALSE)
tm_df <- plotly::plotly_build(tm_nc$t1)$x$data[[1L]]
expect_false(any(tm_df$labels == "notClassified sub"))
parent_idx <- which(tm_df$ids == "Terpenoids-notClassified")
child_idx <- which(tm_df$parents == "Terpenoids-notClassified")
expect_identical(length(parent_idx), 1L)
expect_identical(length(child_idx), 1L)
expect_equal(tm_df$values[parent_idx], 1, tolerance = 1e-12)
expect_equal(
  tm_df$values[parent_idx],
  sum(tm_df$values[child_idx]),
  tolerance = 1e-12
)

# process_compare_peaks exposes and forwards tuning and polarity options
local({
  ca_ns <- asNamespace("cascade")
  fn_names <- c(
    "prepare_detector_stage",
    "load_ms_data",
    "detect_and_align_peaks",
    "extract_and_correlate_xics"
  )
  orig_fns <- stats::setNames(
    lapply(fn_names, get, envir = ca_ns),
    fn_names
  )
  for (nm in fn_names) {
    unlockBinding(nm, ca_ns)
  }
  on.exit(
    {
      for (nm in fn_names) {
        assign(nm, orig_fns[[nm]], envir = ca_ns)
        lockBinding(nm, ca_ns)
      }
    },
    add = TRUE
  )

  captured <- new.env(parent = emptyenv())
  assign(
    "prepare_detector_stage",
    function(...) {
      captured$prep <- list(...)
      list(detector = "cad", name = "mock.mzML", stage = list())
    },
    envir = ca_ns
  )
  assign(
    "load_ms_data",
    function(...) {
      captured$ms <- list(...)
      list(rt = numeric(0), mz = list(), intensity = list())
    },
    envir = ca_ns
  )
  assign(
    "detect_and_align_peaks",
    function(...) {
      captured$peaks <- list(...)
      list(
        list_df_features_with_peaks_long = list(),
        df_features_without_peaks = data.table::data.table(
          id = character(0),
          peak_id = integer(0),
          rt_min = numeric(0),
          rt_apex = numeric(0),
          rt_max = numeric(0),
          integral = numeric(0),
          feature_id = integer(0),
          rt = numeric(0),
          mz = numeric(0),
          area = numeric(0)
        ),
        list_rtr = list(),
        list_mzr = list()
      )
    },
    envir = ca_ns
  )
  assign(
    "extract_and_correlate_xics",
    function(...) {
      captured$xic <- list(...)
      list()
    },
    envir = ca_ns
  )

  exp_dir <- tempfile("cascade_fwd_")
  on.exit(unlink(exp_dir, recursive = TRUE), add = TRUE)

  res_fwd <- process_compare_peaks(
    file = "mock.mzML",
    features = "mock.csv",
    export_dir = exp_dir,
    polarity = "neg",
    intensity_floor = 0.01,
    k2 = 100,
    k4 = 500000,
    sigma = 0.1,
    smoothing_width = 4,
    baseline_method = "als",
    sd_max = 25,
    max_iter = 250,
    noise_threshold = 0.02,
    fit = "gaussian",
    intensity_threshold = 0.25,
    improve_signal = FALSE
  )
  expect_identical(nrow(res_fwd$features_informed), 0L)
  expect_identical(nrow(res_fwd$features_not_informed), 0L)

  expect_identical(captured$prep$intensity_floor, 0.01)
  expect_identical(captured$prep$k2, 100)
  expect_identical(captured$prep$k4, 500000)
  expect_identical(captured$prep$sigma, 0.1)
  expect_identical(captured$prep$smoothing_width, 4)
  expect_identical(captured$prep$baseline_method, "als")
  expect_identical(captured$prep$improve_signal, FALSE)
  expect_identical(captured$ms$polarity, "neg")
  expect_identical(captured$peaks$sd_max, 25)
  expect_identical(captured$peaks$max_iter, 250)
  expect_identical(captured$peaks$noise_threshold, 0.02)
  expect_identical(captured$peaks$fit, "gaussian")
  expect_identical(captured$peaks$intensity_threshold, 0.25)
  expect_identical(captured$xic$intensity_threshold, 0.25)
})

# Targeted regression tests for palette alignment, multi-sample/mode dedup,
# hyphenated pathways, character coercion, short/NA peak traces, NA rtime,
# trailing pipe handling, empty LOTUS short-circuit, and non-mutating scoring.
local({
  # 1. Named palette order and shared-hex safety in plot_histograms_confident()
  pp2_multi_in <- data.table::data.table(
    sample = c("S1", "S1", "S2", "S2"),
    mode = c("pos", "neg", "pos", "pos"),
    species = rep("Sp", 4L),
    peak_id = c(1L, 1L, 1L, 1L),
    peak_rt_apex = c(1, 2, 3, 4),
    peak_area = c(10, 20, 40, 40),
    feature_id = 1:4,
    feature_area = rep(10, 4L),
    rt = c(1, 2, 3, 4),
    mz = 100 + 1:4,
    comparison_score = rep(0.9, 4L),
    smiles_2D = paste0("C", 1:4),
    inchikey_2D = c("IK1", "IK1", "IK2", "IK3"),
    score_biological = c(0.95, 0.85, 0.65, 0.1),
    score_chemical = rep(0.5, 4L),
    score_final = rep(0.5, 4L),
    best_candidate_organism = rep("Sp", 4L),
    best_candidate_1 = c("Alpha", "Alpha", "Beta", "Beta"),
    best_candidate_2 = c("Sub1", "Sub1", "SubA", "SubB"),
    best_candidate_3 = c("C1", "C1", "C2", "C3")
  )
  pp2_multi <- prepare_plot_2_fn(pp2_multi_in)
  expect_identical(nrow(pp2_multi), 4L)
  expect_equal(pp2_multi[sample == "S1" & peak_rt == 1]$peak_area, 10)
  expect_equal(pp2_multi[sample == "S1" & peak_rt == 2]$peak_area, 20)
  expect_equal(pp2_multi[sample == "S2"]$peak_area, c(20, 20))
  # Force a shared hex color across two distinct legend labels
  pp2_shared <- data.table::copy(pp2_multi)
  pp2_shared[, color := factor(rep("#123456", nrow(pp2_shared)))]
  p_shared <- plot_hist_conf_fn(
    pp2_shared,
    chromatogram = data.table::data.table(rtime = c(0, 5), intensity = c(0, 1)),
    time_min = 0,
    time_max = 5
  )
  gb_shared <- ggplot2::ggplot_build(p_shared)
  expect_true(all(gb_shared$data[[2L]]$fill == "#123456"))
  expect_identical(
    length(unique(p_shared$scales$get_scales("fill")$palette.cache)),
    0L
  )

  # 2. Structural level-2 selection with hyphenated pathway names
  ph_hyph <- data.table::data.table(
    parents = c("", "", "Polyketide-derived", "Polyketide-derived-Sub"),
    ids = c(
      "Polyketide-derived",
      "Other",
      "Polyketide-derived-Sub",
      "Polyketide-derived-Sub :: Leaf"
    ),
    labels = c("Polyketide-derived", "Other", "Sub", "Leaf"),
    sample = rep("s1", 4L),
    species = rep("sp1", 4L),
    values = c(10, 0, 10, 10)
  )
  pp_hyph <- prepare_plot_fn(ph_hyph)
  expect_identical(nrow(pp_hyph), 1L)
  expect_identical(as.character(pp_hyph$parents), "Polyketide-derived")
  expect_identical(as.character(pp_hyph$ids), "Polyketide-derived-Sub")

  # 3. make_chromatographiable() coerces character mass/XLogP cleanly
  mc_fn <- utils::getFromNamespace("make_chromatographiable", "cascade")
  mc_df <- data.table::data.table(
    structure_id = c("A", "B", "C"),
    structure_exact_mass = c("250.5", "not_a_number", "2000"),
    structure_xlogp = c("2.1", "1.0", "2.0")
  )
  mc_out <- mc_fn(mc_df)
  expect_identical(mc_out$structure_id, "A")

  # 4. Short (< 3) and NA peak vectors in find_peaks_1d() and fit_single_peak()
  expect_identical(
    nrow(find_peaks_1d_fn(c(1, 2), bounds = TRUE)),
    0L
  )
  expect_identical(find_peaks_1d_fn(c(1, 2), bounds = FALSE), integer(0L))
  na_peak_y <- c(0, 1, NA_real_, 1, 0)
  expect_identical(
    find_peaks_1d_fn(na_peak_y, smooth_type = "none", bounds = FALSE),
    integer(0L)
  )
  fit_single_fn <- utils::getFromNamespace("fit_single_peak", "cascade")
  fit_na_raw <- fit_single_fn(c(2, 1, 3), c(NA, NA, NA), "raw", 10)
  expect_identical(length(fit_na_raw), 7L)
  expect_true(all(is.na(fit_na_raw)))
  fit_na_g <- fit_single_fn(c(2, 1, 3), c(NA, NA, NA), "gaussian", 10)
  expect_identical(length(fit_na_g), 8L)
  expect_true(all(is.na(fit_na_g)))
  fit_na_e <- fit_single_fn(c(2, 1, 3), c(NA, NA, NA), "egh", 10)
  expect_identical(length(fit_na_e), 9L)
  expect_true(all(is.na(fit_na_e)))

  # 5. NA rtime in peaks_progress() and process_alignment_trace()
  pp_na_rt_fn <- utils::getFromNamespace("peaks_progress", "cascade")
  rt_na_df <- data.frame(
    rtime = c(NA_real_, -1, 1, 2, 3, 4, 5),
    intensity = c(100, 100, 0, 1, 10, 1, 0)
  )
  pk_na_rt <- pp_na_rt_fn(rt_na_df, fit = "raw")
  expect_true(all(is.finite(pk_na_rt$rt_apex)))

  pat_na <- process_alignment_trace_fn(
    chromatogram_df = rt_na_df,
    time_min = 0,
    time_max = 6,
    fourier_components = 0.5,
    frequency = 1,
    resample = 1,
    intensity_floor = 0,
    k2 = 250,
    k4 = 1250000,
    sigma = 0,
    smoothing_width = 3,
    baseline_method = "irls",
    improve_signal = FALSE,
    normalize_intensity = TRUE,
    type = "improved"
  )
  expect_true(all(is.finite(pat_na$improved$rtime)))
  expect_null(pat_na$baselined)

  # 6. Trailing-pipe "foo|" returns "" (not "foo") for keep_pos >= 2L
  split_pipe_fn <- utils::getFromNamespace("split_pipe_column", "cascade")
  sel_pipe_fn <- utils::getFromNamespace("select_pipe_candidates", "cascade")
  expect_identical(split_pipe_fn("foo|")[[1L]], c("foo", ""))
  dt_tp <- data.table::data.table(a = "foo|", b = "1|2")
  res_tp <- sel_pipe_fn(dt_tp, keep_rows = 1L, keep_pos = 2L)
  expect_identical(res_tp$a, "")
  expect_identical(res_tp$b, "2")

  # 7. generate_tables() respects explicit file_negative with show_example=TRUE
  # and enrich_tables_with_lotus() returns typed 0-row schema without fetch
  enrich_fn <- utils::getFromNamespace("enrich_tables_with_lotus", "cascade")
  empty_med <- data.table::data.table(
    peak_id = integer(0L),
    peak_rt = numeric(0L),
    peak_area = numeric(0L),
    feature_id = numeric(0L),
    feature_rt = numeric(0L),
    feature_mz = numeric(0L),
    smiles_no_stereo = character(0L),
    best_candidate_1 = character(0L),
    best_candidate_2 = character(0L),
    best_candidate_3 = character(0L),
    score_final = numeric(0L),
    best_candidate_organism = character(0L),
    inchikey_connectivity_layer = character(0L)
  )
  enr_empty <- enrich_fn(empty_med, lotus_path = "/nonexistent/lotus.csv.gz")
  expect_identical(nrow(enr_empty), 0L)
  expect_identical(ncol(enr_empty), 14L)

  tmp_neg_dir <- tempfile("cascade_neg_ex_")
  on.exit(unlink(tmp_neg_dir, recursive = TRUE), add = TRUE)
  dir.create(tmp_neg_dir, recursive = TRUE)
  neg_f <- file.path(tmp_neg_dir, "neg.tsv")
  data.table::fwrite(
    data.table::data.table(
      sample = "neg_sample",
      peak_id = 999L,
      peak_rt_min = 1.0,
      peak_rt_apex = 1.5,
      peak_rt_max = 2.0,
      peak_area = 50,
      feature_id = 123456L,
      feature_rt = 1.5,
      feature_mz = 300.1,
      feature_area = 1000,
      comparison_score = 0.9
    ),
    neg_f,
    sep = "\t"
  )
  pti_fn <- utils::getFromNamespace("prepare_table_inputs", "cascade")
  pti_res <- pti_fn(
    annotations = NULL,
    annotations_negative = NULL,
    file_positive = NULL,
    file_negative = neg_f,
    min_confidence = 0,
    show_example = TRUE
  )
  expect_identical(sum(pti_res$mode == "neg"), 0L)
  expect_true(sum(pti_res$mode == "pos") > 0L)

  # 8. process_compare_peaks(export_dir = NULL) and non-mutation of prelist
  score_fn <- utils::getFromNamespace("score_peak_features", "cascade")
  prelist_orig <- list(
    list_df_features_with_peaks_long = list(
      data.table::data.table(
        id = "s1",
        peak_id = 1L,
        rt_min = 1.0,
        rt_apex = 1.5,
        rt_max = 2.0,
        integral = 10,
        feature_id = 1L,
        rt = 1.5,
        mz = 200,
        area = 100
      )
    ),
    list_chromato_peaks = list(list(rtime = c(1, 2), intensity = c(0, 1))),
    list_rtr = list(cbind(rtmin = 60, rtmax = 120)),
    list_mzr = list(list(cbind(mzmin = 199, mzmax = 201))),
    df_features_without_peaks = data.table::data.table(
      id = "s1",
      peak_id = NA_integer_,
      rt_min = NA_real_,
      rt_apex = NA_real_,
      rt_max = NA_real_,
      integral = NA_real_,
      feature_id = 2L,
      rt = 5.0,
      mz = 300,
      area = 50
    )
  )
  scored_out <- score_fn(
    ms_data = list(
      rt = c(60, 120),
      mz = list(c(200), c(200)),
      intensity = list(c(1), c(10))
    ),
    peaks_prelist = prelist_orig,
    intensity_threshold = 0
  )
  expect_false(
    "comparison_score" %in%
      names(prelist_orig$list_df_features_with_peaks_long[[1L]])
  )
  expect_false(
    "comparison_score" %in% names(prelist_orig$df_features_without_peaks)
  )
  expect_identical(nrow(scored_out$features_informed), 1L)
  expect_identical(nrow(scored_out$features_not_informed), 1L)

  res_no_exp <- process_compare_peaks(show_example = TRUE, export_dir = NULL)
  expect_identical(nrow(res_no_exp$features_informed), 4078L)
  expect_identical(nrow(res_no_exp$features_not_informed), 667L)

  # 9. check_peaks_integration() apex markers sit on plotted trace
  expect_false(
    "intensity_threshold" %in% names(formals(check_peaks_integration))
  )
  p_chk <- check_peaks_integration(show_example = TRUE)
  pb_chk <- plotly::plotly_build(p_chk)
  sig_x <- pb_chk$x$data[[1L]]$x
  sig_y <- pb_chk$x$data[[1L]]$y
  mk_x <- pb_chk$x$data[[2L]]$x
  mk_y <- pb_chk$x$data[[2L]]$y
  expected_mk_y <- stats::approx(
    sig_x,
    sig_y,
    xout = mk_x,
    rule = 2,
    ties = mean
  )$y
  expect_equal(as.numeric(mk_y), expected_mk_y, tolerance = 1e-12)
  expect_true(all(grepl("Fitted peak height:", pb_chk$x$data[[2L]]$text)))
})

# A confident feature sharing its peak takes half of it in the confident bars.
pp2_shared_in <- pp2_na_in[1:2][, `:=`(
  peak_id = 1L,
  peak_area = 1,
  best_candidate_1 = c("Terpenoids", "notConfident")
)]
expect_equal(
  prepare_plot_2_fn(pp2_shared_in, confident_only = TRUE)$peak_area,
  0.5
)
