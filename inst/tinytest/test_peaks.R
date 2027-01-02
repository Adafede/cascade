library(tinytest)
library(cascade)

peaks_progress <- utils::getFromNamespace("peaks_progress", "cascade")
join_peaks <- utils::getFromNamespace("join_peaks", "cascade")
normalize_chromato <- utils::getFromNamespace("normalize_chromato", "cascade")
prepare_features <- utils::getFromNamespace("prepare_features", "cascade")
prepare_peaks <- utils::getFromNamespace("prepare_peaks", "cascade")
prepare_rt <- utils::getFromNamespace("prepare_rt", "cascade")
prepare_mz <- utils::getFromNamespace("prepare_mz", "cascade")
preprocess_peaks <- utils::getFromNamespace("preprocess_peaks", "cascade")
transform_ms <- utils::getFromNamespace("transform_ms", "cascade")
extract_ms_progress <- utils::getFromNamespace("extract_ms_progress", "cascade")
# transform_ms tested below without legacy extract_ms_peak wrapper
compare_peaks <- utils::getFromNamespace("compare_peaks", "cascade")

chrom_dt <- data.table::data.table(
  id = rep("s1", 6L),
  rt_1 = c(1, 2, 3, 5, 6, 7),
  rt_2 = c(1, 2, 3, 5, 6, 7),
  intensity = c(10, 20, 10, 30, 60, 30)
)
peaks_dt <- data.table::data.table(
  id = c("s1", "s1"),
  peak_id = c(1L, 2L),
  peak_max = c(20, 60),
  rt_apex = c(2, 6),
  rt_min = c(1, 5),
  rt_max = c(3, 7)
)
# Peak 1 trapezoidal integral = 30, Peak 2 trapezoidal integral = 90,
# total = 120 -> fractions 0.25 and 0.75
jp_exact <- join_peaks(chrom_dt, peaks_dt, min_area = 0.25)
expect_identical(nrow(jp_exact), 2L)
expect_equal(jp_exact$integral, c(30, 90), tolerance = 1e-12)

jp_above <- join_peaks(chrom_dt, peaks_dt, min_area = 0.2501)
expect_identical(nrow(jp_above), 1L)
expect_identical(jp_above$peak_id, 2L)
expect_equal(jp_above$integral, 90, tolerance = 1e-12)

df_xy <- data.frame(
  rtime = c(1, 2, 3, 4, 5),
  intensity = c(10, 20, 60, 110, 10)
)
# Slice [2, 4] has intensities c(20, 60, 110) -> normalized c(0, 40/90, 1)
pk_bounds <- data.frame(rt_min = 2, rt_max = 4)
nc_res <- normalize_chromato(pk_bounds, df_xy, intensity_threshold = 40 / 90)
expect_identical(nc_res$rtime, c(2, 3, 4))
expect_equal(nc_res$intensity, c(0, 40 / 90, 1.0), tolerance = 1e-12)

nc_above <- normalize_chromato(pk_bounds, df_xy, intensity_threshold = 0.5)
expect_equal(nc_above$intensity, c(0, 0, 1), tolerance = 1e-12)

# Empty slice
nc_empty <- normalize_chromato(data.frame(rt_min = 10, rt_max = 12), df_xy)
expect_identical(nrow(nc_empty), 0L)
expect_identical(names(nc_empty), c("rtime", "intensity"))

sample_nm <- "sample.mzML"
raw_feat <- data.frame(
  id = c("101", "102", "103"),
  rt = c("1.5", "2.5", "3.5"),
  mz = c("300.1", "400.2", "500.3"),
  area = c("1000", "2000", "3000"),
  sample_area = c("900", "2000", "2500"),
  status = c("DETECTED", "ESTIMATED", "DETECTED"),
  rt_min = c("1.4", "2.4", "3.4"),
  rt_max = c("1.6", "2.6", "3.6"),
  mz_min = c("300.09", "400.19", "500.29"),
  mz_max = c("300.11", "400.21", "500.31"),
  int_min = c("10", "20", "30"),
  int_max = c("500", "9000", "1000"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
names(raw_feat)[5:12] <- c(
  paste0("datafile:", sample_nm, ":area"),
  paste0("datafile:", sample_nm, ":feature_state"),
  paste0("datafile:", sample_nm, ":rt_range:min"),
  paste0("datafile:", sample_nm, ":rt_range:max"),
  paste0("datafile:", sample_nm, ":mz_range:min"),
  paste0("datafile:", sample_nm, ":mz_range:max"),
  paste0("datafile:", sample_nm, ":intensity_range:min"),
  paste0("datafile:", sample_nm, ":intensity_range:max")
)
pf_500 <- prepare_features(raw_feat, min_intensity = 500, name = sample_nm)
expect_identical(pf_500$feature_id, c(101, 103))
# The row-level `area` is aggregated over all samples of the feature list.
expect_identical(pf_500$area, c(900, 2500))
expect_identical(data.table::key(pf_500), c("rt_1", "rt_2"))

pf_501 <- prepare_features(raw_feat, min_intensity = 501, name = sample_nm)
expect_identical(pf_501$feature_id, 103)

pp_res <- prepare_peaks(data.frame(rtime = c(2, 4, 10), intensity = c(5, 9, 7)))
expect_equal(pp_res$rtime, c(0, 0.25, 1), tolerance = 1e-12)
expect_identical(pp_res$intensity, c(5, 9, 7))

pp_empty <- prepare_peaks(data.frame(
  rtime = numeric(0L),
  intensity = numeric(0L)
))
expect_identical(pp_empty$rtime, numeric(0L))
expect_identical(pp_empty$intensity, numeric(0L))

prt <- prepare_rt(
  data.frame(rt_min = c(1.5, 9), rt_max = c(2.5, 9)),
  shift = 0.5
)
expect_identical(prt, cbind(rtmin = 120, rtmax = 180))

pmz <- prepare_mz(data.frame(
  mz_min = c(100.1, 200.2),
  mz_max = c(100.3, 200.4)
))
expect_identical(
  pmz,
  list(
    cbind(mzmin = 100.1, mzmax = 100.3),
    cbind(mzmin = 200.2, mzmax = 200.4)
  )
)

t_seq <- seq(0, 10, by = 0.1)
y_seq <- 100 * exp(-((t_seq - 5)^2) / 0.2)
df_xy_synth <- data.frame(rtime = t_seq, intensity = y_seq)
df_long_synth <- data.table::data.table(
  id = "1",
  rtime = t_seq,
  intensity = y_seq,
  rt_1 = t_seq,
  rt_2 = t_seq
)
# Non-overlapping feature at rt [20.0, 25.0] (outside chromatogram [0, 10])
feat_no_ov <- data.table::data.table(
  feature_id = 1,
  rt = 22.0,
  mz = 250.1,
  area = 500,
  rt_1 = 20.0,
  rt_2 = 25.0,
  mz_min = 250.09,
  mz_max = 250.11,
  intensity_min = 10,
  intensity_max = 1000
)
data.table::setkey(feat_no_ov, rt_1, rt_2)
pp_no_ov <- preprocess_peaks(
  detector = "cad",
  df_features = feat_no_ov,
  df_long = df_long_synth,
  df_xy = df_xy_synth,
  shift = 0,
  min_area = 0.01,
  fit = "gaussian"
)
expect_identical(length(pp_no_ov$list_df_features_with_peaks_long), 0L)
expect_identical(nrow(pp_no_ov$df_features_without_peaks), 1L)

# Overlapping feature at rt [4.5, 5.5]
feat_ov <- data.table::copy(feat_no_ov)
feat_ov[, `:=`(rt = 5.0, rt_1 = 4.5, rt_2 = 5.5)]
data.table::setkey(feat_ov, rt_1, rt_2)
pp_ov <- preprocess_peaks(
  detector = "cad",
  df_features = feat_ov,
  df_long = df_long_synth,
  df_xy = df_xy_synth,
  shift = 0,
  min_area = 0.01,
  fit = "gaussian"
)
expect_identical(length(pp_ov$list_df_features_with_peaks_long), 1L)
expect_identical(nrow(pp_ov$df_features_without_peaks), 0L)

raw_xic <- list(
  list(
    intensity = c(NA_real_, 10, 30, 50, 110),
    rtime = c(1, 5, 2, 4, 3)
  ),
  list(
    intensity = numeric(0L),
    rtime = numeric(0L)
  )
)
tms <- transform_ms(raw_xic, min_intensity = 0.2)
# Valid intensities: 10, 30, 50, 110 -> norm: 0, 0.2, 0.4, 1.0
expect_equal(tms[[1L]]$rtime, c(5, 2, 4, 3), tolerance = 1e-12)
expect_equal(tms[[1L]]$intensity, c(0, 0.2, 0.4, 1.0), tolerance = 1e-12)
expect_identical(nrow(tms[[2L]]), 0L)

ms_synth <- list(
  rt = c(10, 20, 30, 40),
  mz = list(
    numeric(0L),
    c(100.0, 200.0, 200.05),
    c(100.0, 200.02),
    c(100.0, 200.01, 200.04)
  ),
  intensity = list(
    numeric(0L),
    c(10, 100, 50),
    c(30, 200),
    c(50, 300, 100)
  )
)
rts_list <- list(
  cbind(rtmin = 5, rtmax = 8), # Peak 1: no scans in window (r_rt <= l_rt)
  # Peak 2: scans 1..4 (scan 1 is empty, scans 2..4 have 1 or 2 hits)
  cbind(rtmin = 10, rtmax = 40)
)
mzs_list <- list(
  list(cbind(mzmin = 99.9, mzmax = 100.1)),
  list(
    # Feature 1: single hit per scan (10, 30, 50)
    cbind(mzmin = 99.9, mzmax = 100.1),
    # Feature 2: multi-hit summed per scan (150, 200, 400)
    cbind(mzmin = 199.9, mzmax = 200.1)
  )
)
ext_res <- extract_ms_progress(
  xs = 1:2,
  ms_data = ms_synth,
  rts = rts_list,
  mzs = mzs_list
)
expect_identical(nrow(ext_res[[1L]][[1L]]), 0L)
# Feature 1 in Peak 2: raw intensities (0, 10, 30, 50); the empty scan is zero
expect_equal(ext_res[[2L]][[1L]]$intensity, c(0, 0.2, 0.6, 1))
expect_equal(ext_res[[2L]][[1L]]$rtime, c(0, 1 / 3, 2 / 3, 1))
# Feature 2 in Peak 2: raw summed intensities (0, 150, 200, 400)
expect_equal(ext_res[[2L]][[2L]]$intensity, c(0, 0.375, 0.5, 1))

trapz_integral <- utils::getFromNamespace("trapz_integral", "cascade")
expect_identical(trapz_integral(numeric(0L), numeric(0L)), 0)
expect_identical(trapz_integral(1.5, 25), 0)
expect_equal(trapz_integral(c(0, 1, 2), c(0, 2, 0)), 2)
expect_equal(trapz_integral(c(2, 0, 1), c(0, 0, 2)), 2)

# Flat slice in normalize_chromato and zero-integral join_peaks
nc_flat <- normalize_chromato(
  data.frame(rt_min = 0, rt_max = 10),
  data.frame(rtime = c(1, 2, 3), intensity = c(5, 5, 5)),
  intensity_threshold = 0
)
expect_identical(nc_flat$intensity, c(0, 0, 0))

jp_zero <- join_peaks(
  data.table::data.table(
    id = "s1",
    rt_1 = c(1, 2, 3),
    rt_2 = c(1, 2, 3),
    intensity = c(0, 0, 0)
  ),
  data.table::data.table(
    peak_id = 1L,
    peak_max = 0,
    rt_apex = 2,
    rt_min = 1,
    rt_max = 3
  ),
  min_area = 0
)
expect_identical(nrow(jp_zero), 0L)

# 1. Empty ms_pks
expect_identical(
  compare_peaks(1L, list(list()), list()),
  list()
)
# 2. Identical retention time vectors
p_pre_same <- list(
  list_chromato_peaks = list(
    list(rtime = c(0, 0.5, 1), intensity = c(1, 2, 3))
  )
)
ms_same <- list(
  list(
    list(rtime = c(0, 0.5, 1), intensity = c(2, 4, 6)),
    list(rtime = c(0, 0.5, 1), intensity = c(6, 4, 2))
  )
)
cp_same <- compare_peaks(1L, ms_same, p_pre_same)
expect_equal(cp_same[[1L]], 1.0, tolerance = 1e-12)
expect_equal(cp_same[[2L]], -1.0, tolerance = 1e-12)

# 3. Different retention time vectors aligned via linear interpolation
p_pre_diff <- list(
  list_chromato_peaks = list(
    list(rtime = c(0.0, 0.25, 0.5, 0.75, 1.0), intensity = c(0, 0.5, 1, 0.5, 0))
  )
)
ms_diff <- list(
  list(
    list(rtime = c(0.01, 0.50, 0.99), intensity = c(0.02, 1.0, 0.02)),
    # Silent at the apex -> anticorrelated
    list(rtime = c(0, 0.25, 0.5, 0.75, 1), intensity = c(1, 0.4, 0, 0.5, 0.9)),
    # Zero variance -> returns 0 cleanly without stats::cor warning
    list(rtime = c(0.0, 0.25, 0.5, 0.75, 1.0), intensity = c(1, 1, 1, 1, 1)),
    # <= 1 point -> returns 0
    list(rtime = 0.5, intensity = 1.0)
  )
)
expect_silent(cp_diff <- compare_peaks(1L, ms_diff, p_pre_diff))
expect_equal(cp_diff[[1L]], 1.0, tolerance = 1e-12)
expect_true(cp_diff[[2L]] < -0.9)
expect_identical(cp_diff[[3L]], 0)
expect_identical(cp_diff[[4L]], 0)

# extract_ms_progress with plain numeric vector (is.null(dim(mz_mat)))
ext_vec_mz <- extract_ms_progress(
  xs = 2L,
  ms_data = ms_synth,
  rts = rts_list,
  mzs = list(
    list(c(100, 102)),
    list(c(100, 102))
  )
)
expect_equal(
  ext_vec_mz[[1L]][[1L]]$intensity,
  c(0, 0.2, 0.6, 1),
  tolerance = 1e-12
)

# Flat CAD chromatogram yields 0 peaks and routes features to without_peaks
t_flat <- seq(0, 10, by = 0.1)
df_xy_flat <- data.frame(rtime = t_flat, intensity = rep(0, length(t_flat)))
df_long_flat <- data.table::data.table(
  id = "1",
  rtime = t_flat,
  intensity = rep(0, length(t_flat)),
  rt_1 = t_flat,
  rt_2 = t_flat
)
pk_flat <- peaks_progress(df_xy_flat)
expect_true(nrow(pk_flat) == 0L)
pp_flat <- preprocess_peaks(
  detector = "cad",
  df_features = feat_ov,
  df_long = df_long_flat,
  df_xy = df_xy_flat,
  shift = 0,
  min_area = 0.01
)
expect_identical(length(pp_flat$list_df_features_with_peaks_long), 0L)
expect_identical(nrow(pp_flat$df_features_without_peaks), 1L)

# Shifted feature-to-peak overlap join: narrow peak in [4.6, 5.4] with
# shift = 2.0 shifts the MS overlap window to [6.6, 7.4], matching [6.8, 7.2]
# and excluding unshifted [4.8, 5.2]
y_narrow <- ifelse(
  abs(t_seq - 5) <= 0.45,
  100 * exp(-((t_seq - 5)^2) / 0.05),
  0
)
df_xy_narrow <- data.frame(rtime = t_seq, intensity = y_narrow)
df_long_narrow <- data.table::data.table(
  id = "1",
  rtime = t_seq,
  intensity = y_narrow,
  rt_1 = t_seq,
  rt_2 = t_seq
)
feat_shifted_match <- data.table::copy(feat_no_ov)
feat_shifted_match[, `:=`(feature_id = 10, rt = 7.0, rt_1 = 6.8, rt_2 = 7.2)]
feat_unshifted_only <- data.table::copy(feat_no_ov)
feat_unshifted_only[, `:=`(feature_id = 11, rt = 5.0, rt_1 = 4.8, rt_2 = 5.2)]
feat_shift_pair <- data.table::rbindlist(list(
  feat_shifted_match,
  feat_unshifted_only
))
data.table::setkey(feat_shift_pair, rt_1, rt_2)
pp_shift <- preprocess_peaks(
  detector = "cad",
  df_features = feat_shift_pair,
  df_long = df_long_narrow,
  df_xy = df_xy_narrow,
  shift = 2.0,
  min_area = 0.01,
  fit = "gaussian"
)
expect_identical(length(pp_shift$list_df_features_with_peaks_long), 1L)
ov_row <- pp_shift$list_df_features_with_peaks_long[[1L]]
expect_identical(ov_row$feature_id, 10)
expect_identical(pp_shift$df_features_without_peaks$feature_id, 11)
expect_true(ov_row$rt_apex[1L] >= 4.5 && ov_row$rt_apex[1L] <= 5.5)
expect_equal(
  pp_shift$list_rtr[[1L]],
  cbind(
    rtmin = (ov_row$rt_min[1L] + 2.0) * 60,
    rtmax = (ov_row$rt_max[1L] + 2.0) * 60
  ),
  tolerance = 1e-12
)

# Prefix-sum extract_ms_progress() edge cases: 0-hit, 1-hit, 3-hit, exact
# boundary m/z, NA intensity, and empty scan
ms_edge <- list(
  rt = c(10, 20, 30, 40),
  mz = list(
    numeric(0L),
    c(100.0, 150.0, 199.9, 200.0, 200.1),
    c(100.0, 200.0),
    c(100.0, 200.0, 200.05)
  ),
  intensity = list(
    numeric(0L),
    c(10, NA_real_, 50, 100, 150),
    c(20, 200),
    c(40, 300, 300)
  )
)
ext_edge <- extract_ms_progress(
  xs = 1L,
  ms_data = ms_edge,
  rts = list(cbind(rtmin = 10, rtmax = 40)),
  mzs = list(list(
    cbind(mzmin = 50.0, mzmax = 60.0),
    cbind(mzmin = 149.9, mzmax = 150.1),
    cbind(mzmin = 199.9, mzmax = 200.1)
  ))
)
# Feature 1 (0 hits everywhere -> zero variance -> empty)
expect_identical(nrow(ext_edge[[1L]][[1L]]), 0L)
# Feature 2 (NA intensity treated as 0 -> zero variance -> empty)
expect_identical(nrow(ext_edge[[1L]][[2L]]), 0L)
# Feature 3 (inclusive boundary sums: 0, 300, 200, 600)
expect_equal(ext_edge[[1L]][[3L]]$intensity, c(0, 1 / 2, 1 / 3, 1))

# An ion silent through most of the peak does not co-elute with it, and two
# scans cannot show that it does.
local({
  score <- function(rt, intensity) {
    xics <- extract_ms_progress(
      xs = 1L,
      ms_data = list(
        rt = rt,
        mz = rep(list(100), length(rt)),
        intensity = as.list(intensity)
      ),
      rts = list(cbind(rtmin = 0, rtmax = 10)),
      mzs = list(list(cbind(mzmin = 99, mzmax = 101)))
    )
    detector <- list(rtime = 0:10 / 10, intensity = dnorm(0:10, 5, 2))
    compare_peaks(1L, xics, list(list_chromato_peaks = list(detector)))[[1L]]
  }
  expect_true(score(0:10, c(0, 5, 0, 0, 0, 0, 0, 0, 9, 0, 0)) < 0)
  expect_identical(score(c(1, 5), c(1, 9)), 0)
  # Scans keep their position in the window when it is only partly covered.
  expect_equal(score(3:7, dnorm(3:7, 5, 2)), 1, tolerance = 0.01)
  expect_true(score(5:9, dnorm(5:9, 7, 1)) < 0.5)
})

# safe_cor() edge cases: fewer than 3 finite pairs and numeric overflow -> NaN
safe_cor <- utils::getFromNamespace("safe_cor", "cascade")
expect_identical(safe_cor(1, 2), 0)
expect_identical(safe_cor(c(1, NA_real_), c(2, 3)), 0)
expect_identical(safe_cor(c(1e308, -1e308, 0), c(1e308, -1e308, 1)), 0)
expect_identical(safe_cor(c(1, 2), c(1, 2)), 0)

pp_1pt <- prepare_peaks(data.frame(rtime = 3.5, intensity = 10))
expect_equal(pp_1pt$rtime, 3.5, tolerance = 1e-12)
nc_empty <- normalize_chromato(
  data.frame(rt_min = 50, rt_max = 60),
  data.frame(rtime = c(1, 2, 3), intensity = c(10, 20, 10))
)
expect_identical(nrow(nc_empty), 0L)
expect_identical(
  compare_peaks(
    1L,
    list_ms_peaks = list(list()),
    peaks_prelist = list(list_chromato_peaks = list(NULL))
  ),
  list()
)

# extract_ms_progress() filters NA rtime scans and handles partial/all-NA m/z
ms_na_list <- list(
  rt = c(NA_real_, 60, 62, 64),
  mz = list(
    c(100),
    c(NA_real_, 150.0, 200.0),
    c(NA_real_, NA_real_),
    c(150.0, 200.0)
  ),
  intensity = list(c(10), c(5, 40, 20), c(1, 2), c(80, 10))
)
ext_na <- extract_ms_progress(
  1L,
  ms_data = ms_na_list,
  rts = list(matrix(c(55, 65), nrow = 1L)),
  mzs = list(list(matrix(c(149.9, 150.1), nrow = 1L))),
  intensity_threshold = 0
)
expect_equal(ext_na[[1L]][[1L]]$rtime, c(0.5, 0.7, 0.9), tolerance = 1e-12)
expect_equal(ext_na[[1L]][[1L]]$intensity, c(0.5, 0, 1), tolerance = 1e-12)

# preprocess_peaks() handles unsorted df_xy and empty slice guard
pp_df_xy_unsorted <- df_xy_synth[rev(seq_len(nrow(df_xy_synth))), ]
pp_unsorted <- preprocess_peaks(
  detector = "cad",
  df_features = feat_ov,
  df_long = df_long_synth,
  df_xy = pp_df_xy_unsorted,
  shift = 0,
  min_area = 0.01,
  fit = "gaussian"
)
expect_identical(
  pp_unsorted$list_chromato_peaks,
  pp_ov$list_chromato_peaks
)
expect_identical(
  pp_unsorted$list_df_features_with_peaks_long,
  pp_ov$list_df_features_with_peaks_long
)

local({
  orig <- utils::getFromNamespace("peaks_progress", "cascade")
  ns <- asNamespace("cascade")
  unlockBinding("peaks_progress", ns)
  on.exit(
    {
      assign("peaks_progress", orig, envir = ns)
      lockBinding("peaks_progress", ns)
    },
    add = TRUE
  )
  assign(
    "peaks_progress",
    function(...) {
      data.table::data.table(
        peak_id = 1L,
        peak_max = 1.0,
        rt_apex = 99.5,
        rt_min = 99.0,
        rt_max = 100.0
      )
    },
    envir = ns
  )
  pp_gap_long_out <- data.table::data.table(
    id = c("s1", "s1"),
    rt_1 = c(99.0, 100.0),
    rt_2 = c(99.0, 100.0),
    intensity = c(1.0, 1.0)
  )
  pp_gap_feat_out <- data.table::data.table(
    id = "s1",
    feature_id = 1L,
    mz = 200.0,
    rt = 99.5,
    intensity = 100,
    rt_1 = 99.0,
    rt_2 = 100.0
  )
  data.table::setkey(pp_gap_feat_out, rt_1, rt_2)
  res_empty <- preprocess_peaks(
    detector = "cad",
    df_features = pp_gap_feat_out,
    df_long = pp_gap_long_out,
    df_xy = df_xy_synth,
    shift = 0,
    min_area = 0
  )
  expect_identical(length(res_empty$list_chromato_peaks[[1L]]$rtime), 0L)
})

# `sd_max` is in seconds: a 6 s wide peak sampled at 20 Hz is kept.
rt_20hz <- seq(0, 4, by = 1 / 1200)
pk_20hz <- peaks_progress(
  data.frame(rtime = rt_20hz, intensity = stats::dnorm(rt_20hz, 2, 0.1))
)
expect_equal(pk_20hz$rt_apex, 2, tolerance = 1e-3)

# Scientific validation: validators, MS1 index, fused XIC affine invariance,
# shift equivariance, and edge cases
local({
  validate_peak_params <- utils::getFromNamespace(
    "validate_peak_params",
    "cascade"
  )
  validate_xy_trace <- utils::getFromNamespace("validate_xy_trace", "cascade")
  prepare_ms1_index <- utils::getFromNamespace("prepare_ms1_index", "cascade")
  fused_fn <- utils::getFromNamespace(
    "extract_and_correlate_xics",
    "cascade"
  )

  expect_true(validate_peak_params(sd_max = NULL))
  expect_error(validate_peak_params(sd_max = 0), pattern = "sd_max")
  expect_error(validate_peak_params(min_area = 1.5), pattern = "min_area")
  expect_error(
    validate_xy_trace(list(rtime = c(1, 2), intensity = "a")),
    pattern = "numeric"
  )
  expect_error(
    validate_xy_trace(list(rtime = c(1, 2), intensity = c(1))),
    pattern = "same length"
  )
  expect_error(validate_xy_trace(list(x = 1)), pattern = "rtime")

  # Duplicate rtime / < 2 points guard in peaks_progress()
  pk_dup_rt <- peaks_progress(data.frame(
    rtime = c(1, 1, 1),
    intensity = c(0, 1, 0)
  ))
  expect_identical(nrow(pk_dup_rt), 0L)
  pk_one_pt <- peaks_progress(data.frame(rtime = 1, intensity = 1))
  expect_identical(nrow(pk_one_pt), 0L)

  # prepare_ms1_index validation & cleaning
  expect_error(prepare_ms1_index(list(rt = 1)), pattern = "Unsupported")
  expect_error(
    prepare_ms1_index(list(rt = c(1, 2), mz = list(1), intensity = list(1, 2))),
    pattern = "equal length"
  )
  idx_clean <- prepare_ms1_index(list(
    rt = c(120, NA_real_, 60, 90, 150),
    mz = list(c(200, 100), c(150), numeric(0L), c(NA_real_, NaN), c(300, 200)),
    intensity = list(c(5, NA_real_), c(1), numeric(0L), c(2, 3), c(Inf, 4))
  ))
  expect_identical(idx_clean$rt, c(60, 90, 120, 150))
  expect_identical(idx_clean$mz[[3L]], c(100, 200))
  expect_identical(idx_clean$cs[[3L]], c(0, 0, 5))
  expect_identical(idx_clean$cs[[1L]], 0)
  expect_identical(idx_clean$cs[[2L]], 0)

  # Positive affine invariance and retention-time shift equivariance
  rt_s <- seq(60, 120, length.out = 21L)
  det_t <- seq(0, 1, length.out = 25L)
  det_y <- exp(-0.5 * ((det_t - 0.5) / 0.15)^2)
  int_sig <- exp(-0.5 * (((rt_s - 60) / 60 - 0.48) / 0.18)^2)

  make_ms <- function(shift_s, a = 1, b = 0) {
    list(
      rt = rt_s + shift_s,
      mz = replicate(length(rt_s), c(200, 300), simplify = FALSE),
      intensity = lapply(int_sig, function(v) c(a * v + b, a * (1 - v) + b))
    )
  }

  r_base <- fused_fn(
    xs = 1L,
    ms_data = make_ms(0, a = 1, b = 0),
    rts = list(cbind(rtmin = 60, rtmax = 120)),
    mzs = list(cbind(mzmin = c(199, 299), mzmax = c(201, 301))),
    chromato_peaks = list(list(rtime = det_t, intensity = det_y)),
    intensity_threshold = 0
  )[[1L]]
  r_affine <- fused_fn(
    xs = 1L,
    ms_data = make_ms(0, a = 7.5, b = 120.0),
    rts = list(cbind(rtmin = 60, rtmax = 120)),
    mzs = list(cbind(mzmin = c(199, 299), mzmax = c(201, 301))),
    chromato_peaks = list(list(rtime = det_t, intensity = 4.2 * det_y + 99)),
    intensity_threshold = 0
  )[[1L]]
  r_shift <- fused_fn(
    xs = 1L,
    ms_data = make_ms(30, a = 1, b = 0),
    rts = list(cbind(rtmin = 90, rtmax = 150)),
    mzs = list(cbind(mzmin = c(199, 299), mzmax = c(201, 301))),
    chromato_peaks = list(list(rtime = det_t, intensity = det_y)),
    intensity_threshold = 0
  )[[1L]]

  expect_equal(r_affine, r_base, tolerance = 1e-12)
  expect_equal(r_shift, r_base, tolerance = 1e-12)
  expect_true(r_base[1L] > 0.9 && r_base[2L] < -0.9)

  # Fused XIC edge cases
  expect_identical(
    fused_fn(integer(0L), make_ms(0), list(), list(), list()),
    list()
  )
  expect_identical(
    fused_fn(
      1L,
      make_ms(0),
      list(cbind(rtmin = 60, rtmax = 120)),
      list(cbind(mzmin = numeric(0L), mzmax = numeric(0L))),
      list(list(rtime = det_t, intensity = det_y))
    )[[1L]],
    numeric(0L)
  )
  # Flat detector / < 3 scans / < 3 unique rt / flat XIC / NA detector interp
  expect_identical(
    fused_fn(
      1L,
      make_ms(0),
      list(cbind(rtmin = 60, rtmax = 120)),
      list(cbind(mzmin = 199, mzmax = 201)),
      list(list(rtime = c(0, 1), intensity = c(0, 1)))
    )[[1L]],
    0
  )
  expect_identical(
    fused_fn(
      1L,
      make_ms(0),
      list(cbind(rtmin = 100, rtmax = 100)),
      list(cbind(mzmin = 199, mzmax = 201)),
      list(list(rtime = det_t, intensity = det_y))
    )[[1L]],
    0
  )
  expect_identical(
    fused_fn(
      1L,
      make_ms(0),
      list(cbind(rtmin = 60, rtmax = 62)),
      list(cbind(mzmin = 199, mzmax = 201)),
      list(list(rtime = det_t, intensity = det_y))
    )[[1L]],
    0
  )
  expect_identical(
    fused_fn(
      1L,
      list(
        rt = c(60, 60, 60),
        mz = list(200, 200, 200),
        intensity = list(1, 2, 3)
      ),
      list(cbind(rtmin = 50, rtmax = 70)),
      list(cbind(mzmin = 199, mzmax = 201)),
      list(list(rtime = det_t, intensity = det_y))
    )[[1L]],
    0
  )
  expect_identical(
    fused_fn(
      1L,
      make_ms(0),
      list(cbind(rtmin = 60, rtmax = 120)),
      list(cbind(mzmin = 900, mzmax = 901)),
      list(list(rtime = det_t, intensity = det_y))
    )[[1L]],
    0
  )
  expect_identical(
    fused_fn(
      1L,
      make_ms(0),
      list(cbind(rtmin = 60, rtmax = 120)),
      list(cbind(mzmin = 199, mzmax = 201)),
      list(list(rtime = det_t, intensity = rep(5, length(det_t))))
    )[[1L]],
    0
  )
  det_na <- rep(NA_real_, length(det_t))
  expect_identical(
    fused_fn(
      1L,
      make_ms(0),
      list(cbind(rtmin = 60, rtmax = 120)),
      list(cbind(mzmin = 199, mzmax = 201)),
      list(list(rtime = det_t, intensity = det_na))
    )[[1L]],
    0
  )
  det_partial_na <- det_y
  det_partial_na[1L] <- NA_real_
  r_pna <- fused_fn(
    1L,
    make_ms(0),
    list(cbind(rtmin = 60, rtmax = 120)),
    list(cbind(mzmin = 199, mzmax = 201)),
    list(list(rtime = det_t, intensity = det_partial_na))
  )[[1L]]
  expect_true(is.finite(r_pna) && r_pna > 0.8)

  # Empty MS1 scan inside detector peak RT window is skipped cleanly
  ms_with_empty <- list(
    rt = c(60, 75, 90, 105, 120),
    mz = list(200, numeric(0L), 200, 200, 200),
    intensity = list(10, numeric(0L), 100, 40, 10)
  )
  r_empty_scan <- fused_fn(
    1L,
    ms_with_empty,
    list(cbind(rtmin = 60, rtmax = 120)),
    list(cbind(mzmin = 199, mzmax = 201)),
    list(list(
      rtime = c(0, 0.25, 0.5, 0.75, 1),
      intensity = c(10, 0, 100, 40, 10)
    ))
  )[[1L]]
  expect_true(is.finite(r_empty_scan) && r_empty_scan > 0.9)
})

# as_numeric_clean() on all-NA/blank character input
expect_identical(
  utils::getFromNamespace("as_numeric_clean", "cascade")(c(NA_character_, "")),
  c(NA_real_, NA_real_)
)
