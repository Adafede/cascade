library(tinytest)
library(cascade)

runmean_center <- utils::getFromNamespace("runmean_center", "cascade")
deriv_fn <- utils::getFromNamespace("deriv", "cascade")
middle_pts <- utils::getFromNamespace("middle_pts", "cascade")
second_der <- utils::getFromNamespace("second_der", "cascade")
filter_fft <- utils::getFromNamespace("filter_fft", "cascade")
signal_sharpening <- utils::getFromNamespace("signal_sharpening", "cascade")
improve_signal <- utils::getFromNamespace("improve_signal", "cascade")
improve_signals_progress <- utils::getFromNamespace(
  "improve_signals_progress",
  "cascade"
)
baseline_chromatogram <- utils::getFromNamespace(
  "baseline_chromatogram",
  "cascade"
)
normalize_chromatograms_list <- utils::getFromNamespace(
  "normalize_chromatograms_list",
  "cascade"
)
change_intensity_name <- utils::getFromNamespace(
  "change_intensity_name",
  "cascade"
)
extract_chromatogram <- utils::getFromNamespace(
  "extract_chromatogram",
  "cascade"
)
preprocess_chromatograms <- utils::getFromNamespace(
  "preprocess_chromatograms",
  "cascade"
)

expect_identical(runmean_center(numeric(0L), 3L), numeric(0L))
expect_identical(runmean_center(c(1, 2, 3), 1L), c(1, 2, 3))
expect_identical(runmean_center(c(1, 2, 3), 0L), c(1, 2, 3))
expect_identical(runmean_center(c(1, 2, 3), -2L), c(1, 2, 3))

# k == 2 branch: y[1] = x[1], y[i] = (x[i-1] + x[i]) / 2
expect_identical(
  runmean_center(c(10, 20, 40, 80), 2L),
  c(10, 15, 30, 60)
)

# Odd k (k = 3): k1 = 1, k2 = 1
expect_identical(
  runmean_center(c(3, 6, 9, 12, 15), 3L),
  c(4.5, 6, 9, 12, 13.5)
)

# Even k > 2 (k = 4): k2 = 2, k1 = 1
expect_identical(
  runmean_center(c(2, 4, 6, 8, 10), 4L),
  c(4, 5, 7, 8, 9)
)

# k > n clamps k to n
expect_identical(
  runmean_center(c(2, 4, 6), 10L),
  runmean_center(c(2, 4, 6), 3L)
)
expect_identical(runmean_center(c(2, 4, 6), 10L), c(3, 4, 5))

# Property: affine linearity of centered running mean
local({
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) {
    get(".Random.seed", envir = .GlobalEnv)
  } else {
    NULL
  }
  on.exit(
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    },
    add = TRUE
  )
  set.seed(42L)
  x_rand <- rnorm(30L)
  expect_equal(
    runmean_center(3.5 * x_rand - 7, 5L),
    3.5 * runmean_center(x_rand, 5L) - 7,
    tolerance = 1e-12
  )
})

expect_identical(deriv_fn(c(1, 3, 4), c(2, 8, 6)), c(3, -2))
expect_identical(middle_pts(c(1, 5, 6)), c(3, 5.5))
# Second derivative of y = 3 * x^2 on uniform grid is identically 6
x_grid <- as.numeric(1:6)
expect_equal(
  second_der(x_grid, 3 * x_grid^2),
  rep(6, 4L),
  tolerance = 1e-12
)
# Non-uniform grid check for second_der
expect_equal(
  second_der(c(0, 1, 3), c(0, 1, 9)),
  (4 - 1) / (2 - 0.5),
  tolerance = 1e-12
)

x_fft <- c(2, NA, 4, 6, 8, 10, 8, 6, 4, 2)
x_zero_na <- c(2, 0, 4, 6, 8, 10, 8, 6, 4, 2)
expect_identical(
  filter_fft(x_fft, components = 0.2),
  filter_fft(x_zero_na, components = 0.2)
)
# Independent reference calculation (reflection-padded 4th-order Butterworth)
x_pad <- c(x_zero_na, rev(x_zero_na))
n_pad <- length(x_pad)
cutoff_fft <- max(2, n_pad * 0.3)
freq_idx <- pmin(seq_len(n_pad) - 1L, n_pad - seq_len(n_pad) + 1L)
bw_w <- 1 / (1 + (freq_idx / cutoff_fft)^8)
ref_fft <- (Re(stats::fft(stats::fft(x_pad) * bw_w, inverse = TRUE)) / n_pad)[
  seq_along(x_zero_na)
]
expect_equal(
  filter_fft(x_zero_na, components = 0.3),
  ref_fft,
  tolerance = 1e-12
)

runmean_symmetric <- utils::getFromNamespace("runmean_symmetric", "cascade")
estimate_rt_shift <- utils::getFromNamespace("estimate_rt_shift", "cascade")
expect_identical(runmean_symmetric(numeric(0L), 4L), numeric(0L))
expect_identical(runmean_symmetric(c(1, 2, 3), 1L), c(1, 2, 3))
expect_identical(
  runmean_symmetric(c(3, 6, 9, 12, 15), 3L),
  runmean_center(c(3, 6, 9, 12, 15), 3L)
)
expect_identical(signal_sharpening(1:4, 1:4), numeric(0L))

t_sharp <- seq(0, 10, length.out = 101L)
y_const <- rep(5, length(t_sharp))
# On constant signal, all derivatives are 0, so output == 5 + Baseline_adjust
expect_equal(
  signal_sharpening(t_sharp, y_const, Baseline_adjust = 2.5),
  rep(7.5, length(t_sharp) - 4L),
  tolerance = 1e-12
)
# With sigma = 0, sharpening equals first-pass symmetric smoothed signal on
# interior indices 3:(n - 2)
y_gauss <- exp(-((t_sharp - 5)^2) / 0.5)
s0 <- signal_sharpening(t_sharp, y_gauss, sigma = 0, Smoothing_width = 4L)
s_pos <- signal_sharpening(
  t_sharp,
  y_gauss,
  sigma = 0.05,
  k2 = 10,
  k4 = 100,
  Smoothing_width = 4L
)
expect_identical(length(s0), length(t_sharp) - 4L)
expect_equal(
  s0,
  runmean_symmetric(y_gauss, k = 4L)[3:(length(t_sharp) - 2L)],
  tolerance = 1e-12
)
expect_true(max(s_pos) > max(s0))
# Positive 4th-deriv term at Gaussian apex boosts height over 2nd-deriv only
s_no_d4 <- signal_sharpening(
  t_sharp,
  y_gauss,
  sigma = 0.05,
  k2 = 10,
  k4 = Inf,
  Smoothing_width = 4L
)
expect_true(s_pos[49L] > s_no_d4[49L])
# Symmetry preservation: symmetric Gaussian centered at midpoint index 51 (in
# 1..101 -> index 49 in 3..99) remains strictly symmetric
expect_equal(s_pos[49L - (1:20)], s_pos[49L + (1:20)], tolerance = 1e-12)

t_shift_grid <- seq(0, 5, by = 0.01)
y_shift_ref <- exp(-((t_shift_grid - 2.5)^2) / 0.02)
df_shift_ref <- data.frame(rtime = t_shift_grid, intensity = y_shift_ref)
df_shift_tgt <- data.frame(
  rtime = t_shift_grid - 0.06,
  intensity = y_shift_ref * 0.5
)
expect_equal(
  estimate_rt_shift(
    df_shift_ref,
    df_shift_tgt,
    max_shift = 0.2,
    grid_step = 0.01
  ),
  0.06,
  tolerance = 1e-12
)
df_shift_late <- data.frame(
  rtime = t_shift_grid + 0.06,
  intensity = y_shift_ref
)
expect_equal(
  estimate_rt_shift(
    df_shift_ref,
    df_shift_late,
    max_shift = 0.2,
    grid_step = 0.01
  ),
  -0.06,
  tolerance = 1e-12
)
expect_identical(
  estimate_rt_shift(
    data.frame(rtime = c(1, 2), intensity = c(5, 5)),
    data.frame(rtime = c(1, 2), intensity = c(5, 5))
  ),
  0
)
expect_identical(
  estimate_rt_shift(
    data.frame(rtime = c(1, 2), intensity = c(1, 2)),
    data.frame(rtime = c(5, 6), intensity = c(1, 2))
  ),
  0
)

df_pos <- data.frame(
  rtime = seq(0, 2, length.out = 50L),
  intensity = seq(1, 10, length.out = 50L)
)
df_neg <- data.frame(
  rtime = seq(0, 2, length.out = 50L),
  intensity = seq(-5, 4, length.out = 50L)
)
df_zero <- data.frame(
  rtime = seq(0, 2, length.out = 50L),
  intensity = seq(0, 9, length.out = 50L)
)
imp_pos <- improve_signal(
  df_pos,
  fourier_components = 0.1,
  frequency = 1,
  resample = 1,
  time_min = 0,
  time_max = 1.5,
  intensity_floor = 0.5
)
imp_pos_floor2 <- improve_signal(
  df_pos,
  fourier_components = 0.1,
  frequency = 1,
  resample = 1,
  time_min = 0,
  time_max = 1.5,
  intensity_floor = 5.0
)
imp_zero <- improve_signal(
  df_zero,
  fourier_components = 0.1,
  frequency = 1,
  resample = 1,
  time_min = 0,
  time_max = 1.5,
  intensity_floor = 1.0
)
imp_neg <- improve_signal(
  df_neg,
  fourier_components = 0.1,
  frequency = 1,
  resample = 1,
  time_min = 0,
  time_max = 1.5,
  intensity_floor = 6.0
)
# Expected time grid: interior points seq(0, 1.5, by = 1/60)[3:89]
expected_time <- seq(0, 1.5, by = 1 / 60)[3:89]
expect_equal(imp_pos$rtime, expected_time, tolerance = 1e-12)
expect_equal(imp_neg$rtime, expected_time, tolerance = 1e-12)
# When min_intensity > 0, shift_amount is 0 regardless of intensity_floor
expect_equal(imp_pos$intensity, imp_pos_floor2$intensity, tolerance = 1e-12)
# When min_intensity == 0, shift_amount = 0 + 1.0 = 1.0, matching df_pos
expect_equal(imp_zero$intensity, imp_pos$intensity, tolerance = 1e-12)
# When min_intensity is -5, shift_amount is 11.0, matching df_pos shifted by 5
expect_equal(imp_neg$intensity, imp_pos$intensity + 5.0, tolerance = 1e-12)

prog_res <- improve_signals_progress(
  list(a = df_pos, b = df_neg),
  fourier_components = 0.1,
  frequency = 1,
  resample = 1,
  time_min = 0,
  time_max = 1.5
)
expect_identical(names(prog_res), c("a", "b"))
expect_equal(prog_res$a, imp_pos, tolerance = 1e-12)

df_bl <- data.frame(
  rtime = seq(1, 20, by = 1),
  intensity = c(
    10,
    NA,
    10,
    12,
    30,
    80,
    30,
    12,
    10,
    10,
    10,
    10,
    15,
    40,
    15,
    10,
    10,
    10,
    10,
    10
  )
)
bl_out <- baseline_chromatogram(df_bl, method = "als")
expect_identical(bl_out$rtime, df_bl$rtime)
expect_identical(nrow(bl_out), nrow(df_bl))
expect_true(all(is.finite(bl_out$intensity)))

raw_chrom <- data.frame(rtime = c(2, 4, 8), intensity = c(10, 50, 25))
n_int_only <- normalize_chromatograms_list(
  raw_chrom,
  shift = 2,
  normalize_intensity = TRUE,
  normalize_time = FALSE
)
expect_equal(
  n_int_only,
  data.frame(rtime = c(4, 6, 10), intensity = c(0.2, 1.0, 0.5)),
  tolerance = 1e-12
)

n_time_only <- normalize_chromatograms_list(
  raw_chrom,
  shift = 2,
  normalize_intensity = FALSE,
  normalize_time = TRUE
)
expect_equal(
  n_time_only,
  data.frame(
    rtime = c(0.4, 0.6, 1.0),
    intensity = c(10, 50, 25),
    time_2 = c(10, 10, 10)
  ),
  tolerance = 1e-12
)

n_neither <- normalize_chromatograms_list(
  raw_chrom,
  shift = -1,
  normalize_intensity = FALSE,
  normalize_time = FALSE
)
expect_equal(
  n_neither,
  data.frame(rtime = c(1, 3, 7), intensity = c(10, 50, 25)),
  tolerance = 1e-12
)

custom_df <- data.frame(ret_t = c(1.5, 2.5), sig = c(100, 200))
expect_identical(
  change_intensity_name(custom_df, name_rt = "ret_t", name_intensity = "sig"),
  data.frame(rtime = c(1.5, 2.5), intensity = c(100, 200))
)

hdrs <- c("bpi" = "BPI_H", "cad" = "CAD_H", "pda" = "PDA_H")
chrom_bundle <- list(
  bpi = data.frame(rtime = c(1, 2), intensity = c(10, 20)),
  cad = data.frame(rtime = c(1, 2), intensity = c(30, 40)),
  pda = data.frame(rtime = c(1, 2), intensity = c(50, 60))
)
expect_identical(
  extract_chromatogram(chrom_bundle, "cad", hdrs),
  data.frame(rtime = c(1, 2), intensity = c(30, 40))
)
expect_error(
  extract_chromatogram(chrom_bundle, "uv", hdrs),
  pattern = "should be one of"
)

# 2-detector bundle missing pda: CAD still resolves by name, PDA errors clearly
two_det <- chrom_bundle[c("bpi", "cad")]
expect_identical(
  extract_chromatogram(two_det, "cad", hdrs),
  data.frame(rtime = c(1, 2), intensity = c(30, 40))
)
expect_error(
  extract_chromatogram(two_det, "pda", hdrs),
  pattern = "not found"
)

# Interior NAs in runmean_center must not poison adjacent values
rm_na <- runmean_center(c(10, NA_real_, 30, 40, 50), k = 3L)
expect_false(anyNA(rm_na))
expect_equal(rm_na[2L], 20, tolerance = 1e-12)
rm_all_na <- runmean_center(c(NA_real_, NA_real_, NA_real_), k = 3L)
expect_true(all(is.na(rm_all_na)))

# improve_signal with solvent delay (min(rtime) > time_min) and short grid
delay_df <- data.frame(
  rtime = seq(1.5, 4.0, length.out = 200L),
  intensity = 10 +
    100 *
      exp(
        -((seq(1.5, 4.0, length.out = 200L) - 2.5)^2) /
          0.05
      )
)
imp_delay <- improve_signal(
  delay_df,
  frequency = 1,
  resample = 1,
  time_min = 0.5,
  time_max = 4.0,
  fourier_components = 0.1
)
expect_true(nrow(imp_delay) > 0L)
expect_true(all(is.finite(imp_delay$intensity)))
expect_true(max(imp_delay$intensity) > 0)
expect_true(all(imp_delay$rtime >= 1.5))

imp_short <- improve_signal(
  data.frame(rtime = c(0.1, 0.12), intensity = c(10, 20)),
  frequency = 1,
  resample = 1,
  time_min = 0.0,
  time_max = 0.15
)
expect_identical(nrow(imp_short), 0L)

raw_list <- list(
  data.frame(
    rtime = seq(0, 2, length.out = 40L),
    intensity = 5 + 20 * exp(-((seq(0, 2, length.out = 40L) - 1)^2) / 0.05)
  )
)
prep_no_imp <- preprocess_chromatograms(
  detector = "cad",
  list = raw_list,
  name = "sample_A",
  shift = 0.5,
  time_min = 0.2,
  time_max = 1.8,
  baseline_method = "als",
  improve_signal = FALSE
)
expect_identical(
  names(prep_no_imp),
  c(
    "chromatograms_original",
    "chromatograms_original_long",
    "chromatograms_improved",
    "chromatograms_improved_long",
    "chromatograms_baselined",
    "chromatograms_baselined_long"
  )
)
expect_identical(names(prep_no_imp$chromatograms_original), "sample_A")
expect_true(all(
  prep_no_imp$chromatograms_improved$sample_A$rtime >= 0.7 &
    prep_no_imp$chromatograms_improved$sample_A$rtime <= 2.3
))
expect_identical(
  prep_no_imp$chromatograms_original$sample_A$rtime,
  prep_no_imp$chromatograms_original_long$rtime
)
expect_identical(
  prep_no_imp$chromatograms_improved$sample_A$rtime,
  prep_no_imp$chromatograms_improved_long$rtime
)
expect_identical(
  prep_no_imp$chromatograms_baselined$sample_A$rtime,
  prep_no_imp$chromatograms_baselined_long$rtime
)
in_window <- raw_list[[1L]]$rtime >= 0.2 & raw_list[[1L]]$rtime <= 1.8
expect_equal(
  prep_no_imp$chromatograms_original_long$rtime,
  raw_list[[1L]]$rtime[in_window] + 0.5,
  tolerance = 1e-12
)
expect_equal(min(prep_no_imp$chromatograms_original_long$intensity), 0)
expect_equal(min(prep_no_imp$chromatograms_baselined_long$intensity), 0)
expect_identical(
  prep_no_imp$chromatograms_improved_long$rt_1,
  prep_no_imp$chromatograms_improved_long$rtime
)
expect_identical(
  prep_no_imp$chromatograms_improved_long$rt_2,
  prep_no_imp$chromatograms_improved_long$rtime
)

prep_with_imp <- preprocess_chromatograms(
  detector = "cad",
  list = raw_list,
  name = "sample_A",
  shift = 0.5,
  time_min = 0.2,
  time_max = 1.8,
  fourier_components = 0.2,
  baseline_method = "als",
  improve_signal = TRUE
)
expect_identical(names(prep_with_imp$chromatograms_improved), "sample_A")
expect_true(nrow(prep_with_imp$chromatograms_improved$sample_A) > 0L)

# filter_fft short input (n <= 2L) and high cutoff (components >= 0.5) return x
expect_identical(filter_fft(c(1, 2), components = 0.01), c(1, 2))
expect_identical(filter_fft(c(1, 2, 3, 4), components = 0.5), c(1, 2, 3, 4))

# sigma and sharpening parameter validation edge cases
for (bad_sigma in list(-0.1, NA_real_, Inf, "bad")) {
  expect_error(
    signal_sharpening(1:10, seq_len(10), sigma = bad_sigma),
    pattern = "sigma"
  )
  expect_error(
    improve_signal(df_pos, sigma = bad_sigma),
    pattern = "sigma"
  )
}
for (bad_k in list(0, -10, NA_real_)) {
  expect_error(
    signal_sharpening(1:10, seq_len(10), k2 = bad_k),
    pattern = "k2"
  )
  expect_error(
    signal_sharpening(1:10, seq_len(10), k4 = bad_k),
    pattern = "k4"
  )
}
expect_error(
  improve_signal(df_pos, time_min = 5, time_max = 1),
  pattern = "time_min"
)

# Empty, single-point, all-NA, and flat CAD chromatograms
empty_chrom <- data.frame(rtime = numeric(0L), intensity = numeric(0L))
one_pt_chrom <- data.frame(rtime = 1.0, intensity = 5.0)
na_chrom <- data.frame(rtime = c(1, 2, 3), intensity = rep(NA_real_, 3L))
flat_chrom <- data.frame(
  rtime = seq(0, 5, by = 0.05),
  intensity = rep(10, 101L)
)
expect_identical(nrow(improve_signal(empty_chrom)), 0L)
expect_identical(nrow(improve_signal(one_pt_chrom)), 0L)
expect_identical(nrow(improve_signal(na_chrom)), 0L)
expect_identical(nrow(baseline_chromatogram(empty_chrom)), 0L)

flat_imp <- improve_signal(
  flat_chrom,
  frequency = 1,
  resample = 1,
  time_min = 0.5,
  time_max = 4.5
)
expect_true(nrow(flat_imp) > 0L)
expect_equal(flat_imp$intensity, rep(10, nrow(flat_imp)), tolerance = 1e-10)
flat_prep <- preprocess_chromatograms(
  detector = "cad",
  list = list(flat_chrom),
  name = "flat_s1",
  time_min = 0.5,
  time_max = 4.5,
  baseline_method = "als"
)
expect_true(all(is.finite(flat_prep$chromatograms_baselined_long$intensity)))

# estimate_rt_shift() clamps shifts > max_shift and handles disjoint/flat traces
t_lag <- seq(0, 5, by = 0.01)
ref_lag <- data.frame(rtime = t_lag, intensity = exp(-((t_lag - 2.5)^2) / 0.02))
tgt_far <- data.frame(
  rtime = t_lag - 0.8,
  intensity = exp(-((t_lag - 2.5)^2) / 0.02)
)
shift_clamped <- estimate_rt_shift(
  ref_lag,
  tgt_far,
  max_shift = 0.2,
  grid_step = 0.01
)
expect_true(abs(shift_clamped) <= 0.2 + 1e-12)
expect_identical(
  estimate_rt_shift(
    data.frame(rtime = t_lag, intensity = rep(5, length(t_lag))),
    ref_lag
  ),
  0
)

# extract_chromatogram() named header mapping and unnamed positional mapping
df_c1 <- data.frame(rtime = c(1, 2), intensity = c(10, 20))
df_c2 <- data.frame(rtime = c(1, 2), intensity = c(30, 40))
ext_hdr <- extract_chromatogram(
  list("UV#1_CAD_1_0" = df_c1),
  type = "cad",
  headers = c(cad = "UV#1_CAD_1_0")
)
expect_identical(ext_hdr$intensity, c(10, 20))
ext_pos <- extract_chromatogram(
  list(df_c1, df_c2),
  type = "pda",
  headers = c(cad = "a", pda = "b")
)
expect_identical(ext_pos$intensity, c(30, 40))
expect_error(
  extract_chromatogram(list(bpi = df_c1), type = "pda", headers = NULL),
  pattern = "Detector 'pda' chromatogram not found"
)
expect_error(
  extract_chromatogram(
    list(df_c1),
    type = "pda",
    headers = c(cad = "a", pda = "b")
  ),
  pattern = "Detector 'pda' chromatogram not found"
)

# preprocess_chromatograms() empty window and all-NA intensity raw path
prep_empty_win <- preprocess_chromatograms(
  detector = "cad",
  list = list(data.frame(rtime = c(1, 2, 3), intensity = c(10, 20, 10))),
  name = "empty_win",
  time_min = 10,
  time_max = 20,
  improve_signal = FALSE
)
expect_identical(nrow(prep_empty_win$chromatograms_original_long), 0L)
expect_identical(nrow(prep_empty_win$chromatograms_improved_long), 0L)
expect_identical(
  names(prep_empty_win$chromatograms_improved_long),
  c("id", "rtime", "intensity", "rt_1", "rt_2")
)

prep_na_raw <- preprocess_chromatograms(
  detector = "cad",
  list = list(na_chrom),
  name = "na_raw",
  improve_signal = FALSE
)
expect_true(all(is.na(prep_na_raw$chromatograms_original_long$intensity)))

# improve_signal() returns empty when t_upper < time_min
expect_identical(
  nrow(improve_signal(
    data.frame(rtime = c(1, 2, 3), intensity = c(10, 20, 10)),
    time_min = 5,
    time_max = 10
  )),
  0L
)

# Signal and chromatogram boundary & default assertions
expect_identical(runmean_center(1:5, k = 1L), as.numeric(1:5))
expect_identical(runmean_center(numeric(0L), k = 3L), numeric(0L))

t_sh <- seq(0, 10, by = 0.05)
y_sh <- exp(-((t_sh - 5)^2) / 0.2)
sh_default <- signal_sharpening(t_sh, y_sh)
sh_zero <- signal_sharpening(t_sh, y_sh, Baseline_adjust = 0)
expect_equal(sh_default, sh_zero, tolerance = 1e-12)

norm_def <- normalize_chromatograms_list(
  data.frame(rtime = c(2, 4), intensity = c(5, 10))
)
expect_equal(norm_def$rtime, c(2, 4), tolerance = 1e-12)

flat_b <- baseline_chromatogram(
  data.frame(rtime = c(1, 2, 3, 4), intensity = c(5, 5, 5, 5))
)
expect_identical(flat_b$intensity, c(0, 0, 0, 0))

# baseline_chromatogram copies data.table input without mutating caller
dt_bl_rt <- seq(0, 10, length.out = 50L)
dt_bl_int <- 10 + 50 * exp(-((dt_bl_rt - 5)^2) / 0.5)
dt_bl_in <- data.table::data.table(rtime = dt_bl_rt, intensity = dt_bl_int)
dt_bl_orig <- data.table::copy(dt_bl_in$intensity)
dt_bl_out <- baseline_chromatogram(dt_bl_in, method = "als")
expect_identical(dt_bl_in$intensity, dt_bl_orig)
expect_true(data.table::is.data.table(dt_bl_out))
expect_false(isTRUE(all.equal(dt_bl_out$intensity, dt_bl_orig)))

load_detector_chromatogram <- utils::getFromNamespace(
  "load_detector_chromatogram",
  "cascade"
)
select_chromatogram_stage <- utils::getFromNamespace(
  "select_chromatogram_stage",
  "cascade"
)
expect_error(
  load_detector_chromatogram(
    file = NULL,
    detector = "pda",
    headers = c(cad = "UV#1_CAD_1_0"),
    show_example = TRUE
  ),
  pattern = "Detector 'pda' chromatogram not found"
)
df_c3 <- data.frame(rtime = c(1, 2), intensity = c(5, 10))
st_in <- list(
  chromatograms_original = list(a = df_c1),
  chromatograms_original_long = data.table::data.table(
    rtime = c(1, 2),
    intensity = c(1, 1)
  ),
  chromatograms_improved = list(a = df_c2),
  chromatograms_improved_long = data.table::data.table(
    rtime = c(1, 2),
    intensity = c(1, 2)
  ),
  chromatograms_baselined = list(a = df_c3),
  chromatograms_baselined_long = data.table::data.table(
    rtime = c(1, 2),
    intensity = c(1, 4)
  )
)
st_imp <- select_chromatogram_stage(st_in, stage = "improved")
expect_equal(st_imp$df_long$intensity, c(0.5, 1.0), tolerance = 1e-12)
expect_identical(st_imp$df_xy$intensity, c(30, 40))

# time_min = NULL, time_max = NULL auto-use full [min(rtime), max(rtime)]
t_auto <- seq(2, 6, by = 0.02)
auto_df <- data.frame(
  rtime = t_auto,
  intensity = 10 + 50 * exp(-((t_auto - 4)^2) / 0.1)
)
imp_auto <- improve_signal(
  auto_df,
  frequency = 1,
  resample = 1,
  time_min = NULL,
  time_max = NULL
)
expect_true(nrow(imp_auto) > 0L)
expect_true(min(imp_auto$rtime) >= 2 && max(imp_auto$rtime) <= 6)
expect_identical(
  nrow(improve_signal(auto_df, time_min = 10, time_max = NULL)),
  0L
)
expect_identical(
  nrow(improve_signal(auto_df, time_min = NULL, time_max = 1)),
  0L
)
prep_auto_raw <- preprocess_chromatograms(
  detector = "cad",
  list = list(auto_df),
  name = "auto_raw",
  time_min = NULL,
  time_max = NULL,
  baseline_method = "als",
  improve_signal = FALSE
)
expect_identical(
  range(prep_auto_raw$chromatograms_improved_long$rtime),
  c(2, 6)
)
prep_auto_na <- preprocess_chromatograms(
  detector = "cad",
  list = list(data.frame(rtime = c(NA_real_, NA_real_), intensity = c(1, 2))),
  name = "auto_na",
  time_min = NULL,
  time_max = NULL,
  improve_signal = FALSE
)
expect_identical(nrow(prep_auto_na$chromatograms_improved_long), 0L)
expect_error(
  preprocess_chromatograms(
    detector = "cad",
    list = list(auto_df),
    name = "bad_win",
    time_min = 5,
    time_max = 2,
    improve_signal = FALSE
  ),
  pattern = "time_min"
)

# Scientific validation: Bluestein FFT, Parseval monotonicity, eigenmodes,
# derivative sharpening convergence, area conservation, and sub-Sparrow doublet
local({
  # 1. Bluestein exact DFT parity for prime lengths n in {97, 509, 4099}
  set.seed(1234L)
  for (np in c(97L, 509L, 4099L)) {
    x_p <- stats::rnorm(np)
    n_pad <- 2L * np
    x_pad <- c(x_p, rev(x_p))
    freq <- pmin(seq_len(n_pad) - 1L, n_pad - seq_len(n_pad) + 1L)
    bw <- 1 / (1 + (freq / max(2, n_pad * 0.05))^8)
    y_ref <- Re(stats::fft(stats::fft(x_pad) * bw, inverse = TRUE))[
      seq_len(np)
    ] /
      n_pad
    y_got <- filter_fft(x_p, components = 0.05)
    expect_equal(y_got, y_ref, tolerance = 1e-12)

    # Exact DC / sum conservation on reflected signal
    y_pad <- c(y_got, rev(y_got))
    expect_equal(sum(y_pad), sum(x_pad), tolerance = 1e-11)

    # Parseval L2 energy monotonicity: ||y_pad||_2 <= ||x_pad||_2
    expect_true(sum(y_pad * y_pad) <= sum(x_pad * x_pad) + 1e-11)
  }

  # 2. Cosine reflection eigenmode analytical transfer values
  n_eig <- 128L
  j_idx <- seq.int(0L, n_eig - 1L)
  comp <- 0.05
  c_n <- max(2, 2L * n_eig * comp)
  for (mode_m in c(1L, 5L, 12L, 30L)) {
    phi <- cos(pi * mode_m * (j_idx + 0.5) / n_eig)
    h_exact <- 1 / (1 + (mode_m / c_n)^8)
    expect_equal(
      filter_fft(phi, components = comp),
      h_exact * phi,
      tolerance = 1e-12
    )
  }

  # 3. MMS Gaussian derivative-sharpening O(dt^2) grid-refinement convergence
  gauss_d2 <- function(t_v, mu = 5, s = 0.5) {
    z <- (t_v - mu) / s
    exp(-0.5 * z * z) * (z * z - 1) / (s * s)
  }
  second_der_fn <- utils::getFromNamespace("second_der", "cascade")
  dts <- c(0.08, 0.04, 0.02)
  errs <- vapply(
    dts,
    function(dt) {
      tt <- seq(0, 10, by = dt)
      yy <- exp(-0.5 * ((tt - 5) / 0.5)^2)
      d2_num <- second_der_fn(tt, yy)
      d2_exa <- gauss_d2(tt[2L:(length(tt) - 1L)])
      max(abs(d2_num - d2_exa))
    },
    numeric(1L)
  )
  # Halving dt reduces max error by ~4x (O(dt^2))
  expect_true(errs[1L] / errs[2L] > 3.8 && errs[1L] / errs[2L] < 4.2)
  expect_true(errs[2L] / errs[3L] > 3.8 && errs[2L] / errs[3L] < 4.2)

  # 4. Interior area conservation of derivative sharpening on isolated Gaussian
  dt_a <- 0.01
  t_a <- seq(0, 10, by = dt_a)
  y_a <- exp(-0.5 * ((t_a - 5) / 0.3)^2)
  sw <- 4L
  sm_a <- runmean_symmetric(y_a, k = sw)[3L:(length(t_a) - 2L)]
  sh_a <- signal_sharpening(
    t_a,
    y_a,
    k2 = 250,
    k4 = 1250000,
    sigma = 0.05,
    Smoothing_width = sw
  )
  expect_equal(sum(sh_a) * dt_a, sum(sm_a) * dt_a, tolerance = 1e-4)

  # 5. Sub-Sparrow Gaussian doublet resolution via sharpening
  # Two equal Gaussians (sigma = 0.4): Sparrow limit is 2 * sigma = 0.8.
  # Separate by 0.72 (< 0.8) so raw sum has a single maximum at t = 5.
  dt_d <- 0.01
  t_d <- seq(2, 8, by = dt_d)
  y_dbl <- exp(-0.5 * ((t_d - 4.64) / 0.4)^2) +
    exp(-0.5 * ((t_d - 5.36) / 0.4)^2)
  raw_max <- which(
    diff(sign(diff(y_dbl))) < 0
  )
  expect_identical(length(raw_max), 1L)
  sh_dbl <- signal_sharpening(
    t_d,
    y_dbl,
    k2 = 5,
    k4 = 1e6,
    sigma = 1.0,
    Smoothing_width = 2L
  )
  sh_max <- which(diff(sign(diff(sh_dbl))) < 0) + 1L
  expect_true(length(sh_max) >= 2L)

  # 6. runmean_center / runmean_symmetric parity with finite & non-finite data
  x_nf <- stats::rnorm(80L)
  x_nf[c(4L, 21L, 60L)] <- NA_real_
  x_nf[c(9L, 71L)] <- Inf
  for (kw in c(2L, 3L, 4L, 6L, 8L)) {
    ref_s <- if (kw %% 2L == 1L) {
      runmean_center(x_nf, kw)
    } else {
      0.5 * (runmean_center(x_nf, kw) + rev(runmean_center(rev(x_nf), kw)))
    }
    got_s <- runmean_symmetric(x_nf, kw)
    expect_equal(got_s, ref_s, tolerance = 1e-13)
  }
  # k > n even path in runmean_symmetric
  expect_equal(
    runmean_symmetric(c(1, 3, 5), k = 10L),
    0.5 *
      (runmean_center(c(1, 3, 5), 10L) + rev(runmean_center(c(5, 3, 1), 10L))),
    tolerance = 1e-13
  )

  # 7. Stage-demand preprocessing skips unrequested stages
  c_in <- list(data.frame(
    rtime = seq(0, 5, by = 0.05),
    intensity = sin(seq(0, 5, by = 0.05)) + 2
  ))
  p_orig <- preprocess_chromatograms(
    list = c_in,
    name = "s1",
    stages = "original"
  )
  expect_true(!is.null(p_orig$chromatograms_original_long))
  expect_true(is.null(p_orig$chromatograms_improved))
  expect_true(is.null(p_orig$chromatograms_baselined))

  p_imp <- preprocess_chromatograms(
    list = c_in,
    name = "s1",
    stages = c("original", "improved")
  )
  expect_true(!is.null(p_imp$chromatograms_improved_long))
  expect_true(is.null(p_imp$chromatograms_baselined))
})
