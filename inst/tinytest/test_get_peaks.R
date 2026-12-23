library(tinytest)
library(cascade)

get_peaks <- utils::getFromNamespace("get_peaks", "cascade")

t_pts <- seq(1, 50, by = 1)
sig_1 <- 5 + 100 * exp(-((t_pts - 15)^2) / 8) + 80 * exp(-((t_pts - 35)^2) / 10)
sig_2 <- 2 + 50 * exp(-((t_pts - 25)^2) / 6)

mat_1col <- matrix(
  sig_1,
  ncol = 1L,
  dimnames = list(as.character(t_pts), "254")
)
mat_2col <- cbind("254" = sig_1, "280" = sig_2)
rownames(mat_2col) <- as.character(t_pts)

# 1. Matrix input (coerced to list) + missing lambdas on 1-column matrix +
# warning on unnamed list
expect_warning(
  res_mat <- get_peaks(mat_1col, fit = "gaussian", smooth_type = "none"),
  pattern = "Sample names not found"
)
expect_inherits(res_mat, "peak_list")
expect_identical(attr(res_mat, "lambdas"), "254")
expect_identical(attr(res_mat, "fit"), "gaussian")
expect_identical(attr(res_mat, "time.units"), "min")
expect_identical(nrow(res_mat[["1"]][["254"]]), 2L)

# A noise-free Gaussian is recovered exactly by every fit.
t_exact <- seq(0, 10, by = 0.01)
mat_exact <- matrix(
  3 * exp(-((t_exact - 4)^2) / (2 * 0.15^2)),
  ncol = 1L,
  dimnames = list(t_exact, "254")
)
for (fit_exact in c("gaussian", "egh", "raw")) {
  pk_exact <- get_peaks(
    list(s = mat_exact),
    lambdas = "254",
    fit = fit_exact,
    smooth_type = "none",
    sd.max = 100
  )$s[["254"]]
  expect_equal(pk_exact$rt, 4, tolerance = 1e-6)
  expect_equal(pk_exact$sd, 0.15, tolerance = 1e-3)
  expect_equal(pk_exact$height, 3, tolerance = 1e-6)
  expect_equal(pk_exact$area, 3 * 0.15 * sqrt(2 * pi), tolerance = 1e-4)
}

# 2. Error when lambdas is missing on multi-column matrix
expect_error(
  get_peaks(list(s1 = mat_2col)),
  pattern = "Wavelengths \\(`lambdas`\\) must be provided"
)

# 3. Error when specified wavelength does not exist
expect_error(
  get_peaks(list(s1 = mat_2col), lambdas = "999"),
  pattern = "could not be found"
)

# 4. Numeric lambdas coerced to character + collapse = TRUE
res_col <- get_peaks(
  list(s1 = mat_2col),
  lambdas = c(254, 280),
  fit = "raw",
  collapse = TRUE,
  smooth_type = "none"
)
expect_inherits(res_col$s1, "data.frame")
expect_identical(unique(res_col$s1$lambda), c("254", "280"))
expect_identical(nrow(res_col$s1), 3L)

# 5. Time unit scaling: "min" (1x), "s" (60x), "ms" (60000x)
res_min <- get_peaks(
  list(s1 = mat_1col),
  lambdas = "254",
  fit = "egh",
  time.units = "min",
  smooth_type = "none"
)
res_sec <- get_peaks(
  list(s1 = mat_1col),
  lambdas = "254",
  fit = "egh",
  time.units = "s",
  smooth_type = "none"
)
res_ms <- get_peaks(
  list(s1 = mat_1col),
  lambdas = "254",
  fit = "egh",
  time.units = "ms",
  smooth_type = "none"
)
expect_equal(
  res_sec$s1[["254"]]$area,
  res_min$s1[["254"]]$area * 60,
  tolerance = 1e-10
)
expect_equal(
  res_ms$s1[["254"]]$area,
  res_min$s1[["254"]]$area * 60000,
  tolerance = 1e-8
)
expect_equal(
  res_sec$s1[["254"]]$FWHM,
  res_min$s1[["254"]]$FWHM * 60,
  tolerance = 1e-10
)
expect_equal(
  res_sec$s1[["254"]]$rt,
  res_min$s1[["254"]]$rt * 60,
  tolerance = 1e-10
)
expect_equal(
  res_sec$s1[["254"]]$start,
  res_min$s1[["254"]]$start * 60,
  tolerance = 1e-10
)
expect_equal(
  res_sec$s1[["254"]]$end,
  res_min$s1[["254"]]$end * 60,
  tolerance = 1e-10
)
expect_equal(
  res_sec$s1[["254"]]$sd,
  res_min$s1[["254"]]$sd * 60,
  tolerance = 1e-10
)
expect_equal(
  res_sec$s1[["254"]]$tau,
  res_min$s1[["254"]]$tau * 60,
  tolerance = 1e-10
)
expect_equal(
  res_ms$s1[["254"]]$rt,
  res_min$s1[["254"]]$rt * 60000,
  tolerance = 1e-8
)
expect_equal(
  res_ms$s1[["254"]]$start,
  res_min$s1[["254"]]$start * 60000,
  tolerance = 1e-8
)
expect_equal(
  res_ms$s1[["254"]]$end,
  res_min$s1[["254"]]$end * 60000,
  tolerance = 1e-8
)

# 6. All smoothing types in find_peaks: gaussian, box, savgol (even & odd
# window), mva, tmva, none
for (st in c("gaussian", "box", "savgol", "mva", "tmva", "none")) {
  r_st <- get_peaks(
    list(s1 = mat_1col),
    lambdas = "254",
    fit = "gaussian",
    smooth_type = st,
    smooth_window = 6
  )
  expect_true(nrow(r_st$s1[["254"]]) >= 1L)
}
# Savgol with odd smooth_window
r_sg_odd <- get_peaks(
  list(s1 = mat_1col),
  lambdas = "254",
  fit = "gaussian",
  smooth_type = "savgol",
  smooth_window = 5
)
expect_true(nrow(r_sg_odd$s1[["254"]]) >= 1L)

# 7. Flat signal -> no peaks detected -> returns 0-row data.frame with expected
# columns
mat_flat <- matrix(
  rep(1, 20L),
  ncol = 1L,
  dimnames = list(as.character(1:20), "254")
)
res_flat <- get_peaks(list(s1 = mat_flat), lambdas = "254", fit = "egh")
expect_identical(nrow(res_flat$s1[["254"]]), 0L)
expect_true(all(
  c("sample", "lambda", "rt", "start", "end", "area") %in%
    names(res_flat$s1[["254"]])
))

# 8. sd.max filtering removes wide peaks when small, keeps all when NULL
res_sd_strict <- get_peaks(
  list(s1 = mat_1col),
  lambdas = "254",
  fit = "gaussian",
  sd.max = 0.5,
  smooth_type = "none"
)
expect_identical(nrow(res_sd_strict$s1[["254"]]), 0L)

res_sd_null <- get_peaks(
  list(s1 = mat_1col),
  lambdas = "254",
  fit = "gaussian",
  sd.max = NULL,
  smooth_type = "none"
)
expect_identical(nrow(res_sd_null$s1[["254"]]), 2L)

# 9. Exact recovery of tailed EGH parameters (sigma, tau, FWHM, area, R^2 = 1)
t_egh <- seq(1, 100, by = 1)
true_sd <- 3.5
true_tau <- 2.5
true_h <- 100
denom_e <- 2 * true_sd^2 + true_tau * (t_egh - 45)
y_egh_test <- ifelse(denom_e > 0, true_h * exp(-(t_egh - 45)^2 / denom_e), 0)
mat_egh_test <- matrix(
  y_egh_test,
  ncol = 1L,
  dimnames = list(as.character(t_egh), "254")
)
res_egh_exact <- get_peaks(
  list(s1 = mat_egh_test),
  lambdas = "254",
  fit = "egh",
  smooth_type = "none"
)$s1[["254"]]
expect_equal(res_egh_exact$rt[1L], 45, tolerance = 1e-12)
expect_equal(res_egh_exact$sd[1L], true_sd, tolerance = 1e-3)
expect_equal(res_egh_exact$tau[1L], true_tau, tolerance = 1e-3)
expect_equal(
  res_egh_exact$FWHM[1L],
  sqrt(8 * log(2) * true_sd^2 + (log(2) * true_tau)^2),
  tolerance = 1e-3
)
expect_equal(res_egh_exact$r.squared[1L], 1.0, tolerance = 1e-6)
expect_equal(
  res_egh_exact$area[1L],
  sum((y_egh_test[-1L] + y_egh_test[-length(y_egh_test)]) / 2),
  tolerance = 1e-3
)
expect_true(res_min$s1[["254"]]$r.squared[1L] > 0.99)

# 10. Zero-height peak (start_height == 0) yields ssy == 0 -> r.squared == 0
mat_zero_h <- matrix(
  c(-10, -8, -5, 0, -5, -8, -10),
  ncol = 1L,
  dimnames = list(as.character(1:7), "254")
)
res_zero_h <- get_peaks(
  list(s1 = mat_zero_h),
  lambdas = "254",
  fit = "gaussian",
  smooth_type = "none",
  noise_threshold = -1
)$s1[["254"]]
expect_identical(nrow(res_zero_h), 1L)
expect_equal(res_zero_h$rt[1L], 4, tolerance = 1e-12)
expect_equal(res_zero_h$r.squared[1L], 0, tolerance = 1e-12)

# 11. High-baseline peak where no point in [start, end] drops below half_h
# exercises fallback t_left / t_right and max.iter = 0L
mat_high_base <- matrix(
  c(10, 8, 9, 10, 9, 8, 10),
  ncol = 1L,
  dimnames = list(as.character(1:7), "254")
)
res_high_base <- get_peaks(
  list(s1 = mat_high_base),
  lambdas = "254",
  fit = "egh",
  max.iter = 0L,
  smooth_type = "none"
)$s1[["254"]]
expect_identical(nrow(res_high_base), 1L)
expect_equal(res_high_base$rt[1L], 4, tolerance = 1e-12)
expect_equal(res_high_base$start[1L], 2, tolerance = 1e-12)
expect_equal(res_high_base$end[1L], 6, tolerance = 1e-12)
expect_true(res_high_base$area[1L] > 0)

# 12. lambdas = "max" selects wavelength column with highest maximum intensity
res_max_lam <- get_peaks(
  list(s1 = mat_2col),
  lambdas = "max",
  fit = "gaussian",
  smooth_type = "none"
)$s1[["max"]]
expect_identical(nrow(res_max_lam), 2L)
expect_equal(res_max_lam$rt, c(15, 35), tolerance = 1e-12)

# 13. noise_threshold drops apexes at or below the threshold
t_noise <- seq(1, 200, by = 1)
y_noise <- exp(-(t_noise - 60)^2 / (2 * 5^2)) +
  5e-4 * exp(-(t_noise - 150)^2 / (2 * 5^2))
mat_noise <- matrix(
  y_noise,
  ncol = 1L,
  dimnames = list(as.character(t_noise), "254")
)
res_noise_0 <- get_peaks(
  list(s1 = mat_noise),
  lambdas = "254",
  fit = "gaussian",
  smooth_type = "none",
  noise_threshold = 0
)$s1[["254"]]
res_noise_1 <- get_peaks(
  list(s1 = mat_noise),
  lambdas = "254",
  fit = "gaussian",
  smooth_type = "none",
  noise_threshold = 1e-3
)$s1[["254"]]
expect_identical(nrow(res_noise_0), 2L)
expect_identical(nrow(res_noise_1), 1L)

# 14. Raw fit: FWHM from interpolated half-height crossings, sd = FWHM /
# (2 sqrt(2 ln 2)), trapezoidal area of the observed signal
t_raw <- seq(1, 300, by = 1)
raw_sd <- 20
y_raw <- 10 * exp(-(t_raw - 150)^2 / (2 * raw_sd^2))
mat_raw <- matrix(
  y_raw,
  ncol = 1L,
  dimnames = list(as.character(t_raw), "254")
)
res_raw <- get_peaks(
  list(s1 = mat_raw),
  lambdas = "254",
  fit = "raw",
  sd.max = NULL,
  smooth_type = "none"
)$s1[["254"]]
expect_identical(nrow(res_raw), 1L)
expect_equal(res_raw$rt[1L], 150, tolerance = 1e-12)
expect_equal(res_raw$FWHM, 2 * sqrt(2 * log(2)) * raw_sd, tolerance = 1e-3)
expect_equal(res_raw$sd, raw_sd, tolerance = 1e-3)
expect_equal(res_raw$height, 10)
expect_equal(res_raw$area, 10 * sqrt(2 * pi) * raw_sd, tolerance = 1e-4)

# 15. Raw fit is kept under the default sd.max when its sd is below it
res_raw_default <- get_peaks(
  list(s1 = mat_raw),
  lambdas = "254",
  fit = "raw",
  smooth_type = "none"
)$s1[["254"]]
expect_identical(nrow(res_raw_default), 1L)

# 16. Non-numeric wavelength column names match silently without suppress*
mat_named <- cbind("CAD" = sig_1, "PDA" = sig_2)
rownames(mat_named) <- as.character(t_pts)
expect_silent(
  res_named <- get_peaks(
    list(s1 = mat_named),
    lambdas = "CAD",
    fit = "gaussian",
    smooth_type = "none"
  )
)
expect_identical(nrow(res_named$s1$CAD), 2L)

# 17. Short vectors (< 3 samples) in find_peaks_1d() return empty cleanly
find_peaks_1d <- utils::getFromNamespace("find_peaks_1d", "cascade")
fp_short_df <- find_peaks_1d(c(1, 2), smooth_type = "none", bounds = TRUE)
expect_identical(nrow(fp_short_df), 0L)
expect_identical(names(fp_short_df), c("pos", "lower", "upper"))
expect_identical(
  find_peaks_1d(c(1, 2), smooth_type = "none", bounds = FALSE),
  integer(0L)
)
expect_identical(
  find_peaks_1d(
    c(0, 1, 5, 1, 0, 1, 6, 1, 0),
    smooth_type = "none",
    bounds = FALSE
  ),
  c(3L, 7L)
)

# 18. fit_peak_nlminb() guards non-finite bounds, objective, and errors
fit_peak_nlminb <- utils::getFromNamespace("fit_peak_nlminb", "cascade")
opt_bad_bounds <- fit_peak_nlminb(
  start = c(1, 1),
  objective = function(p) sum(p^2),
  lower = c(5, 1),
  upper = c(1, 5),
  max_iter = 10L,
  model = "gaussian"
)
expect_identical(opt_bad_bounds$convergence, 1L)
expect_identical(opt_bad_bounds$objective, Inf)

opt_nan_obj <- fit_peak_nlminb(
  start = 0.2,
  objective = function(p) if (p[1L] >= 0.4) NA_real_ else (p[1L] - 0.5)^2,
  lower = 0,
  upper = 1,
  max_iter = 20L,
  model = "gaussian"
)
expect_true(opt_nan_obj$par >= 0.2 && opt_nan_obj$par < 0.4)
expect_true(is.finite(opt_nan_obj$objective))

local({
  stats_ns <- asNamespace("stats")
  orig_nlminb <- get("nlminb", envir = stats_ns)
  unlockBinding("nlminb", stats_ns)
  on.exit(
    {
      if (bindingIsLocked("nlminb", stats_ns)) {
        unlockBinding("nlminb", stats_ns)
      }
      assign("nlminb", orig_nlminb, envir = stats_ns)
      lockBinding("nlminb", stats_ns)
    },
    add = TRUE
  )
  assign(
    "nlminb",
    function(...) stop("simulated optimizer crash"),
    envir = stats_ns
  )
  expect_warning(
    opt_err <- fit_peak_nlminb(
      start = c(2, 1),
      objective = function(p) sum(p^2),
      lower = c(0, 0),
      upper = c(5, 5),
      max_iter = 10L,
      model = "egh"
    ),
    pattern = "Peak egh optimization failed.*simulated optimizer crash"
  )
  expect_identical(opt_err$convergence, 1L)
  expect_identical(opt_err$par, c(2, 1))
})

# 19. get_peaks(): all-NA column under lambdas = "max" and numeric string match
mat_na_and_num <- cbind("254" = sig_1, "all_na" = rep(NA_real_, length(t_pts)))
rownames(mat_na_and_num) <- as.character(t_pts)
res_max_na <- get_peaks(
  list(s1 = mat_na_and_num),
  lambdas = "max",
  fit = "gaussian",
  smooth_type = "none"
)$s1[["max"]]
expect_identical(nrow(res_max_na), 2L)
expect_equal(res_max_na$rt, c(15, 35), tolerance = 1e-12)

res_num_str <- get_peaks(
  list(s1 = mat_na_and_num),
  lambdas = "254.0",
  fit = "gaussian",
  smooth_type = "none"
)$s1[["254.0"]]
expect_identical(nrow(res_num_str), 2L)
expect_equal(res_num_str$rt, c(15, 35), tolerance = 1e-12)
expect_error(
  get_peaks(list(s1 = mat_na_and_num), lambdas = "not_a_wavelength"),
  pattern = "could not be found"
)

# 20. Boundary assertions: non-unit time step tau scaling, 4-pt EGH,
# remove_bad_peaks boundary, and find_peaks_1d smooth_window boundary
t_step <- seq(0, 20, by = 0.2)
y_asym <- 10 * exp(-((t_step - 10)^2) / (2 * 0.8^2 + 0.5 * (t_step - 10)))
y_asym[2 * 0.8^2 + 0.5 * (t_step - 10) <= 0] <- 0
mat_step <- matrix(
  y_asym,
  ncol = 1L,
  dimnames = list(as.character(t_step), "254")
)
res_step <- get_peaks(
  list(s1 = mat_step),
  lambdas = "254",
  fit = "egh",
  smooth_type = "none",
  sd.max = NULL
)$s1[["254"]]
expect_identical(nrow(res_step), 1L)
expect_true(abs(res_step$tau[1L]) < 1.0 && res_step$tau[1L] > 0)

fit_single_peak <- utils::getFromNamespace("fit_single_peak", "cascade")
y_4pt <- c(0, 1, 5, 10, 4, 1, 0)
pk_4pt <- fit_single_peak(c(4L, 2L, 5L), y_4pt, fit = "egh", max_iter = 20L)
expect_true(is.finite(pk_4pt[["area"]]) && pk_4pt[["area"]] > 0)
expect_true(pk_4pt[["r.squared"]] > 0.9)

remove_bad_peaks <- utils::getFromNamespace("remove_bad_peaks", "cascade")
pks_b <- data.frame(rt = c(0, 1, 5, 6), start = 1, end = 5)
expect_identical(remove_bad_peaks(pks_b, n = 5L)$rt, c(1, 5))

y_sw <- exp(-((seq_len(200) - 100)^2) / (2 * 10^2))
p_frac <- find_peaks_1d(y_sw, smooth_type = "box", smooth_window = 0.05)
p_one <- find_peaks_1d(y_sw, smooth_type = "box", smooth_window = 1)
expect_identical(nrow(p_frac), 1L)
expect_identical(nrow(p_one), 1L)

# 21. Flat-top plateaus collapse to midpoint; rising ledges are ignored
expect_identical(
  find_peaks_1d(c(0, 1, 5, 5, 1, 0), smooth_type = "none", bounds = FALSE),
  3L
)
expect_identical(
  find_peaks_1d(c(0, 1, 5, 5, 5, 1, 0), smooth_type = "none", bounds = FALSE),
  4L
)
expect_identical(
  find_peaks_1d(
    c(0, 1, 5, 5, 5, 5, 1, 0),
    smooth_type = "none",
    bounds = FALSE
  ),
  4L
)
expect_identical(
  find_peaks_1d(
    c(0, 1, 5, 5, 10, 5, 0),
    smooth_type = "none",
    bounds = FALSE
  ),
  5L
)
fp_dbl_plat <- find_peaks_1d(
  c(0, 5, 5, 0, 5, 5, 0),
  smooth_type = "none",
  bounds = TRUE
)
expect_identical(fp_dbl_plat$pos, c(2L, 5L))
expect_identical(fp_dbl_plat$lower, c(1L, 4L))
expect_identical(fp_dbl_plat$upper, c(4L, 7L))
expect_identical(
  find_peaks_1d(
    c(0, 1, 5, 5, 1, 0),
    smooth_type = "none",
    slope_thresh = 10,
    bounds = FALSE
  ),
  integer(0L)
)
expect_identical(
  find_peaks_1d(
    c(0, 1, NA, 5, 5, 1, 0),
    smooth_type = "none",
    bounds = FALSE
  ),
  integer(0L)
)
expect_identical(
  find_peaks_1d(
    c(0, 1, 5, 5, 1, 0, NA, 1, 5, 1, 0),
    smooth_type = "none",
    bounds = FALSE
  ),
  c(3L, 9L)
)

# 22. savgol with smooth_window = 1 (fc == 0L) falls back to raw diff(y)
expect_identical(
  find_peaks_1d(y_sw, smooth_type = "savgol", smooth_window = 1),
  find_peaks_1d(y_sw, smooth_type = "none")
)
