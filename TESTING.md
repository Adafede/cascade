# Testing `cascade`

Tests use [`tinytest`](https://cran.r-project.org/package=tinytest) and live in
`inst/tinytest/`, one file per area (`test_signal.R`, `test_peaks.R`, ...).
They run offline: downloads are mocked and `R_USER_CACHE_DIR` points to a
temporary directory.

## Running

Load the working tree first. `tinytest::test_all(".")` and a bare
`lintr::lint_package()` use an installed copy of `cascade` when there is one,
not your edits.

```r
pkgload::load_all(".", export_all = FALSE, helpers = FALSE, quiet = TRUE)

res <- tinytest::run_test_dir("inst/tinytest")
# or one file: tinytest::run_test_file("inst/tinytest/test_signal.R")
stopifnot(all(as.logical(res)))

stopifnot(length(lintr::lint_package()) == 0L)
stopifnot(nrow(spelling::spell_check_package(vignettes = TRUE)) == 0L)
```

Formatting and Markdown checks:

```bash
air format . --check
jarl check .
panache format --check .
panache lint .
```

Package check and coverage (several minutes each, because of the ~45 MB of
example data; CI requires at least 99.5% coverage):

```bash
R CMD build .
R CMD check --no-manual cascade_*.tar.gz
Rscript -e 'covr::package_coverage()'
```

## Writing tests

- Assert values, not just that a call returns. Use `expect_identical()` for
  exact results and `expect_equal(..., tolerance = )` for floating point.
- A bug fix comes with a test that fails without it.
- `tinytest` evaluates each top-level expression separately, so put
  `on.exit()`, temporary files, environment variables, and mocked bindings
  inside `local({ ... })`. Never write to the user's cache directory.
