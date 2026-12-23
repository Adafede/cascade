# Agent Guidelines for `cascade`

R package (`R >= 4.5.0`) linking LC-CAD/PDA detector peaks to HRMS features and
TIMA annotations.

## Commands

Static checks (<2 s):
`air format . --check && jarl check . && panache format --check . && panache lint . && prek run --all-files`

Tests, `lintr`, and `spelling` in **one** R session (~120 s; loading the ~45 MB
of `data/*.rda` dominates, so never start several R sessions for this). Swap
`run_test_dir` for `run_test_file("inst/tinytest/<file>.R")` while iterating:

```bash
Rscript -e 'pkgload::load_all(".", export_all = FALSE, helpers = FALSE, quiet = TRUE); l <- lintr::lint_package(); print(l); stopifnot(length(l) == 0L); sp <- spelling::spell_check_package(vignettes = TRUE); print(sp); stopifnot(nrow(sp) == 0L); r <- tinytest::run_test_dir("inst/tinytest"); print(r); stopifnot(all(as.logical(r)))'
```

After changing roxygen `@` tags: `Rscript -e 'roxygen2::roxygenise()'`.

Before merging (~15 min):
`R CMD build . && R CMD check --no-manual cascade_*.tar.gz` from a clean clone,
and `covr::package_coverage()` (CI fails below 99.5%).

## Boundaries

- `data/` is frozen. `process_compare_peaks(show_example = TRUE)` must keep
  reproducing `cascade_features_informed` (4078 rows) and
  `cascade_features_not_informed` (667 rows).
- Never hand-edit `NAMESPACE`, `man/*.Rd`, or `README.md` (edit `README.qmd`,
  then `quarto render README.qmd --to gfm`).
- Human-facing files never mention `AGENTS.md` or `.agents/`, and carry no
  emojis or marketing filler.
- Commits: semantic prefix (`fix`, `feat`, `refactor`, `test`, `docs`, `ci`,
  `chore`), subject under 72 characters, no AI trailers. Never commit
  `.agent-work/`.
- A behaviour change ships with a test that fails without it and a `NEWS.md`
  entry.

## Playbooks

- [`.agents/architecture.md`](.agents/architecture.md): pipeline and the
  contracts that are easy to break.
- [`.agents/pitfalls.md`](.agents/pitfalls.md): traps that cost time.
