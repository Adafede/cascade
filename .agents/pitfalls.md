# Pitfalls

1. **`tinytest::test_all(".")` and a bare `lintr::lint_package()` test the
   installed package, not the working tree.** Call `pkgload::load_all()` first,
   in the same session.
2. **`tinytest` evaluates each top-level expression separately.** `on.exit()`
   or `withr::local_*()` at top level fire immediately; wrap in
   `local({ ... })`. Tests must point `R_USER_CACHE_DIR` at a temporary
   directory and mock `curl::curl_download`.
3. **`data.table` symbols used unquoted must be listed in `R/globals.R`**, or
   `R CMD check` and `lintr` flag them. `data.table::copy()` any bundled
   `cascade_*` object before `:=`.
4. **`strip_pipe_alternatives()` turns every column into character.** Compute
   anything that needs all TIMA candidates before calling it.
5. **`.Rbuildignore` must stay `LC_ALL=C`-sorted** and keep listing the agent
   files, `.lintr`, and `prek.toml`.
6. **No `print()`, `browser()`, or `debug()` in `R/`**; pre-commit rejects
   them.
7. **Wikidata TSV** quotes fields and escapes inner quotes as `\"`;
   `query_wikidata()` reads with `quote = ""` and unescapes.
8. **`curl::handle_setheaders()` replaces all headers**; set them once.
9. **Empty peak lists must be typed 0-row tables**, or `plotly` formulas fail.
10. **Vignettes and `generate_ids()` need the network**; offline, build with
    `--no-build-vignettes` and check with `--ignore-vignettes`.
