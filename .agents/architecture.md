# Architecture & Data Contracts

## Module Flow (`DESCRIPTION` `Collate` Order)

1. **Metadata, data docs, palettes, globals, utilities**: `cascade-package.R` ->
   `data.R` -> `colors.R` -> `globals.R` -> `table_utils.R`
   (`as_numeric_clean()`, `validate_scalar_numeric()`,
   `validate_signal_params()`, `dt_left_join()`/`dt_inner_join()`/
   `dt_full_join()`, `encode_smiles()`, `molinfo()`,
   `strip_pipe_alternatives()`).
2. **I/O & caching (`load.R`)**:
   - `fread_gz()` caches decompressed `.csv.gz`/`.tsv.gz` tables under
     `tempdir()` using file path, size, and `mtime` in `.cascade_env`; unlinks
     corrupt temp files on read failure.
   - `get_zenodo_file()` caches Zenodo snapshots under
     `tools::R_user_dir("cascade", "cache")`, keying LOTUS default under
     `"zenodo_lotus_path"` and custom `(doi, pattern)` downloads dynamically.
   - `load_annotations(show_example = TRUE)` returns a `data.table::copy()` with
     `mode` set to the requested polarity (`"pos"` or `"neg"`).
3. **Signal processing & peak fitting**:
   - `signal.R`: pure 1D signal math (`runmean_center()`, `deriv()`,
     `middle_pts()`, `second_der()`, `filter_fft()`, `runmean_symmetric()`,
     `signal_sharpening()`, `estimate_rt_shift()`, `improve_signal()`).
   - `chromatograms.R`: `improve_signals_progress()`, `baseline_chromatogram()`,
     `normalize_chromatograms_list()`, `change_intensity_name()`,
     `extract_chromatogram()`, `preprocess_chromatograms()`,
     `load_detector_chromatogram()`, `select_chromatogram_stage()`, and workflow
     helper `prepare_detector_stage()`.
   - `get_peaks.R`: `find_peaks_1d()`, `estimate_half_height_bounds()`,
     `fit_peak_nlminb()`, `fit_single_peak()`, `get_peaks()`.
   - `peaks.R`: `peaks_progress()`, `trapz_integral()`, `join_peaks()`,
     `normalize_chromato()`, `prepare_features()`, `prepare_peaks()`,
     `prepare_rt()`, `prepare_mz()`, `preprocess_peaks()`,
     `detect_and_align_peaks()`.
   - `peaks_xic.R`: `transform_ms()`, `extract_ms_progress()`,
     `extract_ms_peak()`, `safe_cor()`, `compare_peaks()`.
4. **Annotations & hierarchy/plotting**:
   - `annotations.R`: `p_acn_i()`, `predict_response()`,
     `keep_best_candidates()`, `make_confident()`, `make_other()`, `no_other()`,
     `make_no_stereo()`, `make_chromatographiable()`, `organism_matches()`,
     `apply_acn_correction()`, `prioritize_by_taxonomy()`,
     `prepare_comparison()`.
   - `hierarchy.R`: `fct_reorder2_base()`, `strip_trailing_na()`,
     `empty_final_table()`, `empty_literature_hierarchy()`,
     `normalize_hierarchy_input()`, `build_hierarchy_genealogy()`,
     `prepare_hierarchy()`.
   - `hierarchy_rollup.R`: `aggregate_hierarchy_leaves()`,
     `rank_hierarchy_groups()`, `rollup_hierarchy_values()`,
     `prepare_literature_hierarchy()`, `hierarchies_progress()`,
     `hierarchies_grouped_progress()`.
   - `hierarchy_plots.R`: `lookup_microshade()`, `theme_pseudochromatogram()`,
     `add_hierarchy_trace()`, `prepare_plot()`, `prepare_plot_2()`,
     `plot_histograms_*()`, `plot_results_1()`, `plot_results_2()`,
     `treemaps_progress()`.
   - `query_wikidata.R` & `wikidata_tables.R`: `query_wikidata()`,
     `fetch_query_template()`, `queries_progress()`, `wiki_progress()`,
     `tables_progress()`, `format_gt()`.
5. **Exported workflows**:
   - `check_chromatograms_alignment.R`
   - `check_peaks_integration.R`
   - `process_compare_peaks.R`
   - `generate_pseudochromatograms.R`
   - `generate_tables.R`
   - `query_wikidata.R` / `taxon_name_to_qid.R` / `generate_ids.R`
   - `prepare_tima_annotations.R` / `plot_tima.R`

## Critical Contracts --- Do Not Break

- **Detector argument names differ intentionally by function**:
  - `process_compare_peaks(type = ...)` uses `type` (`"baselined"`,
    `"improved"`, `"original"`).
  - `check_peaks_integration(chromatogram = ...)` uses `chromatogram`. Both call
    `match.arg(..., c("baselined", "improved", "original"))`.
- **Single-pass retention-time `shift` ownership**: Workflow callers
  (`check_peaks_integration()`, `process_compare_peaks()`,
  `generate_pseudochromatograms()`) pass `shift = 0` to
  `preprocess_chromatograms()`, because `preprocess_peaks()` -> `prepare_rt()`
  applies `shift` once across peaks. Calling `preprocess_chromatograms()`
  directly with `shift != 0` shifts all 6 returned tables (`df_xy` + `*_long`)
  uniformly.
- **Mode forwarding**: `generate_pseudochromatograms()` forwards `mode` (`"pos"`
  / `"neg"`) into `load_annotations()`; `generate_tables()` accepts
  `file_positive`, `file_negative`, or both (erroring if both are `NULL` when
  `show_example = FALSE`) and exports TSV (despite parameter `export_csv`).
- **`prepare_tima_annotations()` & `plot_tima()`**: unnamed annotation lists get
  integer names before appending `"_pred"`, accept `data.frame` entries, and
  `plot_tima()` merges multiple annotation tables with `rbindlist()`.
