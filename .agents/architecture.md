# Architecture & Data Contracts

## Module Flow (`DESCRIPTION` `Collate` Order)

1. **Metadata, data docs, palettes, globals, utilities**: `cascade-package.R` ->
   `data.R` -> `colors.R` -> `globals.R` -> `table_utils.R`
   (`as_numeric_clean()`, `validate_scalar_numeric()`, `validate_time_window()`,
   `validate_signal_params()`, `dt_left_join()`/`dt_inner_join()`,
   `encode_smiles()`, `molinfo()`, `strip_pipe_alternatives()`).
2. **I/O & caching (`load.R`)**:
   - `fetch_lotus_file()` wraps Zenodo LOTUS snapshot retrieval shared by
     `generate_tables.R` and `generate_ids.R`.
   - `fread_gz()` caches decompressed `.csv.gz`/`.tsv.gz` tables under
     `tempdir()` using file path, size, and `mtime` in `.cascade_env`; unlinks
     corrupt temp files on read failure.
   - `get_zenodo_file()` caches Zenodo snapshots under
     `tools::R_user_dir("cascade", "cache")`, keying LOTUS default under
     `"zenodo_lotus_path"` and custom downloads by `<record_id>_<pattern>`.
   - `load_chromatograms()` calls `detect_mzml_chrom_time_units()` and converts
     second-unit chromatogram axes (`UO:0000010`) to minutes.
   - `load_ms_data(polarity = NULL)` supports `"pos"` / `"neg"` scan filtering
     on `hdr$polarity` for polarity-switching `.mzML` files.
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
   - `peaks_xic.R`: `transform_ms()`, `extract_ms_progress()`, `safe_cor()`,
     `compare_peaks()`.
4. **Annotations & hierarchy/plotting**:
   - `acn_correction.R`: quarantined legacy ACN response helpers (`p_acn_i()`,
     `validate_acn_inputs()`, `eval_acn_response()`, `predict_response()`,
     `apply_acn_correction()`).
   - `annotations.R`: `keep_best_candidates()`, `make_confident()`,
     `make_other()`, `no_other()`, `make_no_stereo()`,
     `make_chromatographiable()`, `organism_matches()`,
     `prioritize_by_taxonomy()`, `prepare_comparison()`.
   - `hierarchy.R`: `empty_final_table()`, `empty_literature_hierarchy()`,
     `normalize_hierarchy_input()`, `prepare_hierarchy()`,
     `weight_hierarchy_records()`, `collapse_hierarchy_overflow()`,
     `rollup_hierarchy_tree()`, `prepare_literature_hierarchy()`,
     `hierarchies_progress()`, `hierarchies_grouped_progress()`.
   - `hierarchy_plots.R`: `fct_reorder2_base()`, `lookup_microshade()`,
     `theme_pseudochromatogram()`, `add_hierarchy_trace()`, `prepare_plot()`,
     `normalize_plot2_classes()`, `assign_taxonomic_tiers()`,
     `prepare_plot_2()`, `normalize_pseudo_plot_data()`,
     `build_pseudochromatogram_plot()`, `plot_histograms_*()`,
     `plot_results_1()`, `plot_results_2()`, `treemaps_progress()`.
   - `query_wikidata.R` & `wikidata_tables.R`: `query_wikidata()`,
     `queries_progress()`, `wiki_progress()`, `tables_progress()`,
     `format_gt()`.
5. **Exported workflows**:
   - `check_chromatograms_alignment.R`
   - `check_peaks_integration.R`
   - `process_compare_peaks.R`
   - `generate_pseudochromatograms.R` (`build_pseudo_hierarchies()`)
   - `generate_tables.R` (`prepare_table_inputs()`, `consolidate_peaks_nms()`,
     `enrich_tables_with_lotus()`, `build_and_export_tables()`)
   - `query_wikidata.R` / `taxon_name_to_qid.R` / `generate_ids.R`
     (`load_lotus_classified()`, `resolve_taxa_qids()`,
     `build_ids_hierarchies()`, `build_ids_outputs()`)
   - `prepare_tima_annotations.R` (`eval_tima_candidate_filter()`,
     `split_pipe_column()`, `expand_pipe_column()`, `select_pipe_candidates()`,
     `filter_tima_piped_candidates()`, `filter_tima_candidates()`) /
     `plot_tima.R`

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
- **Mode forwarding & multi-mode joins**: `generate_pseudochromatograms()`
  forwards `mode` (`"pos"` / `"neg"`) into `load_annotations()`;
  `generate_tables()` accepts `file_positive`, `file_negative`, or both, plus
  `annotations` and optional `annotations_negative`, joining on
  `(feature_id, mode)` and deduplicating via `rt_tolerance` NMS before exporting
  TSV (despite parameter `export_csv`).
- **`prepare_tima_annotations()` & `plot_tima()`**: unnamed annotation lists get
  integer names before appending `"_pred"`, accept `data.frame` entries, and
  `plot_tima()` merges multiple annotation tables with `rbindlist()`.
