# cascade (development version)

## Breaking changes

- `sd_max` is now in seconds instead of grid samples. At the default 1 Hz grid
  the two are equal, so default results are unchanged; with
  `improve_signal = FALSE` or the `"original"` stage (native detector sampling)
  real peaks are no longer discarded.
- The `"original"` stage is cropped to `[time_min, time_max]` like the other
  stages.
- `generate_tables()` gains `min_similarity_filter = 0.8`: a feature annotates
  its peak only when its XIC correlates with it. Peaks without such a feature
  are left out; previously each peak took its best-scored annotation whatever
  the correlation.
- Chemical classes are no longer truncated to the first alternative: a
  multi-class label (`"A or B"`) is kept whole.
- A feature whose top rank is shared by different structures is labeled
  `"notConfident"`; previously the first of the tied candidates was reported as
  the annotation.
- Treemaps, sunburst charts, and the bars of `generate_pseudochromatograms()`
  split each peak's area across all of its correlated features before dropping
  those without a confident annotation, so a confident feature no longer takes
  the whole peak. Features missing from `annotations` retain `species` so
  sunburst charts split peak areas like treemaps and bars, superclass collapsing
  into `"Other"` now runs after peak-area splitting so all views agree on the
  top four superclasses without duplicate `"Other"` children, and minor
  unique-structure views sum `feature_area` per `(peak_id, inchikey_2D, name)`
  only when `!is.na(peak_id)` while keeping features outside any detector peak
  separate at their own retention times, and minor views rank and collapse
  superclasses by `feature_area` instead of `peak_area`. Minor views exclude
  features already assigned to a major peak and collapse features overlapping
  multiple detector peaks to their best-correlating peak so each MS feature is
  counted once.
- `comparison_score` counts scans below `intensity_threshold` as zero. They were
  dropped and the gap bridged by a straight line, so an ion silent at the peak
  apex could still score above 0.9. The detector peak is now interpolated at the
  MS1 scan times, scans keep their position in the peak window, and fewer than
  three scans score 0 instead of a perfect 1.
- `feature_area` is the area in the analyzed file (mzmine column
  `datafile:<name>:area`, now required) instead of the row-level `area`, which
  is aggregated over all files of the feature list.
- `process_compare_peaks()` stops when a file holds MS1 scans of both polarities
  and `polarity` is not set; the two were previously mixed in one ion
  chromatogram.
- `check_peaks_integration()` no longer accepts `intensity_threshold`; it was
  ignored.
- `cascade_features_informed` and `cascade_features_not_informed` are
  regenerated accordingly. Of the 4,078 peak-feature pairs, 439 now reach a
  `comparison_score` of 0.8 (489 before).
- `generate_pseudochromatograms()` prioritizes features reported in the studied
  species or genus after applying `min_similarity_filter` instead of before. A
  poorly correlated match no longer displaces the correlated features of a peak
  and removes the peak from the major views. `min_similarity_prefilter` now only
  has an effect when set above `min_similarity_filter`.

## New features

- `generate_pseudochromatograms()` gains `taxonomic_tiers`, the biological score
  bounds of the "Already reported in" tiers, for TIMA runs with non-default
  weights.

- `generate_pseudochromatograms()` no longer accepts `shift`; it was ignored.

## Bug fixes

- Concatenated gzip tables are read in full when the system `gzip` command can
  verify their integrity.
- Zenodo downloads match the whole filename suffix and use the content URL.
  Empty downloads and failed writes now raise an error.
- Treemaps, sunburst charts, and bars now give the same areas. Not-confident
  features of a peak counted as one in the hierarchies, and the sunburst charts
  also merged features sharing a structure, or whole peaks within 0.1 min, so
  the remaining classes were over- or under-weighted.
- The major "unique structures" pseudochromatograms sum the shares of all
  features of a structure; they previously showed the share of one feature only.
- `generate_tables()` no longer lists a structure, organism, or reference for a
  `"notConfident"` annotation, and such an annotation represents a peak only
  when no confident one is available.
- `prepare_tima_annotations()` labels a feature `"notConfident"` when different
  structures tie at the top rank among the candidates left by the filters; it
  previously reported the first one. Ties are also detected in tables with one
  row per candidate.
- `generate_ids()` reads empty LOTUS fields as missing. Unclassified structures
  were shown under a blank pathway and counted twice.
- The taxonomic occurrence pseudochromatograms show their "Already reported in"
  legend again.
- A truncated or corrupt `.gz` input (for example an interrupted copy of the
  LOTUS snapshot) is now an error; it was previously read as a shorter table
  without any message.
- `generate_ids(no_stereo = TRUE)` now counts stereoisomers of one 2D structure
  once even when they are reported in different references; the count previously
  depended on row order. Structures without a 2D SMILES are no longer merged
  into one.
- `predict_response()` (used by `correct_acn = TRUE`) now returns `NA_real_`
  with a warning wherever `2 * p1 + p2 <= 0`, where the inverse model would make
  the corrected response decrease with peak area. With the default coefficients
  this covers every ACN below about 71%, so most CAD peaks get `NA` areas when
  `correct_acn = TRUE`; previously they got reversed values.
- Replacing a compressed input with another file of the same size and
  modification time no longer returns stale rows. Temporary decompressed copies
  are removed after each read.
- Built named fill palettes deterministically in `plot_histograms_confident()`,
  `plot_histograms_taxo()`, and `plot_histograms_litt()`, included `sample` and
  `mode` in `prepare_plot_2()` deduplication and peak-area splitting, selected
  level-2 hierarchy rows structurally, switched `assign_microshade_colors()`
  overflow fallback to `grDevices::hcl.colors()`, and replaced `xlim()` with
  `coord_cartesian(xlim = ...)` in `theme_pseudochromatogram()`.
- Coerced `structure_exact_mass` and `structure_xlogp` via `as_numeric_clean()`
  in `make_chromatographiable()`, guarded short/`NA` peak vectors in
  `find_peaks_1d()` and `fit_single_peak()`, and guarded non-finite `rtime` in
  `peaks_progress()` and `process_alignment_trace()`.
- Interpolated peak apex marker y-positions onto the plotted chromatogram trace
  in `check_peaks_integration()` while retaining fitted peak heights in hover
  text.
- Validated Wikidata QIDs and integer strings in `queries_progress()`, gated
  `query_wikidata()` CSV-to-TSV retries to format/parse errors, restricted the
  legacy character-`timeout` shim to MIME-like values, and unescaped standard
  TSV escape sequences in a single pass.
- Respected explicit `file_negative` inputs when `show_example = TRUE` in
  `generate_tables()`, short-circuited empty `enrich_tables_with_lotus()`
  tables, filtered LOTUS by target InChIKeys before `unique()`, and fixed
  trailing-pipe handling in `split_pipe_column()`.
- `process_compare_peaks()` accepts `export_dir = NULL` and no longer modifies
  its inputs.
- `find_peaks_1d()` fixes the 1-sample early extremum and valley bound offset
  (`+1L`) and guards short vectors (`< 3` samples).
- `preprocess_peaks()` applies `shift` to the feature-to-peak overlap join
  (`[rt_min + shift, rt_max + shift]`) to match the MS1 XIC window and
  `check_chromatograms_alignment()`. `cascade_features_informed` (`4,078` rows)
  and `cascade_features_not_informed` (`667` rows) were regenerated with
  `data-raw/regenerate_example_tables.R`.
- `noise_threshold` in `check_peaks_integration()` now discards apexes at or
  below the threshold; it was previously ignored. Example outputs are unchanged.
- `fit = "raw"` reports FWHM from interpolated half-height crossings,
  `sd = FWHM / (2 sqrt(2 ln 2))`, and the window maximum as height. It
  previously reported the peak base width as `sd`, so `sd_max` removed most raw
  peaks.
- A peak window containing one point integrates to `0`.
- With `show_example = TRUE`, informed and not-informed feature tables are
  always the bundled datasets, not files found under the working directory.
- Features outside peaks keep `integral` equal to their default area instead of
  `NA`.
- The taxonomic prioritization matches a candidate organism to the studied
  species only by exact name or genus; substring matches such as `"Aster"` in
  `"Asteriscus maritimus"` no longer count.
- LOTUS structures listed twice (classified and unclassified) join once.
- `taxon_name_to_qid()` escapes backslashes in SPARQL string literals.
- `query_wikidata()` preserves sub-second timeouts in milliseconds and rejects
  empty or JSON error payloads cleanly with rate-limit diagnostics.
- `prepare_hierarchy()` now uses a deterministic 4-stage tree builder that
  attributes each CAD peak area once per peak and splits it equally across
  correlated features, folds overflow pathways (> 10) and superclasses (> 4)
  into `"Other"` with alphabetical tie-breaking, and preserves exact
  `branchvalues = "total"` parent-child sums (`1` when `rescale = TRUE`).
- `predict_response()` adds `acn_bounds = c(0, 100)` and
  `allow_extrapolation = FALSE` domain guards, evaluates in log space to avoid
  silent `NaN` or `Inf`, and warns near the ~70.9% acetonitrile calibration
  pole.
- `prepare_tima_annotations()` applies spectral and score filters before rank-1
  candidate selection, combines `min_matched_peaks_absolute` and
  `min_matched_peaks_percentage` with `AND` when both exceed `0`, and passes
  `"TIMA MS1"` library rows through MS2 peak-count filters explicitly.
- Wikidata SPARQL queries exclude deprecated-rank `P703` statements, treat DOIs
  and publication dates as `OPTIONAL` for unbounded date ranges (`start = "0"`,
  `end = "9999"`), and order homonym taxon QIDs deterministically in
  `taxon_name_to_qid()` and `generate_ids()`.
- `generate_tables()` accepts `annotations_negative = NULL`, keys annotation
  joins on `(feature_id, mode)` to prevent positive/negative ID collisions,
  exposes `rt_tolerance = 0.05` for non-maximum suppression, and aggregates
  distinct peak areas without averaging across unrelated peaks.
- `load_chromatograms()` converts `.mzML` chromatogram retention times from
  seconds (`UO:0000010`) to minutes automatically, `load_ms_data()` supports
  `polarity = c("pos", "neg")` scan filtering, and `get_zenodo_file()` caches
  downloads in `tools::R_user_dir("cascade", "cache")` keyed by
  `<record_id>_<pattern>`.
- `extract_ms_progress()` vectorizes MS1 XIC integration via prefix sums, and
  `cascade_palettes` now contains only the three active palettes (`microshades`,
  `microshades_grey`, `microshades_colors`).
- `generate_ids()` filters single-word family names ending in `"ae"` while
  retaining species binomials whose epithet ends in `"ae"`.
- Signal sharpening (`improve_signal()`, `signal_sharpening()`) validates
  numeric inputs (`sigma`, `k2`, `k4`, `frequency`, `resample`,
  `smoothing_width`) and replaces internal warning/error suppression with
  explicit validation.

# cascade 0.0.0.9003

## Bug Fixes & Stability

- **Signal preprocessing and grid alignment (`R/signal.R`, `R/peaks.R`)**:
  - Updated `runmean_center()` to ignore `NA` values across rolling windows and
    handle interior `NA`s without zeroing surrounding signal.
  - Restricted `improve_signal()` interpolation grids to finite input bounds,
    returning an empty table when fewer than five points are present.
  - Resolved `.mzML` detectors by name in `extract_chromatogram()` before index
    fallback and added explicit validation in `check_peaks_integration()`,
    `process_compare_peaks()`, and `generate_pseudochromatograms()`.
  - Normalized retention-time `shift` handling so workflow callers apply `shift`
    once during peak preparation rather than double-shifting traces.
  - Added zero-variance and zero-range guards in `compare_peaks()`,
    `join_peaks()`, `normalize_chromato()`, and
    `normalize_chromatograms_list()`, and removed dead `closest_idx()`.
- **Workflows, tables, and caches (`R/annotations.R`, `R/generate_tables.R`,
  `R/generate_pseudochromatograms.R`, `R/load.R`,
  `R/prepare_tima_annotations.R`, `R/plot_tima.R`)**:
  - Forwarded `mode` to `load_annotations()` in `generate_pseudochromatograms()`
    and copied bundled example data before mutating columns.
  - Preserved negative-mode feature columns in `generate_tables()`, required at
    least one input file when `show_example = FALSE`, read LOTUS gzipped tables
    as character to avoid `melt()` coercion warnings, filtered `NA`/empty DOIs,
    and added literal matching (`fixed = TRUE`) in `prepare_comparison()`.
  - Fixed unnamed `annotations` labels (`"1_pred"` instead of `"NA_pred"`),
    `NULL` validation, `data.frame` inputs, and multi-sample binding in
    `prepare_tima_annotations()` and `plot_tima()`.
  - Included file size and modification time in `fread_gz()` cache keys, keyed
    non-LOTUS Zenodo downloads separately, and guarded `.onAttach()` citation
    lookup during source loading.
- **Wikidata SPARQL & example scripts (`R/query_wikidata.R`, `R/generate_ids.R`,
  `inst/scripts/`)**:
  - Fixed TSV quote parsing and `\"` unescaping, stripped leading `?` headers on
    0-row TSV responses, avoided duplicate SMILES URL-encoding via shared
    `encode_smiles()`, and added QID guards in `generate_ids()`.
  - Fixed misspelled filenames in `inst/scripts/`, removed commented dead code,
    directed outputs to `tempdir()`, and guarded live network calls in
    non-interactive runs.
- **Offline test isolation & static checks (`inst/tinytest/`, `.github/`)**:
  - Isolated all unit and workflow tests offline with temporary cache/working
    directories and mocked curl fixtures.
  - Added repository `.lintr`, enabled `spelling` errors and `codecov`
    enforcement, and repaired GitHub Actions workflows and package metadata.

## Mathematical & Algorithmic Improvements

- **Conjugate-symmetric Butterworth FFT low-pass filtering (`filter_fft()`)**:
  Replaced the asymmetric rectangular frequency-domain cutoff with a
  reflection-padded, conjugate-symmetric 4th-order Butterworth low-pass filter,
  reducing Gibbs phenomenon ringing and eliminating periodic boundary
  wrap-around artifacts.
- **Zero-phase derivative peak sharpening (`signal_sharpening()`,
  `runmean_symmetric()`, `improve_signal()`)**: Replaced the one-sided
  even-window moving average and offset finite-difference index slicing with
  zero-phase forward-backward smoothing and time-aligned centered 2nd and 4th
  derivatives on the interior grid `3:(n - 2)`, eliminating peak asymmetry
  distortion and retention time shift.
- **Automated cross-detector retention time shift estimation
  (`estimate_rt_shift()`, `check_chromatograms_alignment()`)**: Added sub-scan
  lag estimation via FFT cross-correlation (`cad_shift = "auto"` / `NULL` and
  `pda_shift = "auto"` / `NULL`).
- **Lan & Jorgenson EGH and Gaussian nonlinear least-squares peak fitting
  (`get_peaks()`)**: Implemented sub-grid half-height crossing interpolation,
  analytical Exponential-Gaussian Hybrid (EGH) parameter initialization
  ($\sigma$, $\tau$), bounded nonlinear least-squares refinement
  (`stats::nlminb()`), exact EGH $\text{FWHM}$ calculation, and trapezoidal area
  integration.
- **Trapezoidal peak integration and baseline clamping (`join_peaks()`,
  `trapz_integral()`, `preprocess_chromatograms()`)**: Replaced raw intensity
  summation with trapezoidal numerical quadrature over retention time and
  clamped negative baseline excursions to prevent global baseline inflation.
- **Window-preserving interpolated XIC-to-peak correlation
  (`normalize_chromato()`, `prepare_peaks()`, `transform_ms()`,
  `extract_ms_progress()`, `compare_peaks()`)**: Preserved physical peak
  retention-time window coordinates, recorded silent centroided MS1 scans as
  zero intensity rather than `NA`, and replaced nearest-neighbor snapping with
  continuous linear interpolation across the shared peak window.
- **Confidence-ordered 1D non-maximum suppression (`generate_tables()`)**:
  Replaced sequential lag-difference filtering (which dropped the
  earliest-eluting peak and suffered from chaining) with greedy 1D non-maximum
  suppression ordered by descending annotation confidence (`score_final`) and
  peak area within a `0.05` min retention-time radius.

# cascade 0.0.0.9002

## Architecture & Performance Overhaul

- Reduced external package dependencies from 17 to 7 (`baseline`, `curl`,
  `data.table`, `ggplot2`, `gt`, `mzR`, `plotly`), removing `BiocParallel`,
  `caTools`, `forcats`, `htmltools`, `httr2`, `MSnbase`, `purrr`, `R.utils`,
  `tidytable`, and `tima`.
- Consolidated 66 fragmented `R/*.R` files into 20 cohesive modules with
  explicit `Collate` ordering and full Roxygen2 documentation.
- Rewrote all tabular pipelines in idiomatic `data.table` (`fread()`,
  `fwrite()`, `foverlaps()`, `rbindlist()`, `melt()`, `dcast()`) and base R
  vectorization.
- Replaced `MSnbase::chromatogram()` with a vectorized `S4` MS1 scan extractor
  (`extract_ms_peak()`, `extract_ms_progress()`) that parses and binary-searches
  MS1 scans across all features simultaneously.
- Replaced `caTools::runmean()` with a fast base-R centered moving average
  (`runmean_center()`) and `MSnbase::closest()` with a vectorized binary-search
  matcher (`closest_idx()`).

## Completed In-Progress Functions & Palettes

- **Acetonitrile gradient response correction (`p_acn_i()`,
  `predict_response()`)**: Vectorized both functions in `R/annotations.R` and
  wired them into `prepare_comparison()` and `generate_pseudochromatograms()`
  via `correct_acn = FALSE`, `acn_time = 30.5`, and `dvol = 0.5`.
- **Signal-based sunburst plots (`plot_results_2()`)**: Completed in
  `R/hierarchy.R` using `data.table` and wired into
  `generate_pseudochromatograms()`, returning `plots_2`
  (`sunburst_signal_based_duo` and `sunburst_conf_signal_based_duo`) alongside
  `plots_1` and `treemaps`.
- **Interactive Wikidata/LOTUS `gt` tables (`format_gt()`)**: Completed in
  `R/query_wikidata.R` without requiring `htmltools` and wired into
  `generate_ids()` via `format_tables = FALSE` (returning `tables` alongside
  `plots`, `treemaps`, and `sunbursts`).
- **Titled treemaps and sunbursts (`treemaps_progress()`)**: Completed in
  `R/hierarchy.R` with explicit `tables` argument passing to display unique
  structure counts in plot titles, and wired into `generate_ids()` via
  `show_title = FALSE`.
- **Color palettes (`R/colors.R`)**: Preserved all qualitative and sequential
  color palettes (`microshades`, `microshades_grey`, `microshades_colors`,
  `paired`, `minibits`, `tableau20`, `discrete_rainbow_14`,
  `discrete_rainbow_23`, `elife`, `green_4`, `blue_4`, `pink_4`, `green_24`,
  `blue_24`, `pink_24`) and bundled them into `cascade_palettes`.

## Retired Prototype Functions

- `plot_histograms()`: Superseded by `plot_histograms_confident()` and
  `plot_histograms_taxo()` (for continuous retention-time pseudochromatograms)
  and `plot_histograms_litt()` (for discrete taxon/sample stacked bar charts).
- `plot_chromatogram()`: Unused 15-line `plotly` scratch wrapper expecting a
  non-standard `time` column (`cascade` uses `rtime`); superseded by
  `check_chromatograms_alignment()` and `plot_peak_detection()`.
- `prehistograms_progress()` and `histograms_progress()`: Trivial 1-line `map()`
  wrappers around `prepare_plot()` and `plot_histograms()`, replaced by direct
  `lapply()` calls in `generate_ids()` and `plot_tima()`.
- `save_histograms_progress()` and `save_treemaps_progress()`: Referenced
  external global pipeline variables (`paths`, `dimensions`, `size`) not present
  in the package and relied on deprecated `plotly::save_image()`.

## Ontology & Metadata

- Verified and standardized all EDAM ontology terms (`topic_3172`, `topic_0154`,
  `topic_3370`, `topic_2258`, `topic_0780`, `topic_0637`, `topic_0092`,
  `operation_3803`, `operation_3214`, `operation_3801`, `operation_3215`,
  `operation_3628`, `operation_3799`, `operation_3203`, `operation_2942`,
  `operation_3460`, `operation_3564`, `operation_0224`, `operation_0337`,
  `data_2536`, `data_0943`, `data_0962`, `data_1086`, `data_1463`, `data_1712`,
  `data_1872`, `format_3244`, `format_3475`, `format_3752`, `format_2331`,
  `format_3790`, `format_1196`, `format_1199`) against official `EDAM.tsv`
  across `DESCRIPTION`, `codemeta.json`, `CITATION.cff`, `inst/CITATION`, and
  `@concept` tags in `R/*.R`.

# cascade 0.0.9001

- Adapt to `tima` updates
- Added helper functions to visualize
  [TIMA](https://taxonomicallyinformedannotation.github.io/tima/) results
- Switched documentation from `pkgdown` to `altdoc`
- Updated minimal R version to `4.4.0` (and related Bioconductor dependencies)

# cascade 0.0.9000

- Initial version.
