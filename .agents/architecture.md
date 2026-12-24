# Architecture and Contracts

## Pipeline

Files load in `DESCRIPTION` `Collate` order; each stage only uses earlier ones.

1. `load.R`: mzML chromatograms and MS1, mzmine features, TIMA annotations,
   Zenodo/LOTUS downloads (cached under
   `tools::R_user_dir("cascade", "cache")`).
2. `signal.R`, `chromatograms.R`: FFT low-pass, derivative sharpening, baseline.
   Every stage (`original`, `improved`, `baselined`) is cropped to
   `[time_min, time_max]`.
3. `get_peaks.R`, `peaks.R`: peak detection, EGH/Gaussian fit, trapezoid areas.
4. `peaks_xic.R`: MS1 XIC per feature, Pearson correlation with the detector
   peak (`comparison_score`).
5. `annotations.R`: one candidate per feature, confidence labels, taxonomy.
6. `hierarchy.R`, `plot_*.R`, `generate_*.R`: treemaps, pseudochromatograms,
   tables, Wikidata/LOTUS literature views.

## Contracts

- **Units.** Retention times are minutes everywhere; `sd_max` is seconds.
  `peaks_progress()` converts it to grid samples for `get_peaks(sd.max = )`.
- **`shift` is applied once.** Workflows pass `shift = 0` to
  `preprocess_chromatograms()`; `preprocess_peaks()` adds it to the feature
  overlap and XIC windows (`[rt_min + shift, rt_max + shift]`).
- **XIC correlation.** Scans where the ion is silent or below
  `intensity_threshold` are zeros, never dropped; the detector peak is
  interpolated at the MS1 scan times.
- **Area split.** A peak's area is divided equally among all of its correlated
  features, then unannotated or non-confident ones are dropped
  (`weight_hierarchy_records()`, `prepare_plot_2()`). Filtering before the split
  hands a whole peak to whichever feature survives.
- **Taxonomy last.** `prepare_comparison()` prioritizes by species or genus only
  among features reaching `min_similarity_filter`; the other order loses peaks.
- **Confidence.** `"notConfident"` means `score_final` below `min_confidence`,
  or different structures tied at the top rank. `"A or B"` class labels are kept
  whole.
- **Tables.** `generate_tables()` only lets a feature annotate a peak when
  `comparison_score >= min_similarity_filter`; rows join on
  `(feature_id, mode)`.
- **Argument names.** `process_compare_peaks(type = )` and
  `check_peaks_integration(chromatogram = )` name the same stage choice
  differently on purpose (published interface).
