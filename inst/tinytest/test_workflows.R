library(tinytest)
library(cascade)

add_chromato_line <- utils::getFromNamespace("add_chromato_line", "cascade")
check_chromatograms <- utils::getFromNamespace("check_chromatograms", "cascade")

df_tr <- data.frame(rtime = c(1, 2, 4), intensity = c(10, 50, 25))
p_base <- plotly::plot_ly()
p_neg <- add_chromato_line(
  p_base,
  chromato = df_tr,
  shift = 0,
  normalize_time = FALSE,
  name = "neg_trace",
  color = "#000000",
  polarity = "neg"
)
expect_inherits(p_neg, "plotly")

expect_error(
  check_chromatograms(
    chromatograms = "invalid_key",
    chromatograms_list = list()
  ),
  pattern = "chromatograms must be in"
)
expect_error(
  check_chromatograms(
    chromatograms = "cad_pos",
    chromatograms_list = list(),
    type = "raw"
  ),
  pattern = "type must be one of"
)

p_all_neg <- check_chromatograms(
  chromatograms = c("bpi_neg", "cad_neg", "pda_neg"),
  chromatograms_list = list(
    chromatogram_bpi_neg_baselined = df_tr,
    chromatogram_cad_neg_baselined = df_tr,
    chromatogram_pda_neg_baselined = df_tr
  ),
  normalize_time = TRUE,
  type = "baselined"
)
expect_inherits(p_all_neg, "plotly")

p_raw_time <- check_chromatograms(
  chromatograms = "bpi_pos",
  chromatograms_list = list(chromatogram_bpi_pos_baselined = df_tr),
  normalize_time = FALSE,
  type = "baselined"
)
expect_inherits(p_raw_time, "plotly")

# check_chromatograms_alignment (auto shift, neg-only, no-BPI, file paths)
local({
  ca_ns <- asNamespace("cascade")
  orig_load_chrom <- get("load_chromatograms", envir = ca_ns)
  unlockBinding("load_chromatograms", ca_ns)
  on.exit(
    {
      assign("load_chromatograms", orig_load_chrom, envir = ca_ns)
      lockBinding("load_chromatograms", ca_ns)
    },
    add = TRUE
  )
  t_g <- seq(0.5, 2.0, by = 0.02)
  mock_chroms <- list(
    bpi = data.frame(
      rtime = t_g,
      intensity = 10 + 100 * exp(-((t_g - 1.2)^2) / 0.01)
    ),
    pda = data.frame(
      rtime = t_g - 0.02,
      intensity = 5 + 80 * exp(-((t_g - 1.2)^2) / 0.01)
    ),
    cad = data.frame(
      rtime = t_g - 0.04,
      intensity = 2 + 90 * exp(-((t_g - 1.2)^2) / 0.01)
    )
  )
  make_const_fn <- function(val) {
    force(val)
    function(...) val
  }
  assign(
    "load_chromatograms",
    make_const_fn(mock_chroms),
    envir = ca_ns
  )

  # 1. Pos + neg with cad_shift = "auto", pda_shift = "auto" and file paths
  p_auto_pos <- check_chromatograms_alignment(
    file_positive = "pos.mzML",
    file_negative = "neg.mzML",
    show_example = FALSE,
    improve_signal = FALSE,
    baseline_method = "als",
    cad_shift = "auto",
    pda_shift = "auto"
  )
  expect_inherits(p_auto_pos, "plotly")

  # 2. Negative-only chromatograms with cad_shift = "auto", pda_shift = "auto"
  p_auto_neg <- check_chromatograms_alignment(
    file_negative = "neg.mzML",
    chromatograms = c("bpi_neg", "cad_neg", "pda_neg"),
    show_example = FALSE,
    improve_signal = FALSE,
    baseline_method = "als",
    cad_shift = "auto",
    pda_shift = "auto"
  )
  expect_inherits(p_auto_neg, "plotly")

  # 3. No BPI selected -> ref_bpi is NULL -> fallback shift 0
  p_auto_nobpi <- check_chromatograms_alignment(
    file_positive = "pos.mzML",
    chromatograms = "cad_pos",
    show_example = FALSE,
    improve_signal = FALSE,
    baseline_method = "als",
    cad_shift = "auto",
    pda_shift = "auto"
  )
  expect_inherits(p_auto_nobpi, "plotly")
})

# Package startup message (.onAttach)
on_attach <- utils::getFromNamespace(".onAttach", "cascade")
expect_silent(
  suppressPackageStartupMessages(on_attach("/nonexistent/lib", "cascade"))
)

local({
  ann_tmp <- tempfile(fileext = ".tsv")
  on.exit(unlink(ann_tmp), add = TRUE)
  ann_df <- data.table::data.table(
    feature_id = 1L,
    feature_mz = 300.1,
    feature_rt = 5.0,
    candidate_structure_smiles_no_stereo = "C=C",
    candidate_structure_inchikey_connectivity_layer = "IK1",
    candidate_structure_molecular_formula = "C2H4",
    candidate_count_similarity_peaks_matched = 5L,
    candidate_score_similarity = 0.9,
    score_initial = 0.9,
    score_biological = 0.8,
    score_chemical = 0.8,
    score_final = 0.85,
    candidate_structure_organism_occurrence_closest = "Swertia",
    feature_pred_tax_npc_01pat_val = "Terpenoids",
    feature_pred_tax_npc_02sup_val = "Mono",
    feature_pred_tax_npc_03cla_val = "Iridoids",
    feature_pred_tax_npc_01pat_score = 0.9,
    feature_pred_tax_npc_02sup_score = 0.9,
    feature_pred_tax_npc_03cla_score = 0.9,
    candidate_structure_tax_npc_01pat = "Terpenoids",
    candidate_structure_tax_npc_02sup = "Monoterpenoids",
    candidate_structure_tax_npc_03cla = "Secoiridoids",
    feature_spectrum_peaks = 6L,
    candidate_library = "gnps"
  )
  data.table::fwrite(ann_df, ann_tmp, sep = "\t")
  # Unnamed character vector triggers sequential integer names
  tima_unnamed <- prepare_tima_annotations(
    annotations = ann_tmp,
    show_example = FALSE
  )
  expect_identical(names(tima_unnamed), "1")
  expect_identical(nrow(tima_unnamed[["1"]]), 1L)

  # Unnamed + predicted_classes = TRUE must yield "1_pred", not NA
  tima_pred <- prepare_tima_annotations(
    annotations = ann_tmp,
    predicted_classes = TRUE,
    show_example = FALSE
  )
  expect_identical(names(tima_pred), "1_pred")

  # Missing annotations with show_example = FALSE must error cleanly
  expect_error(
    prepare_tima_annotations(annotations = NULL, show_example = FALSE),
    pattern = "'annotations' must be provided"
  )

  # plot_tima() combines multiple tables and rejects empty input
  expect_error(
    plot_tima(list()),
    pattern = "at least one annotation table"
  )
  multi_tables <- c(tima_unnamed, tima_pred)
  pt_multi <- plot_tima(multi_tables)
  expect_inherits(pt_multi$histogram, "ggplot")
  expect_inherits(pt_multi$treemap, "plotly")
  expect_inherits(pt_multi$sunburst, "plotly")
  expect_identical(
    length(unique(pt_multi$histogram$data$sample)),
    2L
  )

  # Pipe-delimited candidate filtering regressions:
  # 1) Pipe-delimited feature where rank-1 fails score_initial and rank-2 passes
  #    must promote rank-2 instead of dropping the feature.
  # 2) min_matched_peaks_absolute and min_matched_peaks_percentage use AND.
  # 3) TIMA MS1 passes MS2 peak-count filters and is dropped only when excluded
  #    from libraries.
  d5_pipe_df <- data.table::data.table(
    feature_id = c(1L, 2L, 3L, 4L),
    feature_mz = c(300.1, 400.2, 500.3, 600.4),
    feature_rt = c(5.0, 6.0, 7.0, 8.0),
    candidate_structure_smiles_no_stereo = c("C=C|C=O", "CCC", "CCCC", "CCO"),
    candidate_structure_inchikey_connectivity_layer = c(
      "IK1|IK2",
      "IK3",
      "IK4",
      "IK5"
    ),
    candidate_structure_molecular_formula = c(
      "C2H4|CH2O",
      "C3H8",
      "C4H10",
      "C2H6O"
    ),
    candidate_count_similarity_peaks_matched = c(
      "2|6",
      "6",
      "2",
      NA_character_
    ),
    candidate_score_similarity = c("0.1|0.9", "0.9", "0.9", "0"),
    score_initial = c("0.1|0.9", "0.9", "0.9", "0"),
    score_biological = c("0.9|0.9", "0.9", "0.9", "0.8"),
    score_chemical = c("0.9|0.9", "0.9", "0.9", "0.8"),
    score_final = c("0.95|0.85", "0.8", "0.8", "0.5"),
    rank_final = c("1|2", "1", "1", "1"),
    candidate_structure_organism_occurrence_closest = c(
      "Swertia|Swertia",
      "Swertia",
      "Swertia",
      "Swertia"
    ),
    feature_pred_tax_npc_01pat_val = rep("Terpenoids", 4L),
    feature_pred_tax_npc_02sup_val = rep("Mono", 4L),
    feature_pred_tax_npc_03cla_val = rep("Iridoids", 4L),
    feature_pred_tax_npc_01pat_score = rep(0.9, 4L),
    feature_pred_tax_npc_02sup_score = rep(0.9, 4L),
    feature_pred_tax_npc_03cla_score = rep(0.9, 4L),
    candidate_structure_tax_npc_01pat = c(
      "Alkaloids|Terpenoids",
      "Terpenoids",
      "Terpenoids",
      "Shikimates"
    ),
    candidate_structure_tax_npc_02sup = c(
      "Indole|Mono",
      "Mono",
      "Mono",
      "Flavonoids"
    ),
    candidate_structure_tax_npc_03cla = c(
      "Simple|Iridoids",
      "Iridoids",
      "Iridoids",
      "Flavones"
    ),
    feature_spectrum_peaks = c(10L, 100L, 4L, NA_integer_),
    candidate_library = c("gnps|gnps", "gnps", "gnps", "TIMA MS1")
  )
  # Feature 1: cand 1 (s_init=0.1, matched=2) fails; cand 2 (0.9, 6/10) passes
  # Feature 2: 6/100=0.06 (passes abs>=6, fails pct>=0.5)
  # Feature 3: 2/4=0.5 (fails abs>=6, passes pct>=0.5)
  # Feature 4: TIMA MS1 with NA peaks & s_init=0 -> passes MS2 peak filters
  d5_res <- prepare_tima_annotations(
    annotations = list(test = d5_pipe_df),
    min_score_initial = 0.0,
    min_matched_peaks_absolute = 6L,
    min_matched_peaks_percentage = 0.5,
    min_peaks = 3L,
    show_example = FALSE
  )$test
  expect_identical(sort(as.integer(d5_res$feature_id)), c(1L, 4L))
  expect_identical(d5_res[feature_id == "1"]$smiles_2D, "C=O")
  expect_identical(d5_res[feature_id == "1"]$best_candidate_1, "Terpenoids")

  # With min_matched_peaks_absolute = 0L, min_matched_peaks_percentage applies
  d5_pct_only <- prepare_tima_annotations(
    annotations = list(test = d5_pipe_df),
    min_matched_peaks_absolute = 0L,
    min_matched_peaks_percentage = 0.5,
    min_peaks = 3L,
    show_example = FALSE
  )$test
  expect_identical(sort(as.integer(d5_pct_only$feature_id)), c(1L, 3L, 4L))

  # Excluding "TIMA MS1" drops feature 4
  d5_no_ms1 <- prepare_tima_annotations(
    annotations = list(test = d5_pipe_df),
    min_matched_peaks_absolute = 6L,
    min_matched_peaks_percentage = 0.5,
    libraries = "gnps",
    show_example = FALSE
  )$test
  expect_identical(as.integer(d5_no_ms1$feature_id), 1L)

  # Row-expanded multi-candidate feature: rank-1 fails, rank-2 passes
  d5_rows <- data.table::data.table(
    feature_id = c(10L, 10L),
    feature_mz = c(300.1, 300.1),
    feature_rt = c(5.0, 5.0),
    candidate_structure_smiles_no_stereo = c("C=C", "C=O"),
    candidate_structure_inchikey_connectivity_layer = c("IK1", "IK2"),
    candidate_structure_molecular_formula = c("C2H4", "CH2O"),
    candidate_count_similarity_peaks_matched = c(2L, 6L),
    candidate_score_similarity = c(0.1, 0.9),
    score_initial = c(0.1, 0.9),
    score_biological = c(0.9, 0.9),
    score_chemical = c(0.9, 0.9),
    score_final = c(0.95, 0.85),
    rank_final = c(1L, 2L),
    candidate_structure_organism_occurrence_closest = c("Swertia", "Swertia"),
    feature_pred_tax_npc_01pat_val = c("Terpenoids", "Terpenoids"),
    feature_pred_tax_npc_02sup_val = c("Mono", "Mono"),
    feature_pred_tax_npc_03cla_val = c("Iridoids", "Iridoids"),
    feature_pred_tax_npc_01pat_score = c(0.9, 0.9),
    feature_pred_tax_npc_02sup_score = c(0.9, 0.9),
    feature_pred_tax_npc_03cla_score = c(0.9, 0.9),
    candidate_structure_tax_npc_01pat = c("Alkaloids", "Terpenoids"),
    candidate_structure_tax_npc_02sup = c("Indole", "Mono"),
    candidate_structure_tax_npc_03cla = c("Simple", "Iridoids"),
    feature_spectrum_peaks = c(10L, 10L),
    candidate_library = c("gnps", "gnps")
  )
  d5_row_res <- prepare_tima_annotations(
    annotations = list(test = d5_rows),
    min_score_initial = 0.5,
    show_example = FALSE
  )$test
  expect_identical(nrow(d5_row_res), 1L)
  expect_identical(d5_row_res$smiles_2D, "C=O")

  # All rows filtered out returns 0-row data.table cleanly
  d5_empty <- prepare_tima_annotations(
    annotations = list(test = d5_rows),
    min_score_final = 999,
    show_example = FALSE
  )$test
  expect_identical(nrow(d5_empty), 0L)

  # 0-row input data.frame returns 0-row data.table cleanly
  d5_zero <- prepare_tima_annotations(
    annotations = list(test = d5_rows[0L]),
    show_example = FALSE
  )$test
  expect_identical(nrow(d5_zero), 0L)

  # Partially named annotations list assigns positional index to blank names
  partial_res <- prepare_tima_annotations(
    annotations = list(named = d5_rows, d5_rows),
    show_example = FALSE
  )
  expect_identical(names(partial_res), c("named", "2"))

  # Piped table without rank_final, ragged/empty/scalar piped columns, and zero
  # minimum peak count threshold
  d5_no_rk <- data.table::copy(d5_pipe_df)
  d5_no_rk[, rank_final := NULL]
  d5_no_rk[1L, candidate_structure_molecular_formula := "C2H4"]
  d5_no_rk[2L, score_chemical := ""]
  d5_no_rk[3L, candidate_structure_smiles_no_stereo := "C=C|C=O|CCO"]
  d5_no_rk_res <- prepare_tima_annotations(
    annotations = list(test = d5_no_rk),
    min_peaks = 0L,
    show_example = FALSE
  )$test
  expect_identical(sort(as.integer(d5_no_rk_res$feature_id)), c(1L, 3L, 4L))
  expect_identical(
    d5_no_rk_res[feature_id == "1"]$molecular_formula,
    "C2H4"
  )

  # Piped table where all candidates fail score threshold returns 0 rows
  d5_pipe_empty <- prepare_tima_annotations(
    annotations = list(test = d5_pipe_df),
    min_score_final = 999,
    show_example = FALSE
  )$test
  expect_identical(nrow(d5_pipe_empty), 0L)
})

local({
  wf_dir <- tempfile("cascade_wf_")
  dir.create(
    file.path(wf_dir, "data/source/libraries"),
    recursive = TRUE,
    showWarnings = FALSE
  )
  on.exit(unlink(wf_dir, recursive = TRUE), add = TRUE)

  withr::with_dir(wf_dir, {
    # Tiny lotus.csv.gz with non-matching InChIKey to exercise empty match
    lotus_gz <- gzfile("data/source/libraries/lotus.csv.gz", open = "wb")
    writeLines(
      c(
        paste(
          "structure_inchikey",
          "organism_taxonomy_01domain",
          "organism_taxonomy_02kingdom",
          "organism_taxonomy_03phylum",
          "organism_taxonomy_04class",
          "organism_taxonomy_05order",
          "organism_taxonomy_06family",
          "organism_taxonomy_07tribe",
          "organism_taxonomy_08genus",
          "organism_taxonomy_09species",
          "organism_taxonomy_10varietas",
          "reference_doi",
          sep = ","
        ),
        paste(
          "IK1-UHFFFAOYSA-N",
          "Eukaryota",
          "Plantae",
          "Streptophyta",
          "Magnoliopsida",
          "Gentianales",
          "Gentianaceae",
          "Gentianeae",
          "Swertia",
          "Swertia chirayita",
          "NA",
          "NA",
          sep = ","
        ),
        paste(
          "IK1-UHFFFAOYSA-N",
          "Eukaryota",
          "Plantae",
          "Streptophyta",
          "Magnoliopsida",
          "Gentianales",
          "Gentianaceae",
          "Gentianeae",
          "Swertia",
          "Swertia chirayita",
          "NA",
          "10.1000/test",
          sep = ","
        )
      ),
      lotus_gz
    )
    close(lotus_gz)

    pos_tsv <- file.path(wf_dir, "pos.tsv")
    neg_tsv <- file.path(wf_dir, "neg.tsv")
    ann_tsv <- file.path(wf_dir, "ann.tsv")

    data.table::fwrite(
      data.table::data.table(
        sample = c("s1", "s1", "s1", "s1"),
        peak_id = c(1L, 2L, 3L, 4L),
        peak_rt_min = c(1.0, 3.49, 5.0, 3.52),
        peak_rt_apex = c(1.5, 3.50, NA_real_, 3.52),
        peak_rt_max = c(2.0, 3.51, 6.0, 3.53),
        peak_area = c(100, 200, 50, 150),
        feature_id = c(1L, 2L, 1L, 1L),
        feature_rt = c(1.5, 3.50, 1.5, 3.52),
        feature_mz = c(300.1, 400.2, 300.1, 300.1),
        feature_area = c(1000, 2000, 500, 900),
        comparison_score = c(0.95, 0.92, 0.91, 0.90)
      ),
      pos_tsv,
      sep = "\t"
    )
    data.table::fwrite(
      data.table::data.table(
        sample = "s1",
        peak_id = 1L,
        peak_rt_min = 1.0,
        peak_rt_apex = 1.5,
        peak_rt_max = 2.0,
        peak_area = 100,
        feature_id = 1L,
        feature_rt = 1.5,
        feature_mz = 298.1,
        feature_area = 800,
        comparison_score = 0.90
      ),
      neg_tsv,
      sep = "\t"
    )
    data.table::fwrite(
      data.table::data.table(
        feature_id = c(1L, 2L),
        feature_mz = c(300.1, 400.2),
        feature_rt = c(1.5, 3.5),
        candidate_structure_smiles_no_stereo = c("C=C", "C=O"),
        candidate_structure_inchikey_connectivity_layer = c("IK1", "IK2"),
        candidate_structure_molecular_formula = c("C2H4", "CH2O"),
        candidate_count_similarity_peaks_matched = c(5L, 6L),
        candidate_score_similarity = c(0.9, 0.95),
        score_initial = c(0.9, 0.95),
        score_biological = c(0.8, 0.9),
        score_chemical = c(0.8, 0.9),
        score_final = c(0.85, 1.20),
        candidate_structure_organism_occurrence_closest = c(
          "Swertia",
          "Swertia"
        ),
        feature_pred_tax_npc_01pat_val = c("Terpenoids", "Alkaloids"),
        feature_pred_tax_npc_02sup_val = c("Mono", "Indole"),
        feature_pred_tax_npc_03cla_val = c("Iridoids", "Simple"),
        feature_pred_tax_npc_01pat_score = c(0.9, 0.9),
        feature_pred_tax_npc_02sup_score = c(0.9, 0.9),
        feature_pred_tax_npc_03cla_score = c(0.9, 0.9),
        candidate_structure_tax_npc_01pat = c("Terpenoids", "Alkaloids"),
        candidate_structure_tax_npc_02sup = c("Monoterpenoids", "Indole"),
        candidate_structure_tax_npc_03cla = c("Secoiridoids", "Simple")
      ),
      ann_tsv,
      sep = "\t"
    )

    gt_res <- generate_tables(
      annotations = ann_tsv,
      file_positive = pos_tsv,
      file_negative = neg_tsv,
      show_example = FALSE,
      export_csv = FALSE,
      export_html = FALSE
    )
    expect_inherits(gt_res$pretty_table, "gt_tbl")
    expect_equal(
      gt_res$csv_table[["Peak RT [min]"]],
      c(1.5, 3.5),
      tolerance = 1e-12
    )
    expect_identical(as.integer(gt_res$csv_table[["Feature ID"]]), c(1L, 2L))
    expect_inherits(gt_res$csv_table, "data.table")
    expect_identical(nrow(gt_res$csv_table), 2L)
    expect_identical(gt_res$csv_table$`Annotation Score`, c("0.85", ">1.00"))
    expect_identical(
      gt_res$csv_table$`Reference(s)`[
        gt_res$csv_table[["InChIKey no stereo"]] == "IK1"
      ],
      "10.1000/test"
    )
    expect_false(dir.exists("data/processed"))

    # Negative-only generate_tables retains neg rows & error when both NULL
    gt_neg_only <- generate_tables(
      annotations = ann_tsv,
      file_positive = NULL,
      file_negative = neg_tsv,
      show_example = FALSE,
      export_csv = FALSE,
      export_html = FALSE
    )
    expect_identical(nrow(gt_neg_only$csv_table), 1L)
    expect_identical(as.integer(gt_neg_only$csv_table[["Feature ID"]]), 1L)
    expect_error(
      generate_tables(
        annotations = ann_tsv,
        file_positive = NULL,
        file_negative = NULL,
        show_example = FALSE
      ),
      pattern = "At least one of"
    )

    # Multi-mode collision, distinct peak areas, and rt_tolerance
    ann_neg_tsv <- file.path(wf_dir, "ann_neg.tsv")
    pos_mm_tsv <- file.path(wf_dir, "pos_mm.tsv")
    neg_mm_tsv <- file.path(wf_dir, "neg_mm.tsv")
    data.table::fwrite(
      data.table::data.table(
        sample = c("s1", "s1"),
        peak_id = c(1L, 2L),
        peak_rt_min = c(1.0, 2.0),
        peak_rt_apex = c(1.50, 2.50),
        peak_rt_max = c(2.2, 3.0),
        peak_area = c(100, 300),
        feature_id = c(1L, 2L),
        feature_rt = c(1.50, 2.50),
        feature_mz = c(300.1, 400.2),
        feature_area = c(1000, 2000),
        comparison_score = c(0.95, 0.90)
      ),
      pos_mm_tsv,
      sep = "\t"
    )
    data.table::fwrite(
      data.table::data.table(
        sample = c("s1", "s1"),
        peak_id = c(1L, 2L),
        peak_rt_min = c(4.0, 4.4),
        peak_rt_apex = c(4.50, 4.58),
        peak_rt_max = c(5.0, 5.1),
        peak_area = c(200, 400),
        feature_id = c(1L, 3L),
        feature_rt = c(4.50, 4.58),
        feature_mz = c(298.1, 350.1),
        feature_area = c(900, 1200),
        comparison_score = c(0.92, 0.88)
      ),
      neg_mm_tsv,
      sep = "\t"
    )
    data.table::fwrite(
      data.table::data.table(
        feature_id = c(1L, 3L),
        feature_mz = c(298.1, 350.1),
        feature_rt = c(4.50, 4.58),
        candidate_structure_smiles_no_stereo = c("CCC", "CCCC"),
        candidate_structure_inchikey_connectivity_layer = c(
          "IK_NEG1",
          "IK_NEG3"
        ),
        candidate_structure_molecular_formula = c("C3H8", "C4H10"),
        candidate_count_similarity_peaks_matched = c(5L, 5L),
        candidate_score_similarity = c(0.9, 0.85),
        score_initial = c(0.9, 0.85),
        score_biological = c(0.8, 0.8),
        score_chemical = c(0.8, 0.8),
        score_final = c(0.90, 0.60),
        candidate_structure_organism_occurrence_closest = c(
          "Swertia",
          "Swertia"
        ),
        feature_pred_tax_npc_01pat_val = c("Alkaloids", "Polyketides"),
        feature_pred_tax_npc_02sup_val = c("Indole", "Macrolides"),
        feature_pred_tax_npc_03cla_val = c("Simple", "Ansamycins"),
        feature_pred_tax_npc_01pat_score = c(0.9, 0.9),
        feature_pred_tax_npc_02sup_score = c(0.9, 0.9),
        feature_pred_tax_npc_03cla_score = c(0.9, 0.9),
        candidate_structure_tax_npc_01pat = c("Alkaloids", "Polyketides"),
        candidate_structure_tax_npc_02sup = c("Indole", "Macrolides"),
        candidate_structure_tax_npc_03cla = c("Simple", "Ansamycins")
      ),
      ann_neg_tsv,
      sep = "\t"
    )

    # With rt_tolerance = 0.05, neg peaks 4.50 and 4.58 are both retained and
    # feature_id=1 in pos (IK1) and feature_id=1 in neg (IK_NEG1) stay distinct
    gt_mm <- generate_tables(
      annotations = ann_tsv,
      annotations_negative = ann_neg_tsv,
      file_positive = pos_mm_tsv,
      file_negative = neg_mm_tsv,
      rt_tolerance = 0.05,
      show_example = FALSE,
      export_csv = FALSE,
      export_html = FALSE
    )$csv_table
    expect_identical(nrow(gt_mm), 4L)
    expect_identical(
      gt_mm[["InChIKey no stereo"]],
      c("IK1", "IK2", "IK_NEG1", "IK_NEG3")
    )
    expect_equal(gt_mm[["Peak Area [%]"]], c(10, 30, 20, 40), tolerance = 1e-12)

    # With rt_tolerance = 0.1, neg peak at 4.58 (lower score) is suppressed
    gt_mm_tol <- generate_tables(
      annotations = ann_tsv,
      annotations_negative = ann_neg_tsv,
      file_positive = pos_mm_tsv,
      file_negative = neg_mm_tsv,
      rt_tolerance = 0.1,
      show_example = FALSE,
      export_csv = FALSE,
      export_html = FALSE
    )$csv_table
    expect_identical(nrow(gt_mm_tol), 3L)
    expect_identical(
      gt_mm_tol[["InChIKey no stereo"]],
      c("IK1", "IK2", "IK_NEG1")
    )
    expect_equal(
      gt_mm_tol[["Peak Area [%]"]],
      round(100 * c(100, 300, 200) / 600, 2),
      tolerance = 1e-12
    )

    expect_error(
      generate_tables(
        annotations = ann_tsv,
        file_positive = pos_mm_tsv,
        rt_tolerance = -1,
        show_example = FALSE,
        export_csv = FALSE,
        export_html = FALSE
      ),
      pattern = "rt_tolerance"
    )
  })
})

local({
  ids_dir <- tempfile("cascade_ids_")
  dir.create(
    file.path(ids_dir, "data/source/libraries"),
    recursive = TRUE,
    showWarnings = FALSE
  )
  on.exit(unlink(ids_dir, recursive = TRUE), add = TRUE)

  curl_ns <- asNamespace("curl")
  orig_dl <- get("curl_download", envir = curl_ns)
  unlockBinding("curl_download", curl_ns)
  on.exit(
    {
      assign("curl_download", orig_dl, envir = curl_ns)
      lockBinding("curl_download", curl_ns)
    },
    add = TRUE
  )

  state <- new.env(parent = emptyenv())
  state$q_call <- 0L
  assign(
    "curl_download",
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      state$q_call <- state$q_call + 1L
      if (state$q_call <= 2L) {
        # taxon_name_to_qid calls for Swertia and Gentiana
        qid <- if (state$q_call == 1L) "Q158572" else "Q158500"
        writeLines(
          c("taxon", paste0("http://www.wikidata.org/entity/", qid)),
          destfile
        )
      } else {
        # wiki_progress calls
        sp_prefix <- if (state$q_call == 3L) "Swertia" else "Gentiana"
        writeLines(
          c(
            paste(
              "structure",
              "structureLabel",
              "structure_id",
              "structureSmiles",
              "taxaLabels",
              "taxa",
              "referencesLabels",
              "references_ids",
              "references",
              sep = ","
            ),
            paste0("Q1,Comp1,IK1,C=C,", sp_prefix, " sp1,QT1,Ref1,10.1/1,QR1"),
            paste0(
              "Q1b,Comp1b,IK1b,C=C,",
              sp_prefix,
              " sp1,QT1,Ref1,10.1/1,QR1"
            ),
            paste0("Q2,Comp2,IK2,C=O,", sp_prefix, " sp2,QT2,Ref2,10.1/2,QR2")
          ),
          destfile
        )
      }
      invisible(destfile)
    },
    envir = curl_ns
  )

  withr::with_dir(ids_dir, {
    lotus_gz <- gzfile("data/source/libraries/lotus.csv.gz", open = "wb")
    writeLines(
      c(
        paste(
          "structure_inchikey",
          "structure_smiles_2D",
          "structure_exact_mass",
          "structure_xlogp",
          "structure_taxonomy_npclassifier_01pathway",
          "structure_taxonomy_npclassifier_02superclass",
          "structure_taxonomy_npclassifier_03class",
          sep = ","
        ),
        "IK1,C=C,300.0,1.5,Terpenoids,Monoterpenoids,Secoiridoids",
        "IK1b,C=C,300.0,1.5,Terpenoids,Monoterpenoids,Secoiridoids",
        "IK2,C=O,350.0,2.0,Alkaloids,Indole alkaloids,Simple indole"
      ),
      lotus_gz
    )
    close(lotus_gz)

    res_ids <- generate_ids(
      taxa = c("Swertia", "Gentiana"),
      comparison = c("Swertia", "Gentiana"),
      no_stereo = FALSE,
      filter_ms_conditions = FALSE,
      show_title = FALSE,
      format_tables = TRUE
    )
    expect_true(all(
      c("plots", "treemaps", "sunbursts", "tables") %in% names(res_ids)
    ))
    expect_true("special" %in% names(res_ids$treemaps))
    expect_inherits(res_ids$tables$Swertia, "gt_tbl")
    expect_inherits(res_ids$tables$Gentiana, "gt_tbl")
    expect_identical(nrow(res_ids$tables$Swertia[["_data"]]), 3L)

    # Empty QID errors clearly; multiple QIDs emit message and pick first
    assign(
      "curl_download",
      function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
        writeLines("taxon", destfile)
        invisible(destfile)
      },
      envir = curl_ns
    )
    expect_error(
      generate_ids(taxa = "UnknownTaxon"),
      pattern = "Could not resolve Wikidata QID"
    )

    state$m_call <- 0L
    assign(
      "curl_download",
      function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
        state$m_call <- state$m_call + 1L
        if (state$m_call == 1L) {
          writeLines(
            c(
              "taxon",
              "http://www.wikidata.org/entity/Q158572",
              "http://www.wikidata.org/entity/Q999999"
            ),
            destfile
          )
        } else {
          writeLines(
            c(
              paste(
                "structure",
                "structureLabel",
                "structure_id",
                "structureSmiles",
                "taxaLabels",
                "taxa",
                "referencesLabels",
                "references_ids",
                "references",
                sep = ","
              ),
              "Q1,Comp1,IK1,C=C,Swertia sp1,QT1,Ref1,10.1/1,QR1"
            ),
            destfile
          )
        }
        invisible(destfile)
      },
      envir = curl_ns
    )
    expect_message(
      res_multi_qid <- generate_ids(
        taxa = "Swertia",
        no_stereo = FALSE,
        filter_ms_conditions = FALSE
      ),
      pattern = "Multiple Wikidata QIDs found"
    )
    expect_identical(nrow(res_multi_qid$tables$Swertia), 1L)
  })
})

local({
  ca_ns <- asNamespace("cascade")
  orig_load_chrom <- get("load_chromatograms", envir = ca_ns)
  orig_load_ms <- get("load_ms_data", envir = ca_ns)
  unlockBinding("load_chromatograms", ca_ns)
  unlockBinding("load_ms_data", ca_ns)
  on.exit(
    {
      assign("load_chromatograms", orig_load_chrom, envir = ca_ns)
      assign("load_ms_data", orig_load_ms, envir = ca_ns)
      lockBinding("load_chromatograms", ca_ns)
      lockBinding("load_ms_data", ca_ns)
    },
    add = TRUE
  )
  make_ex_wrapper <- function(fn) {
    force(fn)
    function(...) fn(show_example = TRUE)
  }
  assign(
    "load_chromatograms",
    make_ex_wrapper(orig_load_chrom),
    envir = ca_ns
  )
  assign(
    "load_ms_data",
    function(...) {
      list(
        rt = c(60, 90, 120),
        mz = list(300.1, 300.1, 300.1),
        intensity = list(100, 500, 100)
      )
    },
    envir = ca_ns
  )

  feat_tmp <- tempfile(fileext = ".csv")
  exp_dir <- tempfile("cascade_exp_")
  on.exit(unlink(c(feat_tmp, exp_dir), recursive = TRUE), add = TRUE)
  feat_df <- data.frame(
    id = 1L,
    rt = 99.0,
    mz = 300.1,
    area = 100000,
    sample_area = 100000,
    status = "DETECTED",
    rt_min = 98.8,
    rt_max = 99.2,
    mz_min = 300.09,
    mz_max = 300.11,
    int_min = 100,
    int_max = 50000,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  names(feat_df)[5:12] <- c(
    "datafile:s1.mzML:area",
    "datafile:s1.mzML:feature_state",
    "datafile:s1.mzML:rt_range:min",
    "datafile:s1.mzML:rt_range:max",
    "datafile:s1.mzML:mz_range:min",
    "datafile:s1.mzML:mz_range:max",
    "datafile:s1.mzML:intensity_range:min",
    "datafile:s1.mzML:intensity_range:max"
  )
  data.table::fwrite(feat_df, feat_tmp)

  p_orig <- check_peaks_integration(
    file = "s1.mzML",
    features = feat_tmp,
    chromatogram = "original",
    show_example = FALSE
  )
  expect_inherits(p_orig, "plotly")
  expect_inherits(plotly::plotly_build(p_orig), "plotly")

  # Verify "improved" with non-zero shift runs without double-shifting
  p_imp <- check_peaks_integration(
    file = "s1.mzML",
    features = feat_tmp,
    chromatogram = "improved",
    shift = 0.5,
    show_example = FALSE
  )
  expect_inherits(p_imp, "plotly")

  res_empty_comp <- process_compare_peaks(
    file = "s1.mzML",
    features = feat_tmp,
    export_dir = exp_dir,
    show_example = FALSE
  )
  expect_identical(nrow(res_empty_comp$features_informed), 0L)
  expect_identical(nrow(res_empty_comp$features_not_informed), 1L)

  res_imp_comp <- process_compare_peaks(
    file = "s1.mzML",
    features = feat_tmp,
    type = "improved",
    shift = 0.5,
    export_dir = exp_dir,
    show_example = FALSE
  )
  expect_true(is.list(res_imp_comp))

  # generate_pseudochromatograms with 0 major peaks triggers empty special panel
  pseudo_zero_maj <- generate_pseudochromatograms(
    show_example = TRUE,
    min_similarity_filter = 1.1
  )
  expect_inherits(pseudo_zero_maj$treemaps$peaks_maj, "plotly")

  # Missing detector must error clearly instead of crashing downstream
  make_ex_subset <- function(fn, dets) {
    force(fn)
    force(dets)
    function(...) fn(show_example = TRUE)[dets]
  }
  assign(
    "load_chromatograms",
    make_ex_subset(orig_load_chrom, c("bpi", "cad")),
    envir = ca_ns
  )
  expect_error(
    check_peaks_integration(
      file = "s1.mzML",
      features = feat_tmp,
      detector = "pda",
      show_example = FALSE
    ),
    pattern = "not found in file"
  )
  expect_error(
    process_compare_peaks(
      file = "s1.mzML",
      features = feat_tmp,
      detector = "pda",
      export_dir = exp_dir,
      show_example = FALSE
    ),
    pattern = "not found in file"
  )
})

# Negative-mode generate_pseudochromatograms retains neg annotations
pseudo_neg <- generate_pseudochromatograms(
  show_example = TRUE,
  mode = "neg"
)
expect_true(all(c("plots_1", "plots_2", "treemaps") %in% names(pseudo_neg)))
expect_true(length(pseudo_neg$treemaps) == 3L)
expect_true(
  length(pseudo_neg$treemaps$peaks_maj$x$attrs[[1L]]$labels) > 1L
)

# check_chromatograms_alignment validation and disjoint RT windows
expect_error(
  check_chromatograms_alignment(show_example = TRUE, cad_shift = "bad"),
  pattern = "cad_shift"
)
expect_error(
  check_chromatograms_alignment(show_example = TRUE, pda_shift = Inf),
  pattern = "pda_shift"
)
local({
  ca_ns <- asNamespace("cascade")
  orig_load_chrom <- get("load_chromatograms", envir = ca_ns)
  orig_load_ms <- get("load_ms_data", envir = ca_ns)
  unlockBinding("load_chromatograms", ca_ns)
  unlockBinding("load_ms_data", ca_ns)
  on.exit(
    {
      assign("load_chromatograms", orig_load_chrom, envir = ca_ns)
      assign("load_ms_data", orig_load_ms, envir = ca_ns)
      lockBinding("load_chromatograms", ca_ns)
      lockBinding("load_ms_data", ca_ns)
    },
    add = TRUE
  )

  t_disj_bpi <- seq(1, 5, by = 0.05)
  t_disj_cad <- seq(10, 15, by = 0.05)
  disj_chroms <- list(
    bpi = data.frame(
      rtime = t_disj_bpi,
      intensity = exp(-((t_disj_bpi - 3)^2) / 0.1)
    ),
    cad = data.frame(
      rtime = t_disj_cad,
      intensity = exp(-((t_disj_cad - 12)^2) / 0.1)
    ),
    pda = data.frame(rtime = t_disj_bpi, intensity = rep(0, length(t_disj_bpi)))
  )
  make_const <- function(val) {
    force(val)
    function(...) val
  }
  assign("load_chromatograms", make_const(disj_chroms), envir = ca_ns)
  expect_inherits(
    check_chromatograms_alignment(
      file_positive = "disjoint.mzML",
      chromatograms = c("bpi_pos", "cad_pos"),
      time_min = 0.5,
      time_max = 20,
      improve_signal = FALSE,
      baseline_method = "als",
      cad_shift = "auto"
    ),
    "plotly"
  )

  # Flat CAD chromatogram in check_peaks_integration/process_compare_peaks
  t_flat <- seq(0.5, 5.0, by = 0.05)
  flat_chroms <- list(
    bpi = data.frame(rtime = t_flat, intensity = rep(0, length(t_flat))),
    cad = data.frame(rtime = t_flat, intensity = rep(10, length(t_flat))),
    pda = data.frame(rtime = t_flat, intensity = rep(0, length(t_flat)))
  )
  assign("load_chromatograms", make_const(flat_chroms), envir = ca_ns)
  assign(
    "load_ms_data",
    make_const(list(
      rt = c(60, 120),
      mz = list(300.1, 300.1),
      intensity = list(100, 100)
    )),
    envir = ca_ns
  )
  feat_tmp <- tempfile(fileext = ".csv")
  exp_dir <- tempfile("cascade_flat_exp_")
  on.exit(unlink(c(feat_tmp, exp_dir), recursive = TRUE), add = TRUE)
  feat_df <- data.frame(
    id = 1L,
    rt = 2.0,
    mz = 300.1,
    area = 10000,
    sample_area = 10000,
    status = "DETECTED",
    rt_min = 1.8,
    rt_max = 2.2,
    mz_min = 300.09,
    mz_max = 300.11,
    int_min = 100,
    int_max = 50000,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  names(feat_df)[5:12] <- c(
    "datafile:flat.mzML:area",
    "datafile:flat.mzML:feature_state",
    "datafile:flat.mzML:rt_range:min",
    "datafile:flat.mzML:rt_range:max",
    "datafile:flat.mzML:mz_range:min",
    "datafile:flat.mzML:mz_range:max",
    "datafile:flat.mzML:intensity_range:min",
    "datafile:flat.mzML:intensity_range:max"
  )
  data.table::fwrite(feat_df, feat_tmp)
  p_flat <- check_peaks_integration(
    file = "flat.mzML",
    features = feat_tmp,
    time_min = 0.5,
    time_max = 5.0,
    baseline_method = "als"
  )
  expect_inherits(p_flat, "plotly")
  expect_inherits(plotly::plotly_build(p_flat), "plotly")
  res_flat_cmp <- process_compare_peaks(
    file = "flat.mzML",
    features = feat_tmp,
    time_min = 0.5,
    time_max = 5.0,
    export_dir = exp_dir
  )
  expect_identical(nrow(res_flat_cmp$features_informed), 0L)
  expect_identical(nrow(res_flat_cmp$features_not_informed), 1L)

  # Zero intensity_max features with detected CAD peak hits max_imax == 0 branch
  cad_pk <- data.frame(
    rtime = t_flat,
    intensity = 1000 * exp(-((t_flat - 2.0)^2) / (2 * 0.08^2))
  )
  pk_chroms <- list(
    bpi = flat_chroms$bpi,
    cad = cad_pk,
    pda = flat_chroms$pda
  )
  assign("load_chromatograms", make_const(pk_chroms), envir = ca_ns)
  feat_zero <- feat_df
  feat_zero[["datafile:flat.mzML:intensity_range:min"]] <- 0
  feat_zero[["datafile:flat.mzML:intensity_range:max"]] <- 0
  data.table::fwrite(feat_zero, feat_tmp)
  expect_inherits(
    check_peaks_integration(
      file = "flat.mzML",
      features = feat_tmp,
      time_min = 0.5,
      time_max = 5.0,
      min_intensity = 0,
      shift = 0,
      improve_signal = FALSE,
      baseline_method = "als"
    ),
    "plotly"
  )

  # Asymmetric polarity detectors + avoiding redundant negative-mode loading
  load_state <- new.env(parent = emptyenv())
  load_state$calls <- 0L
  make_asym_loader <- function(state, chroms) {
    force(state)
    force(chroms)
    function(
      file = NULL,
      show_example = FALSE,
      headers = NULL,
      example_polarity = "pos"
    ) {
      state$calls <- state$calls + 1L
      if (identical(file, "neg_no_pda.mzML")) {
        return(chroms[c("bpi", "cad")])
      }
      chroms
    }
  }
  assign(
    "load_chromatograms",
    make_asym_loader(load_state, disj_chroms),
    envir = ca_ns
  )
  p_pos_only <- check_chromatograms_alignment(
    file_positive = "pos.mzML",
    file_negative = "neg_no_pda.mzML",
    chromatograms = c("bpi_pos", "cad_pos", "pda_pos"),
    time_min = 0.5,
    time_max = 20,
    improve_signal = FALSE,
    baseline_method = "als"
  )
  expect_inherits(p_pos_only, "plotly")
  expect_identical(load_state$calls, 1L)

  p_asym <- check_chromatograms_alignment(
    file_positive = "pos.mzML",
    file_negative = "neg_no_pda.mzML",
    chromatograms = c("bpi_pos", "cad_pos", "pda_pos", "bpi_neg", "cad_neg"),
    time_min = 0.5,
    time_max = 20,
    improve_signal = FALSE,
    baseline_method = "als"
  )
  expect_inherits(p_asym, "plotly")
  expect_identical(load_state$calls, 3L)

  # Short (<= 5000 rows) "original" trace skips decimation; 1-row fallback
  t_short <- seq(1.0, 2.8, by = 0.2)
  short_chroms <- list(
    bpi = data.frame(rtime = t_short, intensity = rep(0, length(t_short))),
    cad = data.frame(
      rtime = t_short,
      intensity = c(0, 0, 10, 50, 100, 50, 10, 0, 0, 0)
    ),
    pda = data.frame(rtime = t_short, intensity = rep(0, length(t_short)))
  )
  assign("load_chromatograms", make_const(short_chroms), envir = ca_ns)
  p_short_orig <- check_peaks_integration(
    file = "flat.mzML",
    features = feat_tmp,
    chromatogram = "original",
    time_min = 0.5,
    time_max = 5.0,
    improve_signal = FALSE,
    baseline_method = "als"
  )
  pb_short <- plotly::plotly_build(p_short_orig)
  expect_inherits(pb_short, "plotly")
  expect_identical(length(pb_short$x$data[[1L]]$x), length(t_short))
  expect_null(pb_short$x$layout$yaxis2)
  marker_axes <- vapply(
    pb_short$x$data[-1L],
    function(tr) tr$yaxis %||% "y",
    character(1L)
  )
  expect_true(all(marker_axes == "y"))

  # Trace with 500 rows (<= 5000L) is not decimated; 6000 rows is decimated
  t_500 <- seq(0.5, 5.0, length.out = 500L)
  chroms_500 <- list(
    bpi = data.frame(rtime = t_500, intensity = rep(0, 500L)),
    cad = data.frame(rtime = t_500, intensity = exp(-((t_500 - 2.5)^2) / 0.1)),
    pda = data.frame(rtime = t_500, intensity = rep(0, 500L))
  )
  assign("load_chromatograms", make_const(chroms_500), envir = ca_ns)
  pb_500 <- plotly::plotly_build(check_peaks_integration(
    file = "flat.mzML",
    features = feat_tmp,
    chromatogram = "original",
    time_min = 0.5,
    time_max = 5.0,
    improve_signal = FALSE,
    baseline_method = "als"
  ))
  expect_identical(length(pb_500$x$data[[1L]]$x), 500L)

  t_6000 <- seq(0.5, 5.0, length.out = 6000L)
  chroms_6000 <- list(
    bpi = data.frame(rtime = t_6000, intensity = rep(0, 6000L)),
    cad = data.frame(
      rtime = t_6000,
      intensity = exp(-((t_6000 - 2.5)^2) / 0.1)
    ),
    pda = data.frame(rtime = t_6000, intensity = rep(0, 6000L))
  )
  assign("load_chromatograms", make_const(chroms_6000), envir = ca_ns)
  pb_6000 <- plotly::plotly_build(check_peaks_integration(
    file = "flat.mzML",
    features = feat_tmp,
    chromatogram = "original",
    time_min = 0.5,
    time_max = 5.0,
    improve_signal = FALSE,
    baseline_method = "als"
  ))
  expect_identical(length(pb_6000$x$data[[1L]]$x), 600L)

  one_pt_chroms <- list(
    bpi = data.frame(rtime = 2.0, intensity = 0),
    cad = data.frame(rtime = 2.0, intensity = 100),
    pda = data.frame(rtime = 2.0, intensity = 0)
  )
  assign("load_chromatograms", make_const(one_pt_chroms), envir = ca_ns)
  p_one_pt <- check_peaks_integration(
    file = "flat.mzML",
    features = feat_tmp,
    chromatogram = "original",
    time_min = 0.5,
    time_max = 5.0,
    improve_signal = FALSE,
    baseline_method = "als"
  )
  expect_inherits(p_one_pt, "plotly")
})

# generate_ids() retains species binomials ending in "ae" while filtering family
local({
  ids_ae_dir <- tempfile("cascade_ids_ae_")
  dir.create(
    file.path(ids_ae_dir, "data/source/libraries"),
    recursive = TRUE,
    showWarnings = FALSE
  )
  on.exit(unlink(ids_ae_dir, recursive = TRUE), add = TRUE)

  curl_ns <- asNamespace("curl")
  orig_dl <- get("curl_download", envir = curl_ns)
  unlockBinding("curl_download", curl_ns)
  on.exit(
    {
      assign("curl_download", orig_dl, envir = curl_ns)
      lockBinding("curl_download", curl_ns)
    },
    add = TRUE
  )

  st <- new.env(parent = emptyenv())
  st$call <- 0L
  make_ae_dl <- function(state) {
    force(state)
    function(url, destfile, quiet = TRUE, mode = "wb", handle = NULL) {
      state$call <- state$call + 1L
      if (state$call <= 2L) {
        qid <- if (state$call == 1L) "Q111" else "Q222"
        writeLines(c("taxon", qid), destfile)
      } else {
        tx_lbl <- if (state$call == 3L) "Begonia annae" else "Gentianaceae sp"
        writeLines(
          c(
            paste(
              "structure",
              "structureLabel",
              "structure_id",
              "structureSmiles",
              "taxaLabels",
              "taxa",
              "referencesLabels",
              "references_ids",
              "references",
              sep = ","
            ),
            paste0("Q1,Comp1,IK1,C=C,", tx_lbl, ",QT1,Ref1,10.1/1,QR1")
          ),
          destfile
        )
      }
      invisible(destfile)
    }
  }
  assign("curl_download", make_ae_dl(st), envir = curl_ns)

  withr::with_dir(ids_ae_dir, {
    lotus_gz <- gzfile("data/source/libraries/lotus.csv.gz", open = "wb")
    writeLines(
      c(
        paste(
          "structure_inchikey",
          "structure_smiles_2D",
          "structure_exact_mass",
          "structure_xlogp",
          "structure_taxonomy_npclassifier_01pathway",
          "structure_taxonomy_npclassifier_02superclass",
          "structure_taxonomy_npclassifier_03class",
          sep = ","
        ),
        "IK1,C=C,300.0,1.5,Terpenoids,Monoterpenoids,Secoiridoids"
      ),
      lotus_gz
    )
    close(lotus_gz)
    res_ae <- generate_ids(
      taxa = c("Begonia annae", "Gentianaceae"),
      no_stereo = FALSE,
      filter_ms_conditions = FALSE
    )
    expect_true("Begonia annae" %in% names(res_ae$treemaps))
    expect_false("Gentianaceae" %in% names(res_ae$treemaps))
    expect_true("Begonia annae" %in% names(res_ae$sunbursts))
    expect_false("Gentianaceae" %in% names(res_ae$sunbursts))
  })
})

# Direct QID resolution, time_min > time_max validation, scalar max bound,
# zero-area NMS table consolidation, and empty LOTUS enrichment
expect_error(
  check_chromatograms_alignment(
    show_example = TRUE,
    time_min = 10,
    time_max = 5
  ),
  pattern = "`time_min` must be <= `time_max`"
)

validate_scalar_numeric <- utils::getFromNamespace(
  "validate_scalar_numeric",
  "cascade"
)
expect_error(
  validate_scalar_numeric(11, "test_arg", min = 0, max = 10),
  pattern = "`test_arg` must be <= 10"
)

resolve_taxa_qids <- utils::getFromNamespace("resolve_taxa_qids", "cascade")
expect_identical(
  resolve_taxa_qids(c("Q158572", "Q12345")),
  list(Q158572 = "Q158572", Q12345 = "Q12345")
)

consolidate_peaks_nms <- utils::getFromNamespace(
  "consolidate_peaks_nms",
  "cascade"
)
zero_area_dt <- data.table::data.table(
  peak_rt_min = 4.9,
  peak_rt_apex = 5.0,
  peak_rt_max = 5.1,
  peak_area = 0,
  feature_id = 1L,
  feature_rt = 5.0,
  feature_mz = 300.1,
  smiles_2D = "CCO",
  best_candidate_1 = "PathA",
  best_candidate_2 = "SupA",
  best_candidate_3 = "ClaA",
  comparison_score = 0.9,
  score_final = 0.9,
  best_candidate_organism = "Swertia",
  inchikey_2D = "IK_NONE"
)
nms_zero <- consolidate_peaks_nms(zero_area_dt, rt_tolerance = 0.05)
expect_identical(nms_zero$peak_area, 0)

# A better-annotated feature that does not co-elute cannot annotate the peak.
uncorrelated_dt <- data.table::rbindlist(list(
  zero_area_dt,
  zero_area_dt
))[, `:=`(
  feature_id = 1:2,
  comparison_score = c(0.3, 0.85),
  score_final = c(0.95, 0.5)
)]
expect_identical(consolidate_peaks_nms(uncorrelated_dt)$feature_id, 2L)
expect_identical(
  consolidate_peaks_nms(
    data.table::copy(zero_area_dt)[, feature_mz := 300.123456]
  )$feature_mz,
  300.1235
)

# A feature that is not confident names no structure, and yields the peak to a
# confident one even when it scores higher.
not_confident_dt <- data.table::copy(zero_area_dt)[,
  best_candidate_1 := "notConfident"
]
nms_unnamed <- consolidate_peaks_nms(not_confident_dt)
expect_identical(nms_unnamed$best_candidate_1, "notConfident")
expect_true(is.na(nms_unnamed$smiles_no_stereo))
expect_true(is.na(nms_unnamed$inchikey_connectivity_layer))
expect_true(is.na(nms_unnamed$best_candidate_organism))
expect_identical(
  consolidate_peaks_nms(data.table::rbindlist(list(
    not_confident_dt,
    data.table::copy(zero_area_dt)[, `:=`(feature_id = 2L, score_final = 0.5)]
  )))$feature_id,
  2L
)
expect_identical(utils::getFromNamespace("molinfo", "cascade")(""), "")

# LOTUS leaves missing classes and SMILES empty; they are read as missing.
local({
  lotus_file <- tempfile(fileext = ".csv")
  on.exit(unlink(lotus_file), add = TRUE)
  writeLines(
    c(
      paste(
        "structure_inchikey",
        "structure_smiles_2D",
        "structure_exact_mass",
        "structure_xlogp",
        "structure_taxonomy_npclassifier_01pathway",
        "structure_taxonomy_npclassifier_02superclass",
        "structure_taxonomy_npclassifier_03class",
        sep = ","
      ),
      "IK1,C,100,1,Alkaloids,Indole,Simple",
      "IK2,,200,2,,,"
    ),
    lotus_file
  )
  classified <- utils::getFromNamespace("load_lotus_classified", "cascade")(
    lotus_file
  )
  expect_identical(classified$structure_smiles_2D, c("C", NA))
  classified[, `:=`(structure = structure_id, taxaLabels = "Swertia")]
  hierarchy <- utils::getFromNamespace(
    "prepare_literature_hierarchy",
    "cascade"
  )(classified)
  expect_identical(hierarchy[parents == ""]$ids, c("Alkaloids", "Other"))
  expect_equal(hierarchy[parents == ""]$values, c(1, 1))
})

enrich_tables_with_lotus <- utils::getFromNamespace(
  "enrich_tables_with_lotus",
  "cascade"
)
local({
  tmp_lotus_dir <- tempfile("cascade_empty_lotus_")
  dir.create(tmp_lotus_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(tmp_lotus_dir, recursive = TRUE), add = TRUE)
  lotus_file <- file.path(tmp_lotus_dir, "lotus.csv.gz")
  gz_con <- gzfile(lotus_file, open = "wb")
  writeLines(
    c(
      paste(
        "structure_inchikey",
        "organism_taxonomy_01domain",
        "organism_taxonomy_02kingdom",
        "organism_taxonomy_03phylum",
        "organism_taxonomy_04class",
        "organism_taxonomy_05order",
        "organism_taxonomy_06family",
        "organism_taxonomy_07tribe",
        "organism_taxonomy_08genus",
        "organism_taxonomy_09species",
        "organism_taxonomy_10varietas",
        "reference_doi",
        sep = ","
      ),
      paste(
        "OTHERIK-UHFFFAOYSA-N,Eukaryota,Plantae,Tracheophyta,Magnoliopsida",
        "Gentianales,Gentianaceae,Gentianeae,Swertia,Swertia chirayita",
        ",10.1/other",
        sep = ","
      )
    ),
    gz_con
  )
  close(gz_con)
  enriched <- enrich_tables_with_lotus(nms_zero, lotus_path = lotus_file)
  expect_identical(nrow(enriched), 1L)
  expect_identical(enriched[["Reference(s)"]], NA_character_)
})

# Bundled inst/scripts/*.R parse cleanly and live scripts skip offline
local({
  script_dir <- system.file("scripts", package = "cascade")
  if (!nzchar(script_dir) && dir.exists("inst/scripts")) {
    script_dir <- "inst/scripts"
  }
  scripts <- sort(list.files(script_dir, pattern = "\\.R$", full.names = TRUE))
  expect_identical(length(scripts), 6L)
  for (sc in scripts) {
    parsed <- parse(file = sc)
    expect_true(length(parsed) > 0L)
  }
  withr::local_envvar(c(CASCADE_RUN_LIVE = ""))
  for (live_sc in grepv("2_generate_(ids|tables)\\.R$", scripts)) {
    if (!interactive()) {
      expect_message(
        source(live_sc, local = new.env(parent = globalenv())),
        pattern = "Skipping live"
      )
    }
  }
})

# Tier thresholds follow the biological score weights of the TIMA run.
expect_identical(
  utils::getFromNamespace("assign_taxonomic_tiers", "cascade")(
    c(0.05, 0.4, 0.5),
    c(Kingdom = 0.1, Family = 0.3, Genus = 0.4, Species = 0.5)
  )$name_2,
  c("Other", "Genus", "Species")
)

# Scientific validation: ACN calibration forward-inverse round-trip,
# O(N) bin-hashed 1D NMS parity, and 14-char LOTUS InChIKey fast path
local({
  # 1. ACN forward-inverse round-trip (tol = 1e-11) on monotonic domain
  p_acn <- utils::getFromNamespace("p_acn_i", "cascade")
  pred_r <- utils::getFromNamespace("predict_response", "cascade")
  acn_vals <- c(75, 80, 90, 100)
  conc_true <- c(0.5, 2.0, 10.0, 50.0)
  p1 <- p_acn(acn_vals, 0.00001, -0.0006, -0.0778)
  p2 <- p_acn(acn_vals, 0.00002, -0.00022, 0.05499)
  p3 <- p_acn(acn_vals, -0.00017, 0.0209, 1.4041)
  denom <- 2 * p1 + p2
  expect_true(all(denom > 1e-3))
  area_fwd <- exp(denom * log(conc_true) + p3)
  conc_inv <- pred_r(acn = acn_vals, peak_area = area_fwd)
  expect_equal(conc_inv, conc_true, tolerance = 1e-11)

  # 2. O(N) bin-hashed 1D NMS exact parity vs naive O(N^2) scan + tol = 0
  set.seed(99L)
  n_nms <- 60L
  nms_in <- data.table::data.table(
    peak_rt_min = seq(1, 10, length.out = n_nms) - 0.02,
    peak_rt_apex = sample(seq(1, 4, by = 0.02), n_nms, replace = TRUE),
    peak_rt_max = seq(1, 10, length.out = n_nms) + 0.02,
    peak_area = stats::runif(n_nms, 1, 100),
    feature_id = seq_len(n_nms),
    feature_rt = seq(1, 4, length.out = n_nms),
    feature_mz = seq(100, 400, length.out = n_nms),
    smiles_2D = paste0("C", seq_len(n_nms)),
    best_candidate_1 = rep("PW", n_nms),
    best_candidate_2 = rep("Sup", n_nms),
    best_candidate_3 = rep("Cla", n_nms),
    comparison_score = stats::runif(n_nms, 0.81, 0.99),
    score_final = stats::runif(n_nms, 0.4, 1.0),
    best_candidate_organism = rep("Swertia", n_nms),
    inchikey_2D = paste0("IK", seq_len(n_nms))
  )
  nms_fast <- consolidate_peaks_nms(nms_in, rt_tolerance = 0.05)
  # Reference O(N^2) greedy selection
  ref_dt <- data.table::copy(nms_in)
  data.table::setorder(
    ref_dt,
    -score_final,
    -comparison_score,
    -peak_area,
    peak_rt_apex,
    feature_id
  )
  keep_ref <- logical(nrow(ref_dt))
  kept_rt <- numeric(0L)
  for (i in seq_len(nrow(ref_dt))) {
    ri <- ref_dt$peak_rt_apex[i]
    if (length(kept_rt) == 0L || all(abs(ri - kept_rt) > 0.05)) {
      keep_ref[i] <- TRUE
      kept_rt <- c(kept_rt, ri)
    }
  }
  ref_ids <- sort(ref_dt[keep_ref, feature_id])
  expect_identical(sort(nms_fast$feature_id), ref_ids)

  nms_tol0 <- consolidate_peaks_nms(nms_in, rt_tolerance = 0)
  expect_identical(anyDuplicated(nms_tol0$peak_rt), 0L)

  # 3. 14-char InChIKey substr fast path and empty target_iks path in LOTUS join
  tmp_dir <- tempfile("cascade_lotus14_")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  lfile <- file.path(tmp_dir, "lotus.csv.gz")
  con <- gzfile(lfile, open = "wb")
  writeLines(
    c(
      paste(
        "structure_inchikey",
        "organism_taxonomy_01domain",
        "organism_taxonomy_02kingdom",
        "organism_taxonomy_03phylum",
        "organism_taxonomy_04class",
        "organism_taxonomy_05order",
        "organism_taxonomy_06family",
        "organism_taxonomy_07tribe",
        "organism_taxonomy_08genus",
        "organism_taxonomy_09species",
        "organism_taxonomy_10varietas",
        "reference_doi",
        sep = ","
      ),
      paste(
        "ABCDEFGHIJKLMN-UHFFFAOYSA-N,Eukaryota,Plantae",
        "Tracheophyta,Magnoliopsida,Gentianales,Gentianaceae",
        "Gentianeae,Swertia,Swertia chirayita,,10.1/matched",
        sep = ","
      )
    ),
    con
  )
  close(con)

  tm_14 <- data.table::copy(nms_zero)[,
    inchikey_connectivity_layer := "ABCDEFGHIJKLMN"
  ]
  tm_14[, best_candidate_organism := "Swertia chirayita"]
  enr_14 <- enrich_tables_with_lotus(tm_14, lotus_path = lfile)
  expect_identical(enr_14[["Reference(s)"]], "10.1/matched")

  tm_na <- data.table::copy(nms_zero)[,
    inchikey_connectivity_layer := NA_character_
  ]
  enr_na <- enrich_tables_with_lotus(tm_na, lotus_path = lfile)
  expect_identical(enr_na[["Reference(s)"]], NA_character_)
})
