library(tinytest)
library(cascade)

fct_reorder2_base <- utils::getFromNamespace("fct_reorder2_base", "cascade")
prepare_hierarchy <- utils::getFromNamespace("prepare_hierarchy", "cascade")
hierarchies_progress <- utils::getFromNamespace(
  "hierarchies_progress",
  "cascade"
)
hierarchies_grouped_progress <- utils::getFromNamespace(
  "hierarchies_grouped_progress",
  "cascade"
)
prepare_plot <- utils::getFromNamespace("prepare_plot", "cascade")
prepare_plot_2 <- utils::getFromNamespace("prepare_plot_2", "cascade")
plot_results_2 <- utils::getFromNamespace("plot_results_2", "cascade")
plot_histograms_taxo <- utils::getFromNamespace(
  "plot_histograms_taxo",
  "cascade"
)
plot_histograms_litt <- utils::getFromNamespace(
  "plot_histograms_litt",
  "cascade"
)
treemaps_progress <- utils::getFromNamespace("treemaps_progress", "cascade")

f_unused <- factor(c("a", "b", "a", "b"), levels = c("a", "b", "unused"))
r_desc <- fct_reorder2_base(
  f_unused,
  c(1, 1, 2, 2),
  c(10, 50, 20, 100),
  desc = TRUE
)
expect_identical(levels(r_desc), c("b", "a", "unused"))

r_asc <- fct_reorder2_base(
  f_unused,
  c(1, 1, 2, 2),
  c(10, 50, 20, 100),
  desc = FALSE
)
expect_identical(levels(r_asc), c("a", "b", "unused"))

expect_error(
  prepare_hierarchy(data.frame(), type = "invalid"),
  pattern = "'type' must be either 'analysis' or 'literature'"
)

anal_df <- data.table::data.table(
  id = rep("s1", 6L),
  sample = rep("s1", 6L),
  species = rep("Swertia chirayita", 6L),
  peak_id = 1:6,
  feature_id = 1:6,
  smiles_2D = c("C1", "C2", "C3", NA_character_, "C5", "C6"),
  inchikey_2D = c("IK1", "IK2", "IK3", NA_character_, "IK5", "IK6"),
  score_biological = rep(0.8, 6L),
  score_chemical = rep(0.8, 6L),
  score_final = c(0.9, 0.9, 0.9, NA_real_, 0.2, 0.9),
  best_candidate_organism = rep("Swertia", 6L),
  best_candidate_1 = c(
    "Terpenoids",
    "Alkaloids",
    "Shikimates",
    "notAnnotated",
    "notConfident",
    "notClassified"
  ),
  best_candidate_2 = c(
    "Monoterpenoids",
    "Indole",
    "Flavonoids",
    "notAnnotated notAnnotated",
    "notConfident notConfident",
    "notClassified notClassified"
  ),
  best_candidate_3 = c(
    # same as best_candidate_2 -> triggers safety == "Y" ('Monoterpenoids sub')
    "Monoterpenoids",
    "Simple indole",
    "Flavones",
    "notAnnotated notAnnotated notAnnotated",
    "notConfident notConfident notConfident",
    "notClassified notClassified notClassified"
  ),
  comparison_score = rep(0.9, 6L),
  intensity = c(100, 200, 300, 50, 50, 50),
  integral = c(10, 20, 30, 5, 5, 5)
)

h_unscaled <- prepare_hierarchy(
  anal_df,
  type = "analysis",
  detector = "ms",
  rescale = FALSE
)
h_rescaled <- prepare_hierarchy(
  anal_df,
  type = "analysis",
  detector = "ms",
  rescale = TRUE
)
expect_true(any(grepl("Monoterpenoids sub", h_unscaled$labels, fixed = TRUE)))
# When rescale = TRUE, sum of values / 3 equals 1
expect_equal(sum(h_rescaled$values) / 3, 1.0, tolerance = 1e-12)
expect_true(sum(h_unscaled$values) > 10)

lit_tbl <- data.table::data.table(
  structure = c("Q1", "Q2", "Q3"),
  chemical_pathway = c("Terpenoids", "Alkaloids", "Shikimates"),
  chemical_superclass = c("Monoterpenoids", "Indole", "Flavonoids"),
  chemical_class = c("Secoiridoids", "Simple", "Flavones"),
  taxaLabels = c("Swertia chirayita", "Swertia perennis", "Swertia var. alba"),
  taxa = c("QT1", "QT2", "QT3"),
  references = c("QR1", "QR2", "QR3"),
  referencesLabels = c("R1", "R2", "R3")
)
lit_single_sp <- data.table::data.table(
  structure = "Q1",
  chemical_pathway = "Terpenoids",
  chemical_superclass = "Monoterpenoids",
  chemical_class = "Secoiridoids",
  taxaLabels = "Swertia chirayita",
  taxa = "QT1",
  references = "QR1",
  referencesLabels = "R1"
)
lit_empty <- data.table::data.table()

# Multi-word comparison keeps full species name in organism/sample
hp_multi <- hierarchies_progress(
  list(Swertia = lit_tbl, Empty = lit_empty),
  comparison = c("Swertia chirayita", "Swertia perennis")
)
expect_true(any(hp_multi$Swertia$species == "Swertia chirayita"))
expect_identical(nrow(hp_multi$Empty), 1L)
expect_identical(hp_multi$Empty$values, 0)
expect_true(is.na(hp_multi$Empty$parents))

# Grouped progress: >1 non-var taxa returns hierarchy; ==1 non-var taxon
# returns NULL; empty returns 1-row NA
hgp <- hierarchies_grouped_progress(
  list(Multi = lit_tbl, Single = lit_single_sp, Empty = lit_empty)
)
expect_inherits(hgp$Multi, "data.table")
expect_true(nrow(hgp$Multi) > 0L)
expect_null(hgp$Single)
expect_identical(nrow(hgp$Empty), 1L)
expect_identical(hgp$Empty$values, 0)

pp_empty <- prepare_plot(
  data.table::data.table(
    parents = "",
    ids = "Terpenoids",
    labels = "Terpenoids",
    values = 10,
    sample = "s1",
    species = "Swertia"
  )
)
expect_identical(nrow(pp_empty), 0L)

# 7 subgroups under 1 parent (exceeds 5 shades in microshades palette ->
# triggers hcl.colors overflow fallback)
overflow_h <- data.table::data.table(
  parents = c("", rep("Terpenoids", 7L)),
  ids = c("Terpenoids", paste0("Terpenoids-Sub", 1:7)),
  labels = c("Terpenoids", paste0("Sub", 1:7)),
  values = c(sum(seq(70, 10, by = -10)), seq(70, 10, by = -10)),
  sample = rep("s1", 8L),
  species = rep("Swertia", 8L)
)
pp_over <- prepare_plot(overflow_h)
expect_identical(nrow(pp_over), 7L)
expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", as.character(pp_over$color))))
expect_identical(length(unique(as.character(pp_over$color))), 7L)

# Plot with xlab = FALSE
p_litt_no_xlab <- plot_histograms_litt(pp_over, label = "Sample", xlab = FALSE)
expect_inherits(p_litt_no_xlab, "ggplot")

pp2_empty <- prepare_plot_2(data.table::data.table(inchikey_2D = NA_character_))
expect_identical(nrow(pp2_empty), 0L)

pp2_tiers_in <- data.table::data.table(
  sample = rep("s1", 5L),
  species = rep("Swertia chirayita", 5L),
  peak_id = 1:5,
  peak_rt_apex = as.numeric(1:5),
  peak_area = rep(100, 5L),
  feature_id = 1:5,
  feature_area = rep(1000, 5L),
  rt = as.numeric(1:5),
  mz = seq(100, 500, by = 100),
  comparison_score = rep(0.9, 5L),
  smiles_2D = paste0("C", 1:5),
  inchikey_2D = paste0("IK", 1:5),
  score_biological = c(0.95, 0.85, 0.65, 0.30, 0.10),
  score_chemical = rep(0.8, 5L),
  score_final = rep(0.8, 5L),
  best_candidate_organism = rep("Swertia", 5L),
  best_candidate_1 = c(
    "Terpenoids",
    "Alkaloids",
    NA_character_,
    "notConfident",
    "notClassified"
  ),
  best_candidate_2 = c(
    "Monoterpenoids",
    NA_character_,
    "notConfident notConfident",
    "Sub4",
    "Sub5"
  ),
  best_candidate_3 = c(
    "Secoiridoids",
    NA_character_,
    "notConfident notConfident notConfident",
    "notClassified",
    "Cla5"
  )
)
pp2_tiers <- prepare_plot_2(pp2_tiers_in)
expect_identical(nrow(pp2_tiers), 5L)
expect_true(all(
  c("Species", "Genus", "Family", "Kingdom", "Other") %in%
    as.character(pp2_tiers$name_2)
))

chrom_trace <- data.table::data.table(
  rtime = seq(0, 6, by = 0.5),
  intensity = seq(1, 13, by = 1)
)
p_taxo_neg <- plot_histograms_taxo(
  pp2_tiers,
  chromatogram = chrom_trace,
  level = "max",
  mode = "neg",
  time_min = 0,
  time_max = 6
)
expect_inherits(p_taxo_neg, "ggplot")
expect_true(
  "Species" %in% ggplot2::get_guide_data(p_taxo_neg, "fill")$.label
)

h_swertia <- hp_multi$Swertia
h_gentiana <- data.table::copy(h_swertia)
h_gentiana[, `:=`(sample = "Gentiana", species = "Gentiana")]
h_special <- data.table::rbindlist(list(
  data.table::copy(h_swertia)[, `:=`(sample = "Swertia", species = "Swertia")],
  h_gentiana
))
h_map <- list(Swertia = h_swertia, Gentiana = h_gentiana, special = h_special)
t_map <- list(
  Swertia = data.table::data.table(structure = c("Q1", "Q1", "Q2")),
  Gentiana = data.table::data.table(other_col = 1:4)
)

tm_titled <- treemaps_progress(
  xs = c("Swertia", "Gentiana", "special"),
  type = "treemap",
  hierarchies = h_map,
  tables = t_map
)
expect_identical(names(tm_titled), c("Swertia", "Gentiana", "special"))
expect_inherits(tm_titled$Swertia, "plotly")
expect_inherits(tm_titled$special, "plotly")

tm_untitled <- treemaps_progress(
  xs = c("Swertia", "special"),
  type = "treemap",
  hierarchies = h_map,
  show_title = FALSE
)
expect_identical(names(tm_untitled), c("Swertia", "special"))
expect_inherits(tm_untitled$Swertia, "plotly")
expect_inherits(tm_untitled$special, "plotly")
expect_true(
  length(tm_titled$Swertia$x$layoutAttrs) >
    length(tm_untitled$Swertia$x$layoutAttrs)
)
expect_true(
  length(tm_titled$special$x$layoutAttrs) >
    length(tm_untitled$special$x$layoutAttrs)
)

tm_null_tables <- treemaps_progress(
  xs = "Swertia",
  type = "sunburst",
  hierarchies = h_map,
  tables = NULL
)
expect_inherits(tm_null_tables$Swertia, "plotly")

many_pathways_dt <- data.table::data.table(
  feature_id = 1:12,
  smiles_2D = paste0("C", 1:12),
  inchikey_2D = paste0("IK", 1:12),
  score_biological = rep(0.9, 12L),
  score_chemical = rep(0.9, 12L),
  score_final = rep(0.9, 12L),
  best_candidate_organism = rep("Swertia", 12L),
  best_candidate_1 = c(paste0("Pathway", 1:10), "Other", "notClassified"),
  best_candidate_2 = c(paste0("Super", 1:10), "Other", "notClassified"),
  best_candidate_3 = c(paste0("Class", 1:10), "Other other", "notClassified"),
  sample = rep("s1", 12L),
  id = rep("s1", 12L),
  integral = as.numeric(12:1),
  intensity = as.numeric(12:1),
  species = rep("Swertia", 12L),
  organism = rep("Swertia", 12L)
)
ph_many <- prepare_hierarchy(many_pathways_dt, type = "analysis")
expect_true("Other" %in% ph_many$parents)
expect_true("Other" %in% ph_many[parents == ""]$ids)
expect_true(nrow(ph_many) > 0L)

# prepare_plot with "Other" parent exercises group == 666 and grey palette
pp_other <- prepare_plot(ph_many)
expect_true(666 %in% pp_other$group)
expect_true(all(nzchar(as.character(pp_other$color))))

# prepare_plot with >10 non-"Other" parents and >5 subgroups under "Other"
# exercises hcl.colors overflow fallback
ov_parents <- c(paste0("P", 1:11), "Other")
pp_overflow_dt <- data.table::data.table(
  parents = c(rep("", 12L), paste0("P", 1:11), rep("Other", 6L)),
  ids = c(ov_parents, paste0("I", 1:11), paste0("O", 1:6)),
  labels = c(ov_parents, paste0("L", 1:11), paste0("OL", 1:6)),
  values = c(as.numeric(17:7), sum(1:6), as.numeric(17:1)),
  sample = rep("s1", 29L),
  species = rep("Swertia", 29L)
)
pp_overflow <- prepare_plot(pp_overflow_dt)
expect_identical(nrow(pp_overflow), 17L)
expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", as.character(pp_overflow$color))))
expect_identical(length(unique(as.character(pp_overflow$color))), 17L)

# Empty 0-row input to prepare_hierarchy(type = "analysis")
ph_empty <- prepare_hierarchy(many_pathways_dt[0L], type = "analysis")
expect_identical(nrow(ph_empty), 0L)

# plot_results_2 with empty 0-row tables exercises dedup/strip 0-row guards
empty_pk_dt <- data.table::data.table(
  feature_id = integer(0),
  smiles_2D = character(0),
  inchikey_2D = character(0),
  score_biological = numeric(0),
  score_chemical = numeric(0),
  score_final = numeric(0),
  best_candidate_organism = character(0),
  best_candidate_1 = character(0),
  best_candidate_2 = character(0),
  best_candidate_3 = character(0),
  sample = character(0),
  id = character(0),
  peak_rt_apex = numeric(0),
  comparison_score = numeric(0),
  integral = numeric(0),
  intensity = numeric(0),
  species = character(0)
)
pr2_empty <- plot_results_2(list(
  peaks_maj_precor_taxo_cor = empty_pk_dt
))
expect_inherits(pr2_empty$sunburst_signal_based_duo, "plotly")
expect_inherits(pr2_empty$sunburst_conf_signal_based_duo, "plotly")

# 4-level hierarchy with rescale = TRUE has root sum == 1 and keeps tied
# superclasses
four_lvl_dt <- data.table::data.table(
  id = rep("s1", 6L),
  sample = rep("s1", 6L),
  species = rep("Swertia", 6L),
  peak_id = 1:6,
  feature_id = 1:6,
  smiles_2D = paste0("C", 1:6),
  inchikey_2D = paste0("IK", 1:6),
  score_biological = rep(0.9, 6L),
  score_chemical = rep(0.9, 6L),
  score_final = rep(0.9, 6L),
  best_candidate_organism = rep("Swertia", 6L),
  best_candidate_1 = rep("Terpenoids", 6L),
  best_candidate_2 = paste0("Sup", 1:6),
  best_candidate_3 = paste0("Cla", 1:6),
  comparison_score = rep(0.9, 6L),
  intensity = c(100, 100, 100, 100, 100, 100),
  integral = c(100, 100, 100, 100, 100, 100)
)
ph_4lvl <- prepare_hierarchy(
  four_lvl_dt,
  type = "analysis",
  detector = "cad",
  rescale = TRUE
)
expect_equal(sum(ph_4lvl[parents == ""]$values), 1.0, tolerance = 1e-12)
expect_identical(nrow(ph_4lvl[parents == "Terpenoids"]), 5L)

# >10 real pathways roll overflow pathways up into "Other" root
twelve_pw_dt <- data.table::data.table(
  id = rep("s1", 12L),
  sample = rep("s1", 12L),
  species = rep("Swertia", 12L),
  peak_id = 1:12,
  feature_id = 1:12,
  smiles_2D = paste0("C", 1:12),
  inchikey_2D = paste0("IK", 1:12),
  score_biological = rep(0.9, 12L),
  score_chemical = rep(0.9, 12L),
  score_final = rep(0.9, 12L),
  best_candidate_organism = rep("Swertia", 12L),
  best_candidate_1 = paste0("Pathway", 1:12),
  best_candidate_2 = paste0("Super", 1:12),
  best_candidate_3 = paste0("Class", 1:12),
  comparison_score = rep(0.9, 12L),
  intensity = as.numeric(12:1),
  integral = as.numeric(12:1)
)
ph_12pw <- prepare_hierarchy(
  twelve_pw_dt,
  type = "analysis",
  detector = "cad",
  rescale = TRUE
)
expect_true("Other" %in% ph_12pw[parents == ""]$ids)
expect_equal(sum(ph_12pw[parents == ""]$values), 1.0, tolerance = 1e-12)

# Programmatic plotly branchvalues = "total" invariant verifier and CAD tests
expect_valid_hierarchy_tree <- function(h, rescaled = FALSE) {
  expect_true(nrow(h) > 0L)
  keys <- unique(h[, list(sample, species)])
  for (r in seq_len(nrow(keys))) {
    sub <- h[sample == keys$sample[r] & species == keys$species[r]]
    expect_identical(anyDuplicated(sub$ids), 0L)
    roots <- sub[parents == ""]
    expect_true(nrow(roots) >= 1L)
    if (rescaled) {
      expect_equal(sum(roots$values), 1.0, tolerance = 1e-12)
    }
    non_roots <- sub[parents != ""]
    expect_true(all(non_roots$parents %in% sub$ids))
    for (p_id in unique(non_roots$parents)) {
      p_val <- sub[ids == p_id]$values
      expect_identical(length(p_val), 1L)
      c_sum <- sum(non_roots[parents == p_id]$values)
      expect_equal(p_val, c_sum, tolerance = 1e-12)
    }
  }
}

expect_valid_hierarchy_tree(h_unscaled, rescaled = FALSE)
expect_valid_hierarchy_tree(h_rescaled, rescaled = TRUE)
expect_valid_hierarchy_tree(ph_many, rescaled = FALSE)
expect_valid_hierarchy_tree(ph_4lvl, rescaled = TRUE)
expect_valid_hierarchy_tree(ph_12pw, rescaled = TRUE)
expect_valid_hierarchy_tree(hp_multi$Swertia, rescaled = FALSE)

# CAD peak-area splitting: 1 peak (area = 100) with 4 correlated
# features (3 in Pathway A, 1 in Pathway B, including two identical intensities)
# attributes 75 to Pathway A and 25 to Pathway B, total root = 100.
cad_split_dt <- data.table::data.table(
  id = rep("s1", 4L),
  sample = rep("s1", 4L),
  species = rep("Swertia", 4L),
  peak_id = rep(1L, 4L),
  feature_id = 1:4,
  smiles_2D = paste0("C", 1:4),
  inchikey_2D = paste0("IK", 1:4),
  score_biological = rep(0.9, 4L),
  score_chemical = rep(0.9, 4L),
  score_final = rep(0.9, 4L),
  best_candidate_organism = rep("Swertia", 4L),
  best_candidate_1 = c("PathA", "PathA", "PathA", "PathB"),
  best_candidate_2 = c("SupA1", "SupA1", "SupA2", "SupB1"),
  best_candidate_3 = c("ClaA1", "ClaA2", "ClaA3", "ClaB1"),
  comparison_score = rep(0.9, 4L),
  intensity = rep(1000, 4L),
  integral = rep(100, 4L)
)
h_cad_split <- prepare_hierarchy(
  cad_split_dt,
  type = "analysis",
  detector = "cad",
  rescale = FALSE
)
expect_valid_hierarchy_tree(h_cad_split, rescaled = FALSE)
expect_equal(h_cad_split[ids == "PathA"]$values, 75, tolerance = 1e-12)
expect_equal(h_cad_split[ids == "PathB"]$values, 25, tolerance = 1e-12)

# Uncorrelated features (peak_id = NA) in detector = "cad" are NOT split by
# NA group; each retains its own area
cad_na_pk <- data.table::copy(cad_split_dt[1:2])
cad_na_pk[, `:=`(peak_id = NA_integer_, integral = c(10, 30))]
h_cad_na <- prepare_hierarchy(
  cad_na_pk,
  type = "analysis",
  detector = "cad",
  rescale = FALSE
)
expect_valid_hierarchy_tree(h_cad_na, rescaled = FALSE)
expect_equal(h_cad_na[ids == "PathA"]$values, 40, tolerance = 1e-12)

# >14 pathways trigger "Other Other" 4-level overflow, alphabetical
# tie-breaking, and hyphenated names stay collision-free
pw16_dt <- data.table::data.table(
  id = rep("s1", 16L),
  sample = rep("s1", 16L),
  species = rep("Swertia", 16L),
  peak_id = 1:16,
  feature_id = 1:16,
  smiles_2D = paste0("C", 1:16),
  inchikey_2D = paste0("IK", 1:16),
  score_biological = rep(0.9, 16L),
  score_chemical = rep(0.9, 16L),
  score_final = rep(0.9, 16L),
  best_candidate_organism = rep("Swertia", 16L),
  best_candidate_1 = sprintf("Path_%02d", 16:1),
  best_candidate_2 = paste0("C10-sup-", 1:16),
  best_candidate_3 = paste0("2-pyrone-", 1:16),
  comparison_score = rep(0.9, 16L),
  intensity = rep(10, 16L),
  integral = rep(10, 16L)
)
h_pw16 <- prepare_hierarchy(
  pw16_dt,
  type = "analysis",
  detector = "cad",
  rescale = TRUE
)
expect_valid_hierarchy_tree(h_pw16, rescaled = TRUE)
# Deterministic alphabetical tie-breaking keeps Path_01..Path_10 as top 10
expect_identical(
  sort(setdiff(h_pw16[parents == ""]$ids, "Other")),
  sprintf("Path_%02d", 1:10)
)
expect_true("Other-Other Other" %in% h_pw16$ids)

# Edge cases for hierarchy normalization, weighting, overflow, rollup, and plots
normalize_hierarchy_input <- utils::getFromNamespace(
  "normalize_hierarchy_input",
  "cascade"
)
weight_hierarchy_records <- utils::getFromNamespace(
  "weight_hierarchy_records",
  "cascade"
)
collapse_hierarchy_overflow <- utils::getFromNamespace(
  "collapse_hierarchy_overflow",
  "cascade"
)
rollup_hierarchy_tree <- utils::getFromNamespace(
  "rollup_hierarchy_tree",
  "cascade"
)
normalize_pseudo_plot_data <- utils::getFromNamespace(
  "normalize_pseudo_plot_data",
  "cascade"
)

# normalize_hierarchy_input returns 0 rows when all rows have NA species
na_sp_dt <- data.table::copy(cad_split_dt[1L])
na_sp_dt[, species := NA_character_]
expect_identical(
  nrow(normalize_hierarchy_input(na_sp_dt, type = "analysis")),
  0L
)

# weight_hierarchy_records: MS without intensity, CAD fallback to peak_area,
# CAD without area columns, and all-negative weights
ms_no_int <- data.table::data.table(
  sample = "s1",
  species = "Swertia",
  best_candidate_1 = "PathA",
  best_candidate_2 = "SupA",
  best_candidate_3 = "ClaA"
)
w_ms0 <- weight_hierarchy_records(ms_no_int, type = "analysis", detector = "ms")
expect_identical(w_ms0$weight, 0)

cad_pk_area <- data.table::copy(ms_no_int)
cad_pk_area[, `:=`(integral = NA_real_, peak_area = 42)]
w_pa <- weight_hierarchy_records(
  cad_pk_area,
  type = "analysis",
  detector = "cad"
)
expect_identical(w_pa$weight, 42)

w_no_area <- weight_hierarchy_records(
  ms_no_int,
  type = "analysis",
  detector = "cad"
)
expect_identical(w_no_area$weight, 0)

cad_neg <- data.table::copy(ms_no_int)
cad_neg[, integral := -5]
w_neg <- weight_hierarchy_records(cad_neg, type = "analysis", detector = "cad")
expect_identical(nrow(w_neg), 0L)

# collapse_hierarchy_overflow with only "Other" pathway
only_other_w <- data.table::data.table(
  sample = "s1",
  species = "Swertia",
  pathway = "Other",
  superclass = "Other notAnnotated",
  class = "Other notAnnotated notAnnotated",
  weight = 10
)
col_other <- collapse_hierarchy_overflow(only_other_w)
expect_identical(col_other$l1, "Other")
expect_identical(col_other$weight, 10)

# rollup_hierarchy_tree with rescale = TRUE and zero root total
zero_w <- data.table::data.table(
  sample = "s1",
  species = "Swertia",
  l1 = "PathA",
  l2 = "SupA",
  l3 = "ClaA",
  l4 = "PathA_SupA_ClaA",
  weight = 0
)
roll_zero <- rollup_hierarchy_tree(zero_w, rescale = TRUE)
expect_identical(roll_zero$values, rep(0, nrow(roll_zero)))

# normalize_pseudo_plot_data with empty/flat chromatogram and empty/flat data
empty_chrom <- data.frame(rtime = numeric(0L), intensity = numeric(0L))
flat_chrom <- data.frame(rtime = c(1, 2), intensity = c(0, 0))
empty_dt <- data.table::data.table(
  peak_rt = numeric(0L),
  feature_rt = numeric(0L),
  peak_area = numeric(0L),
  feature_area = numeric(0L),
  best_candidate_1 = character(0L)
)
flat_dt <- data.table::data.table(
  peak_rt = 1,
  feature_rt = 1,
  peak_area = 0,
  feature_area = 0,
  best_candidate_1 = "PathA"
)
np_empty <- normalize_pseudo_plot_data(
  empty_dt,
  empty_chrom,
  fill_col = "best_candidate_1",
  level = "max",
  mode = "pos"
)
expect_identical(nrow(np_empty$dt), 0L)
expect_identical(nrow(np_empty$chrom), 0L)
expect_identical(
  names(np_empty$dt)[names(np_empty$dt) %in% c("x_val", "y_val", "fill_val")],
  c("x_val", "y_val", "fill_val")
)

np_flat <- normalize_pseudo_plot_data(
  flat_dt,
  flat_chrom,
  fill_col = "best_candidate_1",
  level = "max",
  mode = "pos"
)
expect_identical(np_flat$chrom$y_val, c(0, 0))
expect_identical(np_flat$dt$y_val, 0)

na_rt_dt <- data.table::data.table(
  peak_rt = NA_real_,
  feature_rt = NA_real_,
  peak_area = 10,
  feature_area = 10,
  best_candidate_1 = "PathA"
)
np_na_rt <- normalize_pseudo_plot_data(
  na_rt_dt,
  flat_chrom,
  fill_col = "best_candidate_1",
  level = "max",
  mode = "pos"
)
expect_true(all(is.finite(np_na_rt$dt$y_val)))
expect_equal(np_na_rt$dt$y_val, 10, tolerance = 1e-12)

# Edge-case assertions: notConfident features kept apart, literature
# rescale=FALSE, and fractional weights in (0, 1)
nc_dup_dt <- data.table::data.table(
  id = c("s1", "s1"),
  sample = c("s1", "s1"),
  species = c("Swertia", "Swertia"),
  peak_id = c(1L, 1L),
  feature_id = c(1L, 2L),
  smiles_2D = c("C", "CC"),
  inchikey_2D = c("IK1", "IK2"),
  best_candidate_1 = c("notConfident", "notConfident"),
  best_candidate_2 = c("notConfident", "notConfident"),
  best_candidate_3 = c("notConfident", "notConfident"),
  comparison_score = c(0.2, 0.9),
  intensity = c(100, 500),
  integral = c(10, 10)
)
nc_norm <- normalize_hierarchy_input(nc_dup_dt, type = "analysis")
expect_identical(nrow(nc_norm), 2L)

lit_no_rescale <- data.table::data.table(
  sample = c("s1", "s1"),
  species = c("Swertia", "Swertia"),
  best_candidate_1 = c("PathA", "PathB"),
  best_candidate_2 = c("SupA", "SupB"),
  best_candidate_3 = c("ClaA", "ClaB")
)
h_lit_nr <- prepare_hierarchy(
  lit_no_rescale,
  type = "literature",
  rescale = TRUE
)
expect_equal(sum(h_lit_nr[parents == ""]$values), 2, tolerance = 1e-12)

frac_w_dt <- data.table::copy(cad_split_dt[1L])
frac_w_dt[, integral := 0.25]
w_frac <- weight_hierarchy_records(
  frac_w_dt,
  type = "analysis",
  detector = "cad"
)
expect_equal(w_frac$weight, 0.25, tolerance = 1e-12)

# treemaps_progress("special") handles 0, 1, and infraspecific species panels
h_infra <- data.table::copy(h_swertia)[, `:=`(
  sample = "Gentiana",
  species = "Gentiana lutea subsp. symphyandra"
)]
tm_infra <- treemaps_progress(
  xs = "special",
  type = "treemap",
  hierarchies = list(
    Swertia = h_swertia,
    special = data.table::rbindlist(list(h_swertia, h_infra))
  ),
  tables = t_map
)
expect_inherits(plotly::plotly_build(tm_infra$special), "plotly")

h_single_sp <- data.table::copy(h_swertia)[, species := "Swertia"]
expect_identical(length(unique(h_single_sp$species)), 1L)
tm_single <- treemaps_progress(
  xs = "special",
  type = "treemap",
  hierarchies = list(Swertia = h_single_sp, special = h_single_sp),
  tables = t_map,
  show_title = TRUE
)
tm_single_built <- plotly::plotly_build(tm_single$special)
expect_inherits(tm_single_built, "plotly")
expect_true(grepl(
  "Comparative analysis",
  tm_single_built$x$layout$title,
  fixed = TRUE
))
expect_true(grepl("Swertia", tm_single_built$x$layout$title, fixed = TRUE))

tm_zero <- treemaps_progress(
  xs = "special",
  type = "treemap",
  hierarchies = list(special = h_swertia[0L]),
  tables = t_map
)
expect_inherits(plotly::plotly_build(tm_zero$special), "plotly")

# build_ids_hierarchies() with empty comparison returns empty special hierarchy
build_ids_h <- utils::getFromNamespace("build_ids_hierarchies", "cascade")
empty_tab <- data.table::data.table(
  structure = character(0),
  structureLabel = character(0),
  structureImage = character(0),
  taxaLabels = character(0),
  taxa = character(0),
  referencesLabels = character(0),
  references = character(0),
  chemical_pathway = character(0),
  chemical_superclass = character(0),
  chemical_class = character(0)
)
h_empty_comp <- build_ids_h(
  list(TaxA = empty_tab, TaxB = empty_tab),
  comparison = c("TaxA", "TaxB")
)
expect_identical(nrow(h_empty_comp$special), 1L)
expect_true(all(is.na(h_empty_comp$special$species)))

# drop_not_classified_sub() keeps non-leaf nodes and drops orphan leaves
drop_nc_sub <- utils::getFromNamespace("drop_not_classified_sub", "cascade")
nc_parent_tbl <- data.table::data.table(
  parents = c("", "nc_parent"),
  ids = c("nc_parent", "child_a"),
  labels = c("notClassified sub", "ClassA"),
  species = c("Swertia", "Swertia"),
  sample = c("s1", "s1"),
  values = c(5, 5)
)
expect_identical(drop_nc_sub(nc_parent_tbl), nc_parent_tbl)

nc_orphan_tbl <- data.table::data.table(
  parents = c("missing_parent", ""),
  ids = c("nc_leaf", "root_a"),
  labels = c("notClassified sub", "PathA"),
  species = c("Swertia", "Swertia"),
  sample = c("s1", "s1"),
  values = c(2, 10)
)
nc_orphan_out <- drop_nc_sub(nc_orphan_tbl)
expect_identical(nc_orphan_out$ids, "root_a")
expect_identical(nc_orphan_out$values, 10)

nc_fraction_out <- drop_nc_sub(data.table::data.table(
  parents = c("", "path_a", "path_a"),
  ids = c("path_a", "nc_leaf", "class_a"),
  labels = c("PathA", "notClassified sub", "ClassA"),
  species = "Swertia",
  sample = "s1",
  values = c(0.6, 0.2, 0.4)
))
expect_equal(nc_fraction_out$values, c(0.4, 0.4), tolerance = 1e-12)

# A confident feature gets its share of the peak, not the whole peak.
shared_peak <- data.table::data.table(
  sample = "s",
  species = "s",
  peak_id = 1L,
  feature_id = 1:2,
  integral = 1,
  smiles_2D = c("CCO", NA),
  best_candidate_1 = c("Terpenoids", "notAnnotated"),
  best_candidate_2 = c("Mono", "notAnnotated notAnnotated"),
  best_candidate_3 = c("Iridoids", "notAnnotated notAnnotated notAnnotated")
)
h_conf <- utils::getFromNamespace("prepare_hierarchy", "cascade")(
  shared_peak,
  detector = "cad",
  confident_only = TRUE
)
expect_identical(h_conf[parents == ""]$ids, "Terpenoids")
expect_equal(h_conf[parents == ""]$values, 0.5)

# Treemap, sunburst, and bars split a peak equally among all of its features,
# whether or not they are confident or share a structure.
local({
  prepare_plot_2 <- utils::getFromNamespace("prepare_plot_2", "cascade")
  merge_areas <- utils::getFromNamespace("merge_structure_areas", "cascade")
  # Peaks 1 and 2 are within 0.1 min and hold the same structure.
  peaks <- data.table::data.table(
    id = "s",
    sample = "s",
    species = "s",
    mode = "pos",
    peak_id = c(1L, 1L, 1L, 1L, 2L),
    peak_rt_apex = c(1, 1, 1, 1, 1.02),
    peak_area = c(8, 8, 8, 8, 4),
    integral = c(8, 8, 8, 8, 4),
    feature_id = 1:5,
    feature_area = 1,
    rt = 1,
    mz = 100,
    comparison_score = 0.9,
    smiles_2D = c("C", "C", "N", "O", "C"),
    inchikey_2D = c("IK1", "IK1", "IK2", "IK3", "IK1"),
    score_biological = "0.5",
    score_chemical = "0.5",
    score_final = "0.5",
    best_candidate_organism = "s",
    best_candidate_1 = c("A", "A", "notConfident", "notConfident", "A"),
    best_candidate_2 = c("B", "B", rep("notConfident notConfident", 2L), "B"),
    best_candidate_3 = c(
      "C",
      "C",
      rep("notConfident notConfident notConfident", 2L),
      "C"
    )
  )
  treemap <- prepare_hierarchy(peaks, detector = "cad", confident_only = TRUE)
  expect_equal(treemap[parents == "", values], 8)

  sunbursts <- plot_results_2(list(peaks_maj_precor_taxo_cor = peaks))
  root_area <- function(p) {
    trace <- plotly::plotly_build(p)$x$data[[1L]]
    sum(trace$values[trace$parents == ""])
  }
  expect_equal(root_area(sunbursts$sunburst_signal_based_duo), 12)
  expect_equal(root_area(sunbursts$sunburst_conf_signal_based_duo), 8)

  structures <- merge_areas(prepare_plot_2(peaks, confident_only = TRUE))
  expect_equal(structures[order(peak_id), peak_area], c(4, 4))
})

# Minor unique-structure views sum feature_area within each peak_id while
# keeping unpeaked features (peak_id = NA) separate at their retention times.
local({
  prepare_plot_2 <- utils::getFromNamespace("prepare_plot_2", "cascade")
  merge_minor <- utils::getFromNamespace(
    "merge_minor_structure_areas",
    "cascade"
  )
  plot_results_1 <- utils::getFromNamespace("plot_results_1", "cascade")
  min_peaks <- data.table::data.table(
    id = "s",
    sample = "s",
    species = "s",
    mode = "pos",
    peak_id = c(1L, 1L, NA_integer_, NA_integer_),
    peak_rt_apex = c(2, 2, NA_real_, NA_real_),
    peak_area = c(0.001, 0.001, 0.001, 0.001),
    feature_id = 1:4,
    feature_area = c(10, 20, 30, 40),
    rt = c(2.0, 2.01, 5.0, 9.0),
    mz = c(100, 100.001, 200, 200),
    comparison_score = 0.9,
    smiles_2D = c("C", "C", "N", "N"),
    inchikey_2D = c("IK1", "IK1", "IK2", "IK2"),
    score_biological = "0.5",
    score_chemical = "0.5",
    score_final = "0.5",
    best_candidate_organism = "s",
    best_candidate_1 = c("A", "A", "B", "B"),
    best_candidate_2 = c("A1", "A1", "B1", "B1"),
    best_candidate_3 = c("A2", "A2", "B2", "B2")
  )
  prep_min <- prepare_plot_2(min_peaks)
  peaked <- prep_min[!is.na(peak_id)]
  expect_equal(merge_minor(peaked)$feature_area, 30)
  expect_equal(peaked$feature_area, c(10, 20))
  merged <- merge_minor(prep_min)
  expect_identical(nrow(merged), 3L)
  expect_equal(merged[!is.na(peak_id), feature_area], 30)
  expect_equal(
    merged[is.na(peak_id)][order(feature_rt), feature_area],
    c(30, 40)
  )
  expect_equal(
    merged[is.na(peak_id)][order(feature_rt), feature_rt],
    c(5.0, 9.0)
  )

  plots <- plot_results_1(
    list(
      peaks_maj_precor_taxo_cor = min_peaks[!is.na(peak_id)],
      peaks_min_precor_taxo_cor = min_peaks
    ),
    chromatogram = data.table::data.table(
      rtime = c(0, 10),
      intensity = c(0, 1)
    ),
    mode = "pos",
    time_min = 0,
    time_max = 10
  )
  bar_df <- ggplot2::ggplot_build(plots$histograms_unique_min)$data[[2L]]
  expect_identical(nrow(bar_df), 3L)
  expect_equal(sort(bar_df$x), c(2.0, 5.0, 9.0))
  expect_equal(bar_df$y[order(bar_df$x)], c(30, 30, 40) / 40)
})

# Minor views rank/collapse superclasses by feature_area rather than peak_area,
# and build_pseudo_hierarchies() composes special from peaks_maj and peaks_min.
local({
  prepare_plot_2 <- utils::getFromNamespace("prepare_plot_2", "cascade")
  plot_results_1 <- utils::getFromNamespace("plot_results_1", "cascade")
  build_ph <- utils::getFromNamespace("build_pseudo_hierarchies", "cascade")
  min_rank <- data.table::data.table(
    id = "s",
    sample = "s",
    species = "s",
    mode = "pos",
    peak_id = c(NA_integer_, NA_integer_, NA_integer_, NA_integer_, 9L),
    peak_rt_apex = c(NA_real_, NA_real_, NA_real_, NA_real_, 5),
    peak_area = c(0.001, 0.001, 0.001, 0.001, 10),
    feature_id = 1:5,
    feature_area = c(100, 90, 80, 70, 5),
    rt = 1:5,
    mz = 100 + 1:5,
    comparison_score = 0.9,
    smiles_2D = paste0("C", 1:5),
    inchikey_2D = paste0("IK", 1:5),
    score_biological = "0.5",
    score_chemical = "0.5",
    score_final = "0.5",
    best_candidate_organism = "s",
    best_candidate_1 = "Terpenoids",
    best_candidate_2 = paste0("S", 1:5),
    best_candidate_3 = paste0("C", 1:5)
  )
  prep_min <- prepare_plot_2(min_rank, value_col = "feature_area")
  expect_true(all(
    paste0("Terpenoids - S", 1:4) %in% as.character(prep_min$name)
  ))
  expect_true("Terpenoids - Other" %in% as.character(prep_min$name))
  expect_false("Terpenoids - S5" %in% as.character(prep_min$name))
  plots_rank <- plot_results_1(
    list(
      peaks_maj_precor_taxo_cor = min_rank[5L],
      peaks_min_precor_taxo_cor = min_rank
    ),
    chromatogram = data.table::data.table(rtime = c(0, 6), intensity = c(0, 1)),
    mode = "pos",
    time_min = 0,
    time_max = 6
  )
  lvl_conf_min <- levels(plots_rank$histograms_conf_min$layers[[2L]]$data$name)
  expect_false("Terpenoids - S5" %in% lvl_conf_min)
  expect_true("Terpenoids - Other" %in% lvl_conf_min)

  ph <- build_ph(
    list(
      peaks_maj_precor_taxo_cor = min_rank[5L],
      peaks_min_precor_taxo_cor = min_rank
    ),
    detector = "cad",
    target_mode = "pos"
  )
  expect_equal(
    ph$special[sample == "peaks_maj"],
    ph$peaks_maj
  )
  expect_equal(
    ph$special[sample == "peaks_min"],
    ph$peaks_min
  )
})

# Unannotated features absent from annotations keep species so plot_results_2()
# splits peak area across all correlated features before dropping them.
local({
  prepare_comparison <- utils::getFromNamespace("prepare_comparison", "cascade")
  feat_inf <- tempfile(fileext = ".tsv")
  feat_ninf <- tempfile(fileext = ".tsv")
  on.exit(unlink(c(feat_inf, feat_ninf)))
  data.table::fwrite(
    data.table::data.table(
      sample = c("s", "s"),
      peak_id = c(1L, 1L),
      peak_rt_min = c(1, 1),
      peak_rt_apex = c(1.5, 1.5),
      peak_rt_max = c(2, 2),
      peak_area = c(10, 10),
      feature_id = c(1, 2),
      feature_rt = c(1.5, 1.5),
      feature_mz = c(100, 200),
      feature_area = c(5, 5),
      comparison_score = c(0.9, 0.9)
    ),
    feat_inf,
    sep = "\t"
  )
  data.table::fwrite(
    data.table::data.table(
      sample = character(0),
      peak_id = integer(0),
      peak_rt_min = numeric(0),
      peak_rt_apex = numeric(0),
      peak_rt_max = numeric(0),
      peak_area = numeric(0),
      feature_id = integer(0),
      feature_rt = numeric(0),
      feature_mz = numeric(0),
      feature_area = numeric(0),
      comparison_score = numeric(0)
    ),
    feat_ninf,
    sep = "\t"
  )
  cand_one <- data.table::data.table(
    feature_id = 1,
    mode = "pos",
    species = "Gentiana",
    rt = 1.5,
    mz = 100,
    smiles_2D = "C",
    inchikey_2D = "IK1",
    score_biological = "0.5",
    score_chemical = "0.5",
    score_final = "0.8",
    best_candidate_organism = "OtherPlant",
    best_candidate_1 = "Terpenoids",
    best_candidate_2 = "Monoterpenoids",
    best_candidate_3 = "Iridoids"
  )
  cmp <- prepare_comparison(
    features_informed = feat_inf,
    features_not_informed = feat_ninf,
    candidates_confident = cand_one,
    mode = "pos"
  )
  expect_identical(
    cmp$peaks_maj_precor_taxo_cor$species,
    c("Gentiana", "Gentiana")
  )
  sunbursts <- plot_results_2(cmp)
  root_area <- function(p) {
    trace <- plotly::plotly_build(p)$x$data[[1L]]
    sum(trace$values[trace$parents == ""])
  }
  expect_equal(root_area(sunbursts$sunburst_signal_based_duo), 10)
  expect_equal(root_area(sunbursts$sunburst_conf_signal_based_duo), 5)
})

# Superclass collapsing (top 4 + Other) runs AFTER peak-area splitting in both
# build_pseudo_hierarchies() and plot_results_1(), preventing unsplit ranking
# swaps and duplicate "Other" / "<Pathway> Other" children.
local({
  build_ph <- utils::getFromNamespace("build_pseudo_hierarchies", "cascade")
  prepare_plot_2 <- utils::getFromNamespace("prepare_plot_2", "cascade")
  plot_results_1 <- utils::getFromNamespace("plot_results_1", "cascade")
  # Diterpenoids sits on a 10-feature peak (peak_area = 10, split = 1 each -> 1)
  # while Sesquiterpenoids is a 1-feature peak (peak_area = 2, split = 2).
  # Unsplit ranking puts Diterpenoids (10) ahead of Sesquiterpenoids (2),
  # whereas split ranking puts Sesquiterpenoids (2) ahead of Diterpenoids (1).
  dt <- data.table::data.table(
    id = "s",
    sample = "s",
    species = "s",
    mode = "pos",
    peak_id = c(1L, 2L, 3L, 4L, rep(5L, 10L), 6L),
    peak_rt_apex = c(1, 2, 3, 4, rep(5, 10L), 6),
    peak_area = c(8, 7, 6, 2, rep(10, 10L), 0.5),
    integral = c(8, 7, 6, 2, rep(10, 10L), 0.5),
    feature_id = seq_len(15L),
    feature_area = 1,
    rt = c(1, 2, 3, 4, rep(5, 10L), 6),
    mz = 100 + seq_len(15L),
    comparison_score = 0.9,
    smiles_2D = paste0("C", seq_len(15L)),
    inchikey_2D = paste0("IK", seq_len(15L)),
    score_biological = "0.5",
    score_chemical = "0.5",
    score_final = "0.8",
    best_candidate_organism = "s",
    best_candidate_1 = "Terpenoids",
    best_candidate_2 = c(
      "Triterpenoids",
      "Monoterpenoids",
      "Steroids",
      "Sesquiterpenoids",
      "Diterpenoids",
      rep("notConfident notConfident", 9L),
      "Apocarotenoids"
    ),
    best_candidate_3 = "ClassA"
  )
  dt[
    best_candidate_2 == "notConfident notConfident",
    `:=`(
      best_candidate_1 = "notConfident",
      best_candidate_3 = "notConfident notConfident notConfident"
    )
  ]
  dt_min <- data.table::copy(dt[1:6])
  dt_min[, peak_id := NA_integer_]
  dt_min[,
    best_candidate_2 := c(
      "A",
      "B",
      "C",
      "D",
      "E",
      "F"
    )
  ]
  dt_min[, best_candidate_1 := "Terpenoids"]
  ph <- build_ph(
    list(peaks_maj_precor_taxo_cor = dt, peaks_min_precor_taxo_cor = dt_min),
    detector = "cad",
    target_mode = "pos"
  )
  terp_children <- ph$peaks_maj[parents == "Terpenoids", labels]
  expect_true("Sesquiterpenoids" %in% terp_children)
  expect_false("Diterpenoids" %in% terp_children)
  expect_false("Other" %in% terp_children)
  expect_true("Terpenoids Other" %in% terp_children)

  terp_min_children <- ph$peaks_min[parents == "Terpenoids", labels]
  expect_false("Other" %in% terp_min_children)
  expect_true("Terpenoids Other" %in% terp_min_children)

  pp2 <- prepare_plot_2(dt, confident_only = TRUE)
  expect_true("Sesquiterpenoids" %in% pp2$best_candidate_2)
  expect_false("Diterpenoids" %in% pp2$best_candidate_2)
  expect_true("Other" %in% pp2$best_candidate_2)

  chrom <- data.table::data.table(rtime = c(0, 7), intensity = c(0, 1))
  p1 <- plot_results_1(
    list(peaks_maj_precor_taxo_cor = dt, peaks_min_precor_taxo_cor = dt_min),
    chromatogram = chrom,
    mode = "pos",
    time_min = 0,
    time_max = 7
  )
  p1_data <- p1$histograms_conf_maj$layers[[2L]]$data
  expect_true("Sesquiterpenoids" %in% p1_data$best_candidate_2)
  expect_false("Diterpenoids" %in% p1_data$best_candidate_2)
})

# Duplicate feature_id rows across multiple peak_ids are collapsed once in
# minor plot preparation, minor unique/taxo/conf bars, and treemaps$peaks_min.
local({
  prepare_plot_2 <- utils::getFromNamespace("prepare_plot_2", "cascade")
  plot_results_1 <- utils::getFromNamespace("plot_results_1", "cascade")
  build_ph <- utils::getFromNamespace("build_pseudo_hierarchies", "cascade")

  dup_min <- data.table::data.table(
    id = "s",
    sample = "s",
    species = "s",
    mode = "pos",
    peak_id = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, NA_integer_),
    peak_rt_apex = c(2, 2.2, 2.4, 3, 4, 5, 6, NA_real_),
    peak_area = rep(0.001, 8L),
    feature_id = c(1L, 1L, 1L, 2L, 3L, 4L, 5L, 6L),
    feature_area = c(100, 100, 100, 60, 50, 40, 30, 80),
    rt = c(2.1, 2.1, 2.1, 3, 4, 5, 6, 8),
    mz = c(100, 100, 100, 200, 300, 400, 500, 600),
    comparison_score = c(0.2, 0.7, 0.4, 0.3, 0.3, 0.3, 0.3, NA_real_),
    smiles_2D = c("C1", "C1", "C1", "C2", "C3", "C4", "C5", "C6"),
    inchikey_2D = c("IK1", "IK1", "IK1", "IK2", "IK3", "IK4", "IK5", "IK6"),
    score_biological = "0.5",
    score_chemical = "0.5",
    score_final = "0.8",
    best_candidate_organism = "s",
    best_candidate_1 = "Terpenoids",
    best_candidate_2 = c("S1", "S1", "S1", "S2", "S3", "S4", "S5", "S6"),
    best_candidate_3 = "ClassA"
  )

  prep_min <- prepare_plot_2(dup_min, value_col = "feature_area")
  expect_identical(nrow(prep_min), 6L)
  expect_identical(prep_min[feature_id == 1L, peak_id], 2L)
  expect_equal(unique(prep_min$sum), 360)

  plots <- plot_results_1(
    list(
      peaks_maj_precor_taxo_cor = dup_min[2L],
      peaks_min_precor_taxo_cor = dup_min
    ),
    chromatogram = data.table::data.table(rtime = c(0, 9), intensity = c(0, 1)),
    mode = "pos",
    time_min = 0,
    time_max = 9
  )
  for (nm in c(
    "histograms_taxo_min",
    "histograms_conf_min",
    "histograms_unique_min",
    "histograms_unique_conf_min"
  )) {
    bar_df <- ggplot2::ggplot_build(plots[[nm]])$data[[2L]]
    expect_identical(nrow(bar_df), 6L)
    expect_equal(max(bar_df$y), 1)
    expect_equal(bar_df$y[abs(bar_df$x - 2.1) < 1e-9], 1)
  }

  ph <- build_ph(
    list(
      peaks_maj_precor_taxo_cor = dup_min[2L],
      peaks_min_precor_taxo_cor = dup_min
    ),
    detector = "cad",
    target_mode = "pos"
  )
  expect_equal(sum(ph$peaks_min[parents == "", values]), 6)
})

# Cross-view area conservation: hierarchy rollup, sunburst, and pseudo views
local({
  dt_cons <- data.table::data.table(
    sample = rep("S1", 6L),
    species = rep("Swertia chirayita", 6L),
    mode = rep("pos", 6L),
    peak_id = c(1L, 1L, 2L, 2L, 3L, 3L),
    peak_rt_apex = c(2.0, 2.0, 5.0, 5.0, 8.0, 8.0),
    peak_area = c(100, 100, 60, 60, 40, 40),
    integral = c(100, 100, 60, 60, 40, 40),
    feature_id = 1L:6L,
    rt = c(2.0, 2.0, 5.0, 5.0, 8.0, 8.0),
    mz = c(100, 200, 300, 400, 500, 600),
    comparison_score = rep(0.95, 6L),
    intensity = c(50, 50, 30, 30, 20, 20),
    feature_area = c(50, 50, 30, 30, 20, 20),
    smiles_2D = c("C1", "C2", "C3", "C4", "C5", "C6"),
    inchikey_2D = paste0("IK", 1L:6L),
    score_biological = rep("0.9", 6L),
    score_chemical = rep("0.9", 6L),
    score_final = rep("0.9", 6L),
    best_candidate_organism = rep("Swertia chirayita", 6L),
    best_candidate_1 = c("PW1", "PW1", "PW2", "PW3", "PW4", "PW5"),
    best_candidate_2 = c("S1", "S2", "S3", "S4", "S5", "S6"),
    best_candidate_3 = c("C1", "C2", "C3", "C4", "C5", "C6")
  )
  expected_total <- 200

  h_tbl <- prepare_hierarchy(
    dt_cons,
    type = "analysis",
    detector = "cad",
    rescale = FALSE
  )
  expect_equal(
    sum(h_tbl[parents == "", values]),
    expected_total,
    tolerance = 1e-12
  )
  # Every internal node equals exact sum of its children
  parent_ids <- unique(h_tbl[nzchar(parents), parents])
  for (pid in parent_ids) {
    p_val <- h_tbl[ids == pid, values]
    c_sum <- sum(h_tbl[parents == pid, values])
    expect_equal(c_sum, p_val, tolerance = 1e-12)
  }

  # Rescaled hierarchy sums strictly to 1
  h_rescaled <- prepare_hierarchy(
    dt_cons,
    type = "analysis",
    detector = "cad",
    rescale = TRUE
  )
  expect_equal(sum(h_rescaled[parents == "", values]), 1.0, tolerance = 1e-12)

  # Sunburst preparation matches total peak area
  p2_cons <- prepare_plot_2(dt_cons)
  expect_equal(sum(p2_cons$peak_area), expected_total, tolerance = 1e-12)
  grp_totals <- unique(p2_cons[, list(group, sum)])
  expect_equal(sum(grp_totals$sum), expected_total, tolerance = 1e-12)

  # Pseudochromatogram area conservation (maj view normalized to max peak area)
  plot_r1 <- utils::getFromNamespace("plot_results_1", "cascade")
  plots_cons <- plot_r1(
    list(
      peaks_maj_precor_taxo_cor = dt_cons,
      peaks_min_precor_taxo_cor = dt_cons[0L]
    ),
    chromatogram = data.table::data.table(
      rtime = c(0, 10),
      intensity = c(0, 1)
    ),
    mode = "pos",
    time_min = 0,
    time_max = 10
  )
  bar_maj <- ggplot2::ggplot_build(plots_cons$histograms_conf_maj)$data[[2L]]
  peak_tops <- tapply(bar_maj$y, bar_maj$x, max)
  expect_equal(
    sum(peak_tops) * max(dt_cons$peak_area),
    expected_total,
    tolerance = 1e-12
  )
})
