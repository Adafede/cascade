library(tinytest)
library(cascade)

y_as_na <- utils::getFromNamespace("y_as_na", "cascade")
dt_left_join <- utils::getFromNamespace("dt_left_join", "cascade")
dt_inner_join <- utils::getFromNamespace("dt_inner_join", "cascade")
p_acn_i <- utils::getFromNamespace("p_acn_i", "cascade")
predict_response <- utils::getFromNamespace("predict_response", "cascade")
molinfo <- utils::getFromNamespace("molinfo", "cascade")
keep_best_candidates <- utils::getFromNamespace(
  "keep_best_candidates",
  "cascade"
)
make_confident <- utils::getFromNamespace("make_confident", "cascade")
make_other <- utils::getFromNamespace("make_other", "cascade")
no_other <- utils::getFromNamespace("no_other", "cascade")
make_no_stereo <- utils::getFromNamespace("make_no_stereo", "cascade")
make_chromatographiable <- utils::getFromNamespace(
  "make_chromatographiable",
  "cascade"
)
prepare_comparison <- utils::getFromNamespace("prepare_comparison", "cascade")

expect_identical(
  y_as_na(factor(c("a", "", "b")), ""),
  c("a", NA_character_, "b")
)
expect_identical(
  y_as_na(c("x", "none", NA_character_), "none"),
  c("x", NA_character_, NA_character_)
)

dx <- data.table::data.table(
  id_x = c("b", "a", "c"),
  shared = c(1L, 1L, 1L),
  val = c(10, 20, 30)
)
dy <- data.table::data.table(
  id_y = c("a", "b", "d"),
  shared = c(1L, 1L, 1L),
  val = c(100, 200, 400),
  extra = c("A", "B", "D")
)

# Named by with mixed named/unnamed elements + colliding column 'val'
lj <- dt_left_join(
  dx,
  dy,
  by = c("id_x" = "id_y", "shared"),
  suffix = c("_left", "_right")
)
expect_identical(
  names(lj),
  c("id_x", "shared", "val_left", "val_right", "extra")
)
expect_identical(lj$id_x, c("b", "a", "c"))
expect_identical(lj$val_left, c(10, 20, 30))
expect_identical(lj$val_right, c(200, 100, NA_real_))
expect_identical(lj$extra, c("B", "A", NA_character_))

ij <- dt_inner_join(
  dx,
  dy,
  by = c("id_x" = "id_y", "shared"),
  suffix = c("_left", "_right")
)
expect_identical(ij$id_x, c("a", "b"))
expect_identical(ij$val_left, c(20, 10))
expect_identical(ij$val_right, c(100, 200))

# Natural join (by = NULL)
nat_lj <- dt_left_join(
  data.table::data.table(k = c(2L, 1L), x = c("b", "a")),
  data.table::data.table(k = c(1L, 2L), y = c("A", "B")),
  by = NULL
)
expect_identical(nat_lj$k, c(2L, 1L))
expect_identical(nat_lj$y, c("B", "A"))

expect_equal(
  p_acn_i(c(0, 1, 2), q1 = 2, q2 = -3, q3 = 5),
  c(5, 4, 7),
  tolerance = 1e-12
)
expect_silent(
  na_resp <- predict_response(
    acn = c(20, 50, 80),
    peak_area = c(-5, 0, NA_real_)
  )
)
expect_identical(na_resp, c(0, 0, NA_real_))
# Independent oracles: coefficients for which the inverse model has a known
# closed form (response = sqrt(peak_area / 4), and peak_area^(1 / (0.01 acn))).
zero_coefs <- list(
  p1q1 = 0,
  p1q2 = 0,
  p1q3 = 0,
  p2q1 = 0,
  p2q2 = 0,
  p2q3 = 0,
  p3q1 = 0,
  p3q2 = 0,
  p3q3 = 0
)
sqrt_coefs <- utils::modifyList(zero_coefs, list(p2q3 = 2, p3q3 = log(4)))
expect_equal(
  do.call(
    predict_response,
    c(list(acn = 50, peak_area = c(4, 100, 400)), sqrt_coefs)
  ),
  c(1, 5, 10),
  tolerance = 1e-12
)
lin_coefs <- utils::modifyList(zero_coefs, list(p2q2 = 0.01))
expect_equal(
  do.call(
    predict_response,
    c(list(acn = c(50, 100), peak_area = c(3, 3)), lin_coefs)
  ),
  c(9, 3),
  tolerance = 1e-12
)

# Default coefficients: where a value is returned it is finite, positive and
# increasing in peak_area; where 2 * p1 + p2 <= 0 (low ACN) the corrected
# response would decrease with peak area, so NA is returned with a warning.
areas <- c(1e2, 1e3, 1e4, 1e5)
for (acn_hi in c(75, 80, 90, 100)) {
  resp_hi <- predict_response(acn = acn_hi, peak_area = areas)
  expect_true(all(is.finite(resp_hi) & resp_hi > 0))
  expect_true(all(diff(resp_hi) > 0))
}
expect_warning(
  resp_lo <- predict_response(acn = c(10, 30, 50, 70), peak_area = 1000),
  pattern = "not increasing in peak area"
)
expect_true(all(is.na(resp_lo)))

# The ~71% ACN root quoted in the documentation follows from the defaults
dflt <- lapply(
  formals(predict_response)[paste0(
    rep(c("p1", "p2"), each = 3L),
    c("q1", "q2", "q3")
  )],
  eval
)
denom_fn <- function(a) {
  2 *
    p_acn_i(a, q1 = dflt$p1q1, q2 = dflt$p1q2, q3 = dflt$p1q3) +
    p_acn_i(a, q1 = dflt$p2q1, q2 = dflt$p2q2, q3 = dflt$p2q3)
}
expect_equal(
  round(stats::uniroot(denom_fn, c(0, 100), tol = 1e-8)$root),
  71
)

mi <- molinfo("CCO")
expect_true(grepl(
  "https://www.simolecule.com/cdkdepict/depict/bot/svg\\?smi=CCO",
  mi
))

raw_cand <- data.table::data.table(
  feature_id = c(1L, 1L, 2L, 3L, 4L),
  feature_mz = c("300.1|300.1", "300.1", "400.2", "500.3", "600.4"),
  feature_rt = c("5.0", "5.0", "6.0", "7.0", "8.0"),
  candidate_structure_smiles_no_stereo = c("C=C|C=O", "C=O", "", "CCC", "CCCC"),
  candidate_structure_inchikey_connectivity_layer = c(
    "IK1|IK2",
    "IK2",
    "",
    "IK3",
    "IK4"
  ),
  candidate_structure_molecular_formula = c(
    "C2H4",
    "CH2O",
    "",
    "C3H8",
    "C4H10"
  ),
  candidate_count_similarity_peaks_matched = c("5", "4", "", "3", "6"),
  candidate_score_similarity = c("0.9", "0.8", "", "0.7", "0.95"),
  score_initial = c("0.9", "0.8", "", "0.7", "0.95"),
  score_biological = c("0.5", "0.9", "", "0.5", "0.8"),
  score_chemical = c("0.5", "0.9", "", "0.5", "0.8"),
  score_final = c("0.4", "0.95", "", "0.6", "0.85"),
  candidate_structure_organism_occurrence_closest = c(
    "Swertia",
    "Swertia",
    "",
    "Gentiana",
    "Swertia"
  ),
  feature_pred_tax_npc_01pat_val = c(
    "Terpenoids",
    "Terpenoids",
    "Alkaloids",
    "Shikimates",
    "Polyketides"
  ),
  feature_pred_tax_npc_02sup_val = c(
    "Mono",
    "Mono",
    "Indole",
    "Flavonoids",
    "Macrolides"
  ),
  feature_pred_tax_npc_03cla_val = c(
    "Iridoids",
    "Iridoids",
    "Simple",
    "Flavones",
    "Ansamycins"
  ),
  feature_pred_tax_npc_01pat_score = c("0.9", "0.9", "0.8", "0.7", "0.9"),
  feature_pred_tax_npc_02sup_score = c("0.9", "0.9", "0.8", "0.7", "0.9"),
  feature_pred_tax_npc_03cla_score = c("0.9", "0.9", "0.8", "0.7", "0.9"),
  candidate_structure_tax_npc_01pat = c(
    "Terpenoids or Polyketides",
    "Alkaloids or Other",
    "",
    "",
    "Terpenoids"
  ),
  candidate_structure_tax_npc_02sup = c(
    "Monoterpenoids",
    "Indole or Other",
    "",
    "",
    ""
  ),
  candidate_structure_tax_npc_03cla = c(
    "Secoiridoids",
    "Simple indole",
    "",
    "",
    ""
  )
)
# Without rank_final column: feature 1 should pick row 2 (score_final = 0.95 >
# 0.4)
kbc_no_rk <- keep_best_candidates(raw_cand)
expect_identical(nrow(kbc_no_rk), 4L)
expect_identical(kbc_no_rk[feature_id == "1"]$smiles_2D, "C=O")
expect_identical(
  kbc_no_rk[feature_id == "1"]$best_candidate_1,
  "Alkaloids or Other"
)
expect_identical(
  kbc_no_rk[feature_id == "1"]$best_candidate_2,
  "Indole or Other"
)
# Feature 2 has empty smiles -> notAnnotated
expect_identical(kbc_no_rk[feature_id == "2"]$best_candidate_1, "notAnnotated")
expect_identical(
  kbc_no_rk[feature_id == "2"]$best_candidate_2,
  "notAnnotated notAnnotated"
)
expect_identical(
  kbc_no_rk[feature_id == "2"]$best_candidate_3,
  "notAnnotated notAnnotated notAnnotated"
)
# Feature 3 has smiles but empty classes -> notClassified
expect_identical(kbc_no_rk[feature_id == "3"]$best_candidate_1, "notClassified")
expect_identical(
  kbc_no_rk[feature_id == "3"]$best_candidate_2,
  "notClassified notClassified"
)
expect_identical(
  kbc_no_rk[feature_id == "3"]$best_candidate_3,
  "notClassified notClassified notClassified"
)
# Feature 4 has best_candidate_1 = Terpenoids, but empty 2 & 3
expect_identical(kbc_no_rk[feature_id == "4"]$best_candidate_1, "Terpenoids")
expect_identical(
  kbc_no_rk[feature_id == "4"]$best_candidate_2,
  "Terpenoids notClassified"
)
expect_identical(
  kbc_no_rk[feature_id == "4"]$best_candidate_3,
  "Terpenoids notClassified notClassified"
)

# With rank_final column: rank_final = 1 overrides lower score_final
raw_cand_rk <- data.table::copy(raw_cand)
raw_cand_rk[, rank_final := c("1", "2", "1", "1", "1")]
kbc_rk <- keep_best_candidates(raw_cand_rk)
expect_identical(kbc_rk[feature_id == "1"]$smiles_2D, "C=C")
expect_identical(
  kbc_rk[feature_id == "1"]$best_candidate_1,
  "Terpenoids or Polyketides"
)

# Different structures tied at the top rank do not identify one: the feature
# is not confident. A multi-class label of a single top candidate is kept.
tied_cand <- data.table::copy(raw_cand[c(1L, 5L)])
tied_cand[, `:=`(
  rank_final = c("1|1", "1"),
  candidate_structure_tax_npc_01pat = c(
    "Alkaloids|Terpenoids",
    "Alkaloids or Terpenoids"
  )
)]
kbc_tied <- keep_best_candidates(tied_cand)
expect_identical(
  kbc_tied$best_candidate_1,
  c("notConfident", "Alkaloids or Terpenoids")
)
expect_identical(kbc_tied$smiles_2D, c("C=C", "CCCC"))
# TIMA can also write one row per candidate.
raw_cand_rk[, rank_final := "1"]
expect_identical(
  keep_best_candidates(raw_cand_rk)[feature_id == "1"]$best_candidate_1,
  "notConfident"
)

mc_in <- data.table::data.table(
  score_final = c("0.5", "0.4999", NA_character_),
  best_candidate_1 = c("A", "B", "C"),
  best_candidate_2 = c("A2", "B2", "C2"),
  best_candidate_3 = c("A3", "B3", "C3")
)
mc_out <- make_confident(mc_in, score = 0.5)
expect_identical(mc_out$best_candidate_1, c("A", "notConfident", NA_character_))
expect_identical(
  mc_out$best_candidate_2,
  c("A2", "notConfident notConfident", NA_character_)
)
expect_identical(
  mc_out$best_candidate_3,
  c("A3", "notConfident notConfident notConfident", NA_character_)
)

# Empty table branch
empty_mo <- make_other(data.table::data.table())
expect_identical(nrow(empty_mo), 0L)

# Top-4 superclass retention per pathway, 5th+ collapsed into "Other"
mo_in <- data.table::data.table(
  smiles_2D = paste0("S", 1:6),
  inchikey_2D = paste0("IK", 1:6),
  best_candidate_1 = rep("Terpenoids", 6L),
  best_candidate_2 = c("Sup1", "Sup2", "Sup3", "Sup4", "Sup5", "Sup6"),
  best_candidate_3 = paste0("Cla", 1:6),
  custom_area = c(100, 90, 80, 70, 20, 10)
)
mo_out <- make_other(mo_in, value = "custom_area")
expect_identical(
  mo_out[order(-custom_area)]$best_candidate_2,
  c("Sup1", "Sup2", "Sup3", "Sup4", "Other", "Other")
)

no_in <- data.table::data.table(
  best_candidate_1 = c(
    "Alkaloids",
    "notAnnotated",
    "notClassified",
    "notConfident",
    NA_character_
  )
)
expect_identical(no_other(no_in)$best_candidate_1, "Alkaloids")

ns_in <- data.table::data.table(
  taxon = c("T1", "T1", "T1"),
  structure = c("Q1", "Q2", "Q3"),
  structure_smiles_2D = c("C=C", "C=C", "C=O"),
  reference_doi = c("10.1/a", "10.1/a", "10.1/a")
)
ns_out <- make_no_stereo(ns_in)
expect_identical(nrow(ns_out), 2L)
expect_false("structure_smiles_2D" %in% names(ns_out))

# Stereoisomers reported in different references are one 2D structure,
# whatever the row order; structures without a 2D SMILES stay distinct.
ns_refs <- data.table::data.table(
  taxon = "T1",
  structure = c("Q2", "Q1", "Q1"),
  structure_smiles_2D = "C=C",
  reference_doi = c("10.1/b", "10.1/b", "10.1/a")
)
expect_identical(unique(make_no_stereo(ns_refs)$structure), "Q2")
ns_na <- data.table::data.table(
  taxon = "T1",
  structure = c("Q1", "Q2"),
  structure_smiles_2D = NA_character_,
  reference_doi = "10.1/a"
)
expect_identical(make_no_stereo(ns_na)$structure, c("Q1", "Q2"))

mc_struct <- data.table::data.table(
  id = 1:9,
  structure_exact_mass = c(50, 49.999, 1500, 1500.001, 500, 500, 500, 500, 500),
  structure_xlogp = c(2, 2, 2, 2, -1, -1.001, 6, 6.001, 0)
)
mc_filt <- make_chromatographiable(
  mc_struct,
  mass_min = 50,
  mass_max = 1500,
  logp_min = -1,
  logp_max = 6
)
expect_identical(mc_filt$id, c(1L, 3L, 5L, 7L, 9L))

local({
  tmp_inf <- tempfile(fileext = ".tsv")
  tmp_ninf <- tempfile(fileext = ".tsv")
  on.exit(unlink(c(tmp_inf, tmp_ninf)), add = TRUE)

  # Peak 1: feature 1 has exact species match (Swertia chirayita), feature 2
  # has genus match (Swertia) -> only feature 1 kept
  # Peak 2: feature 3 has genus match (Swertia) but correlates poorly, feature 4
  # has unrelated organism (Gentiana) -> only feature 4 kept
  # Peak 3: feature 5 & 6 have unrelated organisms -> both kept (sum == 0)
  # Peak 4: feature 7 has comparison_score = 0.5 < min_similarity_prefilter
  # (0.6) -> moved to peaks_min_precor
  inf_dt <- data.table::data.table(
    sample = rep("s1", 7L),
    peak_id = c(1L, 1L, 2L, 2L, 3L, 3L, 4L),
    peak_rt_min = c(1, 1, 2, 2, 3, 3, 4),
    peak_rt_apex = c(1.5, 1.5, 2.5, 2.5, 3.5, 3.5, 4.5),
    peak_rt_max = c(2, 2, 3, 3, 4, 4, 5),
    peak_area = rep(100, 7L),
    feature_id = 1:7,
    feature_rt = c(1.5, 1.5, 2.5, 2.5, 3.5, 3.5, 4.5),
    feature_mz = seq(100, 700, by = 100),
    feature_area = rep(1000, 7L),
    comparison_score = c(0.9, 0.85, 0.6, 0.9, 0.8, 0.88, 0.5)
  )
  ninf_dt <- data.table::data.table(
    sample = "s1",
    peak_id = NA_integer_,
    peak_rt_min = NA_real_,
    peak_rt_apex = NA_real_,
    peak_rt_max = NA_real_,
    peak_area = NA_real_,
    feature_id = 8L,
    feature_rt = 9.0,
    feature_mz = 800,
    feature_area = 500,
    comparison_score = NA_real_
  )
  data.table::fwrite(inf_dt, tmp_inf, sep = "\t")
  data.table::fwrite(ninf_dt, tmp_ninf, sep = "\t")

  cand_conf <- data.table::data.table(
    feature_id = 1:8,
    rt = c(1.5, 1.5, 2.5, 2.5, 3.5, 3.5, 4.5, 9.0),
    mz = seq(100, 800, by = 100),
    smiles_2D = paste0("C", 1:8),
    inchikey_2D = paste0("IK", 1:8),
    best_candidate_1 = rep("Terpenoids", 8L),
    best_candidate_2 = rep("Monoterpenoids", 8L),
    best_candidate_3 = rep("Secoiridoids", 8L),
    best_candidate_organism = c(
      "Swertia chirayita",
      "Swertia",
      "Swertia",
      "Gentiana",
      "Gentiana",
      "Arabidopsis",
      "Swertia chirayita",
      "Swertia chirayita"
    ),
    species = rep("Swertia chirayita", 8L),
    score_biological = rep(0.9, 8L),
    score_chemical = rep(0.9, 8L),
    score_final = rep(0.9, 8L),
    mode = rep("pos", 8L)
  )

  comp_res <- prepare_comparison(
    features_informed = tmp_inf,
    features_not_informed = tmp_ninf,
    candidates_confident = cand_conf,
    min_similarity_prefilter = 0.6,
    min_similarity_filter = 0.8,
    mode = "pos",
    correct_acn = TRUE
  )
  expect_identical(comp_res$peaks_maj_precor$feature_id, as.numeric(1:6))
  expect_identical(comp_res$peaks_maj_precor_taxo_cor$feature_id, c(1, 4, 5, 6))
  # These peaks elute at 5-15% ACN, where the default coefficients would make
  # the corrected area decrease with peak area: they are set to NA
  expect_true(all(is.na(comp_res$peaks_maj$peak_area)))

  # Empty peaks_maj_precor branch (min_similarity_prefilter = 0.99)
  comp_empty <- prepare_comparison(
    features_informed = tmp_inf,
    features_not_informed = tmp_ninf,
    candidates_confident = cand_conf,
    min_similarity_prefilter = 0.99,
    min_similarity_filter = 0.99,
    mode = "pos",
    correct_acn = FALSE
  )
  expect_identical(nrow(comp_empty$peaks_maj_precor_taxo_cor), 0L)
  # Features outside peaks carry the default area as their integral
  expect_false(anyNA(comp_empty$peaks_min$integral))
  expect_equal(comp_empty$peaks_min$integral, comp_empty$peaks_min$peak_area)

  # Literal matching prevents regex failure on bracketed organism names
  cand_bracket <- data.table::copy(cand_conf)
  cand_bracket[, best_candidate_organism := "[Candida] glabrata"]
  cand_bracket[, species := "[Candida] glabrata"]
  comp_bracket <- prepare_comparison(
    features_informed = tmp_inf,
    features_not_informed = tmp_ninf,
    candidates_confident = cand_bracket,
    min_similarity_prefilter = 0.6,
    min_similarity_filter = 0.8,
    mode = "pos",
    correct_acn = FALSE
  )
  expect_true(all(comp_bracket$peaks_maj_precor_taxo_cor$taxo == 1))
})

# Multi-peak overlapping features stay out of minor tables once kept in major,
# and excluded multi-peak features keep only their best-correlating peak row.
local({
  prepare_comparison <- utils::getFromNamespace("prepare_comparison", "cascade")
  tmp_inf <- tempfile(fileext = ".tsv")
  tmp_ninf <- tempfile(fileext = ".tsv")
  on.exit(unlink(c(tmp_inf, tmp_ninf)), add = TRUE)

  inf_dt <- data.table::data.table(
    sample = rep("s1", 5L),
    peak_id = c(1L, 2L, 1L, 2L, 3L),
    peak_rt_min = c(1, 2, 1, 2, 3),
    peak_rt_apex = c(1.5, 2.5, 1.5, 2.5, 3.5),
    peak_rt_max = c(2, 3, 2, 3, 4),
    peak_area = rep(100, 5L),
    feature_id = c(1L, 1L, 2L, 2L, 2L),
    feature_rt = c(1.6, 1.6, 2.4, 2.4, 2.4),
    feature_mz = c(100, 100, 200, 200, 200),
    feature_area = c(1000, 1000, 500, 500, 500),
    comparison_score = c(0.92, 0.30, 0.20, 0.55, 0.40)
  )
  ninf_dt <- data.table::data.table(
    sample = "s1",
    peak_id = NA_integer_,
    peak_rt_min = NA_real_,
    peak_rt_apex = NA_real_,
    peak_rt_max = NA_real_,
    peak_area = NA_real_,
    feature_id = 3L,
    feature_rt = 9.0,
    feature_mz = 300,
    feature_area = 250,
    comparison_score = NA_real_
  )
  data.table::fwrite(inf_dt, tmp_inf, sep = "\t")
  data.table::fwrite(ninf_dt, tmp_ninf, sep = "\t")

  cand_conf <- data.table::data.table(
    feature_id = 1:3,
    rt = c(1.6, 2.4, 9.0),
    mz = c(100, 200, 300),
    smiles_2D = c("C1", "C2", "C3"),
    inchikey_2D = c("IK1", "IK2", "IK3"),
    best_candidate_1 = "Terpenoids",
    best_candidate_2 = "Monoterpenoids",
    best_candidate_3 = "Secoiridoids",
    best_candidate_organism = "Swertia chirayita",
    species = "Swertia chirayita",
    score_biological = 0.9,
    score_chemical = 0.9,
    score_final = 0.9,
    mode = "pos"
  )

  cmp <- prepare_comparison(
    features_informed = tmp_inf,
    features_not_informed = tmp_ninf,
    candidates_confident = cand_conf,
    min_similarity_prefilter = 0.6,
    min_similarity_filter = 0.8,
    mode = "pos",
    correct_acn = FALSE
  )
  expect_identical(cmp$peaks_maj_precor_taxo_cor$feature_id, 1)
  expect_identical(cmp$peaks_maj_precor_taxo_cor$peak_id, 1L)
  expect_false(1 %in% cmp$peaks_min_precor$feature_id)
  expect_false(1 %in% cmp$peaks_min_precor_taxo_cor$feature_id)
  expect_identical(sort(cmp$peaks_min_precor_taxo_cor$feature_id), c(2, 3))
  expect_identical(
    cmp$peaks_min_precor_taxo_cor[feature_id == 2, peak_id],
    2
  )
})

organism_matches <- utils::getFromNamespace("organism_matches", "cascade")
expect_identical(
  organism_matches(
    c("Swertia chirayita", "Swertia", "Aster", "Swertia perennis", NA),
    c(
      "Swertia chirayita",
      "Swertia chirayita",
      "Asteriscus maritimus",
      "Swertia chirayita",
      "Swertia chirayita"
    )
  ),
  c(TRUE, TRUE, FALSE, FALSE, FALSE)
)

# as_numeric_clean() converts valid strings without warnings
as_numeric_clean <- utils::getFromNamespace("as_numeric_clean", "cascade")
expect_silent(
  anc_res <- as_numeric_clean(c("1.5", "-2e-3", "Inf", "", "NA", "abc", NA))
)
expect_equal(anc_res[1:3], c(1.5, -0.002, Inf), tolerance = 1e-12)
expect_true(all(is.na(anc_res[4:7])))
expect_identical(as_numeric_clean(factor(c("10", "bad"))), c(10, NA_real_))
expect_identical(as_numeric_clean(character(0L)), numeric(0L))

# make_other() keeps top 4 distinct superclasses without duplicating shared
# classes
mo_multi <- data.table::data.table(
  smiles_2D = paste0("S", 1:7),
  inchikey_2D = paste0("IK", 1:7),
  best_candidate_1 = rep("Terpenoids", 7L),
  best_candidate_2 = c(
    "Sup1",
    "Sup1",
    "Sup2",
    "Sup3",
    "Sup4",
    "Sup5",
    "Sup6"
  ),
  best_candidate_3 = c(
    "SharedClass",
    "Cla1b",
    "Cla2",
    "Cla3",
    "Cla4",
    "SharedClass",
    "Cla6"
  ),
  peak_area = c(50, 50, 90, 80, 70, 20, 10)
)
mo_multi_out <- make_other(mo_multi)
expect_identical(nrow(mo_multi_out), 7L)
expect_equal(sum(mo_multi_out$peak_area), sum(mo_multi$peak_area))
expect_identical(
  sort(unique(mo_multi_out$best_candidate_2)),
  c("Other", "Sup1", "Sup2", "Sup3", "Sup4")
)
expect_error(make_other(mo_multi, value = "missing_col"), pattern = "not found")

# predict_response() warns and returns NA_real_ at the ~70.9% ACN pole
acn_pole <- (0.00142 + sqrt(0.00142^2 + 4 * 0.00004 * 0.10061)) / 0.00008
expect_warning(
  pole_val <- predict_response(
    acn = c(80, acn_pole, 71),
    peak_area = c(100, 100, 100)
  ),
  pattern = "ACN response model"
)
expect_true(is.finite(pole_val[1L]))
expect_true(is.na(pole_val[2L]))
expect_true(is.na(pole_val[3L]))

# predict_response() domain bounds, extrapolation flag, and non-finite guards
expect_warning(
  oob_val <- predict_response(
    acn = c(-5, 80, 110),
    peak_area = c(100, 100, 100)
  ),
  pattern = "outside calibrated domain"
)
expect_true(is.na(oob_val[1L]))
expect_true(is.finite(oob_val[2L]))
expect_true(is.na(oob_val[3L]))

expect_warning(
  custom_bnd <- predict_response(
    acn = c(50, 85),
    peak_area = c(100, 100),
    acn_bounds = c(75, 100)
  ),
  pattern = "outside calibrated domain"
)
expect_true(is.na(custom_bnd[1L]))
expect_true(is.finite(custom_bnd[2L]))

expect_silent(
  extrap_val <- predict_response(
    acn = 110,
    peak_area = 100,
    allow_extrapolation = TRUE
  )
)
expect_true(is.finite(extrap_val))

expect_warning(
  nf_val <- predict_response(acn = c(50, 50), peak_area = c(Inf, NaN)),
  pattern = "ACN response model"
)
expect_true(all(is.na(nf_val)))
expect_identical(
  predict_response(acn = 50, peak_area = numeric(0L)),
  numeric(0L)
)
expect_error(predict_response(acn = "50", peak_area = 100), pattern = "numeric")
expect_error(
  predict_response(acn = 50, peak_area = 100, acn_bounds = c(100, 0)),
  pattern = "acn_bounds"
)
expect_error(
  predict_response(acn = 50, peak_area = 100, allow_extrapolation = NA),
  pattern = "allow_extrapolation"
)
expect_error(
  predict_response(acn = c(20, 50), peak_area = c(1, 2, 3)),
  pattern = "compatible lengths"
)

# TIMA candidate filtering helpers
eval_tima_candidate_filter <- utils::getFromNamespace(
  "eval_tima_candidate_filter",
  "cascade"
)
split_pipe_column <- utils::getFromNamespace("split_pipe_column", "cascade")
expand_pipe_column <- utils::getFromNamespace("expand_pipe_column", "cascade")
select_pipe_candidates <- utils::getFromNamespace(
  "select_pipe_candidates",
  "cascade"
)
filter_tima_candidates <- utils::getFromNamespace(
  "filter_tima_candidates",
  "cascade"
)

expect_identical(
  split_pipe_column(c("a|b", "c", "", NA_character_)),
  list(c("a", "b"), "c", "", NA_character_)
)

# Uniform fast path vs mixed-length expansion (equal, broadcast, pad, truncate)
expect_identical(
  expand_pipe_column(list(c("a", "b"), c("c", "d")), c(2L, 2L)),
  c("a", "b", "c", "d")
)
expect_identical(
  expand_pipe_column(
    list(c("a", "b"), "scalar", "only1", c("x", "y", "z")),
    c(2L, 3L, 2L, 2L)
  ),
  c("a", "b", "scalar", "scalar", "scalar", "only1", "only1", "x", "y")
)
expect_identical(
  expand_pipe_column(list(c("a", "b"), c("c", "d")), c(3L, 2L)),
  c("a", "b", NA_character_, "c", "d")
)

# eval_tima_candidate_filter: min_peaks <= 0, min_score_initial > 0 vs <= 0,
# predicted_classes = TRUE vs FALSE
expect_identical(
  eval_tima_candidate_filter(
    s_init = c(NA_real_, 0.2, 0.8),
    s_bio = c(0.5, 0.5, 0.5),
    s_chem = c(0.5, 0.5, 0.5),
    s_fin = c(0.5, 0.5, 0.5),
    peaks_matched = c(NA_real_, 1, 2),
    spec_peaks = c(NA_real_, 1, 2),
    lib = c("TIMA MS1", "gnps", "gnps"),
    predicted_classes = FALSE,
    min_score_initial = 0,
    min_score_biological = 0,
    min_score_chemical = 0,
    min_score_final = 0,
    min_matched_peaks_absolute = 0L,
    min_matched_peaks_percentage = 0,
    min_peaks = 0L,
    libraries = c("gnps", "TIMA MS1")
  ),
  c(TRUE, TRUE, TRUE)
)
expect_identical(
  eval_tima_candidate_filter(
    s_init = c(NA_real_, 0.2, 0.8),
    s_bio = c(0.5, 0.5, 0.5),
    s_chem = c(0.5, 0.5, 0.5),
    s_fin = c(0.5, 0.5, 0.5),
    peaks_matched = c(NA_real_, 1, 2),
    spec_peaks = c(NA_real_, 1, 2),
    lib = c("TIMA MS1", "gnps", "gnps"),
    predicted_classes = FALSE,
    min_score_initial = 0.5,
    min_score_biological = 0,
    min_score_chemical = 0,
    min_score_final = 0,
    min_matched_peaks_absolute = 0L,
    min_matched_peaks_percentage = 0,
    min_peaks = 0L,
    libraries = c("gnps", "TIMA MS1")
  ),
  c(FALSE, FALSE, TRUE)
)
expect_identical(
  eval_tima_candidate_filter(
    s_init = c(0.0, 0.0),
    s_bio = c(0.9, 0.2),
    s_chem = c(0.9, 0.9),
    s_fin = c(0.9, 0.9),
    peaks_matched = c(0, 0),
    spec_peaks = c(0, 0),
    lib = c("unknown", "gnps"),
    predicted_classes = TRUE,
    min_score_initial = 0.5,
    min_score_biological = 0.5,
    min_score_chemical = 0.5,
    min_score_final = 0.5,
    min_matched_peaks_absolute = 5L,
    min_matched_peaks_percentage = 0.5,
    min_peaks = 3L,
    libraries = "gnps"
  ),
  c(TRUE, FALSE)
)

# select_pipe_candidates: scalar entry, valid pos, and out-of-range pos -> NA
sel_dt <- data.table::data.table(
  id = c(1L, 2L),
  smiles = c("C=C|C=O|CCO", "CCC"),
  formula = c("C2H4|CH2O", "C3H8")
)
sel_out <- select_pipe_candidates(
  sel_dt,
  keep_rows = c(1L, 2L),
  keep_pos = c(3L, 1L)
)
expect_identical(sel_out$smiles, c("CCO", "CCC"))
expect_identical(
  select_pipe_candidates(sel_dt, keep_rows = 1L, keep_pos = 1L)$smiles,
  "C=C"
)
expect_identical(sel_out$formula, c(NA_character_, "C3H8"))

# filter_tima_candidates: 0-row early return
expect_identical(
  nrow(filter_tima_candidates(
    sel_dt[0L],
    predicted_classes = FALSE,
    min_score_initial = 0,
    min_score_biological = 0,
    min_score_chemical = 0,
    min_score_final = 0,
    min_matched_peaks_absolute = 0L,
    min_matched_peaks_percentage = 0,
    min_peaks = 0L,
    libraries = "gnps"
  )),
  0L
)

# predict_response: empty acn error, scalar broadcasts for acn & peak_area
expect_error(
  predict_response(acn = numeric(0L), peak_area = 10),
  pattern = "must not be empty"
)
expect_equal(
  predict_response(acn = 80, peak_area = c(10, 20)),
  c(
    predict_response(acn = 80, peak_area = 10),
    predict_response(acn = 80, peak_area = 20)
  ),
  tolerance = 1e-12
)
expect_equal(
  predict_response(acn = c(80, 90), peak_area = 10),
  c(
    predict_response(acn = 80, peak_area = 10),
    predict_response(acn = 90, peak_area = 10)
  ),
  tolerance = 1e-12
)

# make_other() converts factor columns; apply_acn_correction() handles 0 rows
apply_acn_correction <- utils::getFromNamespace(
  "apply_acn_correction",
  "cascade"
)
other_fac <- data.table::data.table(
  best_candidate_1 = factor(rep("Terpenoids", 6L)),
  best_candidate_2 = factor(paste0("Sup", 1:6)),
  peak_area = c(60, 50, 40, 30, 20, 10)
)
res_fac <- make_other(other_fac)
expect_true(is.character(res_fac$best_candidate_1))
expect_true(is.character(res_fac$best_candidate_2))
expect_identical(res_fac$best_candidate_2[5:6], c("Other", "Other"))

empty_acn_dt <- data.table::data.table(
  peak_rt_apex = numeric(0L),
  peak_area = numeric(0L)
)
expect_identical(nrow(apply_acn_correction(empty_acn_dt)), 0L)

# Non-numeric acn_bounds error guard and strict min_score_initial NA rejection
expect_error(
  predict_response(acn = 20, peak_area = 10, acn_bounds = "bad"),
  pattern = "`acn_bounds` must be a finite numeric vector"
)
expect_error(
  predict_response(acn = 20, peak_area = 10, acn_bounds = c(0, NA_real_)),
  pattern = "`acn_bounds` must be a finite numeric vector"
)
expect_identical(
  eval_tima_candidate_filter(
    s_init = c(NA_real_, 0.6),
    s_bio = c(0.9, 0.9),
    s_chem = c(0.9, 0.9),
    s_fin = c(0.9, 0.9),
    peaks_matched = c(5, 5),
    spec_peaks = c(5, 5),
    lib = c("gnps", "gnps"),
    predicted_classes = FALSE,
    min_score_initial = 0.5,
    min_score_biological = 0,
    min_score_chemical = 0,
    min_score_final = 0,
    min_matched_peaks_absolute = 0L,
    min_matched_peaks_percentage = 0,
    min_peaks = 0L,
    libraries = "gnps"
  ),
  c(FALSE, TRUE)
)

# apply_acn_correction() honors custom gradient parameters and validates bounds
acn_custom_in <- data.table::data.table(peak_rt_apex = 11, peak_area = 1000)
# With acn_start = 70, acn_end = 100, acn_hold = 1, dvol = 0, acn_time = 20:
# Expected ACN percentage: 70 + 30 * (11 - 0 - 1) / 20 gives 85
res_custom_acn <- apply_acn_correction(
  acn_custom_in,
  acn_time = 20,
  dvol = 0,
  acn_start = 70,
  acn_end = 100,
  acn_hold = 1
)
expect_equal(
  res_custom_acn$peak_area,
  predict_response(acn = 85, peak_area = 1000),
  tolerance = 1e-12
)
expect_equal(
  res_custom_acn$integral,
  res_custom_acn$peak_area,
  tolerance = 1e-12
)
expect_error(
  apply_acn_correction(acn_custom_in, acn_start = 90, acn_end = 50),
  pattern = "acn_start"
)
expect_error(
  apply_acn_correction(acn_custom_in, dvol = -1),
  pattern = "dvol"
)
expect_error(
  apply_acn_correction(acn_custom_in, acn_hold = -0.5),
  pattern = "acn_hold"
)

# eval_acn_response: non-finite / overflowing log_resp returns NA with warning
ovf_res <- NULL
expect_warning(
  ovf_res <- predict_response(
    acn = 50,
    peak_area = 100,
    p1q1 = 0,
    p1q2 = 0,
    p1q3 = 0,
    p2q1 = 0,
    p2q2 = 0,
    p2q3 = 0.002,
    p3q1 = 0,
    p3q2 = 0,
    p3q3 = 0
  ),
  pattern = "out of numerical range"
)
expect_identical(ovf_res, NA_real_)

# filter_tima_candidates: missing optional columns in piped and non-piped modes
dt_piped_no_bio_peaks <- data.table::data.table(
  score_initial = "0.8|0.9",
  score_chemical = "0.8|0.9",
  score_final = "0.7|0.95",
  candidate_count_similarity_peaks_matched = "5|6",
  candidate_library = "gnps|gnps"
)
expect_identical(
  nrow(filter_tima_candidates(
    dt_piped_no_bio_peaks,
    predicted_classes = FALSE,
    min_score_initial = 0.5,
    min_score_biological = 0,
    min_score_chemical = 0.5,
    min_score_final = 0.5,
    min_matched_peaks_absolute = 1L,
    min_matched_peaks_percentage = 0,
    min_peaks = 0L,
    libraries = "gnps"
  )),
  0L
)

dt_piped_no_peaks <- data.table::copy(dt_piped_no_bio_peaks)
dt_piped_no_peaks[, score_biological := "0.8|0.9"]
res_piped_no_peaks <- filter_tima_candidates(
  dt_piped_no_peaks,
  predicted_classes = FALSE,
  min_score_initial = 0.5,
  min_score_biological = 0.5,
  min_score_chemical = 0.5,
  min_score_final = 0.5,
  min_matched_peaks_absolute = 1L,
  min_matched_peaks_percentage = 0,
  min_peaks = 0L,
  libraries = "gnps"
)
expect_identical(nrow(res_piped_no_peaks), 1L)
expect_identical(res_piped_no_peaks$score_final, "0.95")
expect_identical(
  nrow(filter_tima_candidates(
    dt_piped_no_peaks,
    predicted_classes = FALSE,
    min_score_initial = 0.5,
    min_score_biological = 0.5,
    min_score_chemical = 0.5,
    min_score_final = 0.5,
    min_matched_peaks_absolute = 1L,
    min_matched_peaks_percentage = 0,
    min_peaks = 1L,
    libraries = "gnps"
  )),
  0L
)

dt_scalar_no_bio_peaks <- data.table::data.table(
  score_initial = 0.8,
  score_chemical = 0.8,
  score_final = 0.7,
  candidate_count_similarity_peaks_matched = 5,
  candidate_library = "gnps"
)
expect_identical(
  nrow(filter_tima_candidates(
    dt_scalar_no_bio_peaks,
    predicted_classes = FALSE,
    min_score_initial = 0.5,
    min_score_biological = 0,
    min_score_chemical = 0.5,
    min_score_final = 0.5,
    min_matched_peaks_absolute = 1L,
    min_matched_peaks_percentage = 0,
    min_peaks = 0L,
    libraries = "gnps"
  )),
  0L
)

# Ties are judged among the candidates that survive the filters: "A" and "B"
# tie, "C" ties too but comes from an excluded library.
local({
  tied_piped <- function(libraries) {
    dt <- data.table::copy(raw_cand[1L])
    dt[, `:=`(
      candidate_structure_inchikey_connectivity_layer = "C|A|B",
      candidate_structure_smiles_no_stereo = "CCC|C|CC",
      candidate_library = "other|gnps|ISDB",
      rank_final = "1|1|1",
      score_initial = "0.9",
      score_biological = "0.9",
      score_chemical = "0.9",
      score_final = "0.9"
    )]
    prepare_tima_annotations(
      list(s = dt),
      min_peaks = 0L,
      libraries = libraries
    )[[1L]]
  }
  tied <- tied_piped(c("gnps", "ISDB"))
  expect_identical(tied$best_candidate_1, "notConfident")
  expect_identical(tied$inchikey_2D, "A")
  single <- tied_piped("ISDB")
  expect_false(single$best_candidate_1 == "notConfident")
  expect_identical(single$inchikey_2D, "B")
})

# Fast-path guards: has_tied_structures, as_numeric_clean, multi-row piped TIMA
local({
  hts <- utils::getFromNamespace("has_tied_structures", "cascade")
  expect_identical(hts(character(0L), character(0L)), logical(0L))
  expect_identical(
    hts(c("A", "B", NA_character_), c("1", "1", "1")),
    c(FALSE, FALSE, FALSE)
  )
  expect_identical(hts(factor(c("A|B", "C")), c("1|1", "1")), c(TRUE, FALSE))

  anc <- utils::getFromNamespace("as_numeric_clean", "cascade")
  expect_identical(
    anc(c("", NA_character_, "  ")),
    c(NA_real_, NA_real_, NA_real_)
  )
  expect_identical(
    anc(c("1.5", "-2", "3e2", " Inf ", "bad")),
    c(1.5, -2, 300, Inf, NA_real_)
  )

  # >= 10 rows ensures lexicographic split-name alignment ("10" vs "2")
  dt_many <- data.table::rbindlist(lapply(seq_len(12L), function(i) {
    d <- data.table::copy(raw_cand[1L])
    d[, `:=`(
      feature_id = as.character(i),
      candidate_structure_inchikey_connectivity_layer = if (
        i %in% c(2L, 10L, 12L)
      ) {
        "X|Y"
      } else {
        "Z"
      },
      candidate_structure_smiles_no_stereo = if (i %in% c(2L, 10L, 12L)) {
        "C|CC"
      } else {
        "CCC"
      },
      candidate_library = if (i %in% c(2L, 10L, 12L)) "gnps|ISDB" else "gnps",
      rank_final = if (i %in% c(2L, 10L, 12L)) "1|1" else "1",
      score_initial = "0.9",
      score_biological = "0.9",
      score_chemical = "0.9",
      score_final = "0.9"
    )]
    d
  }))
  res_many <- prepare_tima_annotations(
    list(s = dt_many),
    min_peaks = 0L,
    libraries = c("gnps", "ISDB")
  )[[1L]]
  expect_identical(nrow(res_many), 12L)
  expect_true(all(
    res_many[feature_id %in% c("2", "10", "12"), best_candidate_1] ==
      "notConfident"
  ))
  expect_false(any(
    res_many[!(feature_id %in% c("2", "10", "12")), best_candidate_1] ==
      "notConfident"
  ))
})
