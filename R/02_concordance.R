# 02_concordance.R -------------------------------------------------------
# STUDY 1 (H1) - Can a tracheal aspirate stand in for BAL?
#
# Question: does the microbial community of the tracheal aspirate (TS)
# reproduce the one found in BAL, while the nasal swab samples a distinct
# ecosystem?
#
# Design: within-visit comparisons on complete BAL/TS/nasal triplets. BAL is
# the reference. Every primary comparison is paired within patient and
# therefore within sequencing batch, so batch effects cannot drive it.
#
# Run after 01_build_data.R.

source("R/00_setup.R")
check_pkgs(pkg_eco)
suppressPackageStartupMessages(library(vegan))

RESULTS <- list()

# --- 1. load and build matrices -----------------------------------------
otu_tbl   <- arrow::read_parquet(file.path(PATHS$data, "micronav_otu.parquet"))
genus_tbl <- arrow::read_parquet(file.path(PATHS$data, "micronav_genus.parquet"))

otu_cols <- grep("^Otu[0-9]+$", names(otu_tbl), value = TRUE)

meta <- otu_tbl |>
  dplyr::select(specimen, visit_id, patient_ID, timepoint, tissue_type, batch,
                timepoint_character, pneumonia, vap, is_baseline,
                bacterial_load, days_stay_ICU, intubation_days,
                hospital_mortality, mortality_28d, mortality_90d)

# OTU matrix: samples x OTUs, relative abundance (%).
mat_otu <- as.matrix(otu_tbl[, otu_cols])
rownames(mat_otu) <- otu_tbl$specimen

# Genus-level matrix: more interpretable and less noisy.
mat_genus <- genus_tbl |>
  dplyr::select(specimen, genus, abundance) |>
  tidyr::pivot_wider(names_from = genus, values_from = abundance,
                     values_fill = 0) |>
  tibble::column_to_rownames("specimen") |>
  as.matrix()
mat_genus <- mat_genus[otu_tbl$specimen, ]   # same order as the metadata

message("Matrices: ", nrow(mat_otu), " samples x ", ncol(mat_otu), " OTUs; ",
        ncol(mat_genus), " genera.")

# --- 2. analysis sample --------------------------------------------------
# Complete triplets: visits with all three compartments.
visit_wide <- meta |>
  dplyr::count(visit_id, tissue_type) |>
  tidyr::pivot_wider(names_from = tissue_type, values_from = n, values_fill = 0)

triplets <- visit_wide |>
  dplyr::filter(bal > 0, ts > 0, nasal > 0) |>
  dplyr::pull(visit_id)

pairs_bal_ts <- visit_wide |>
  dplyr::filter(bal > 0, ts > 0) |>
  dplyr::pull(visit_id)

RESULTS$sample_size <- tibble::tibble(
  set = c("Samples", "Visits", "Complete triplets", "BAL + TS pairs",
          "Patients with >=1 triplet"),
  n = c(nrow(meta), dplyr::n_distinct(meta$visit_id), length(triplets),
        length(pairs_bal_ts),
        dplyr::n_distinct(meta$patient_ID[meta$visit_id %in% triplets]))
)
print(RESULTS$sample_size)

# Specimen ids of the triplets, by compartment, keyed by visit.
spec_of <- function(visits, comp) {
  m <- meta[meta$visit_id %in% visits & meta$tissue_type == comp, ]
  stats::setNames(m$specimen, m$visit_id)[visits]
}
s_bal   <- spec_of(triplets, "bal")
s_ts    <- spec_of(triplets, "ts")
s_nasal <- spec_of(triplets, "nasal")
stopifnot(!anyNA(c(s_bal, s_ts, s_nasal)))

# Patient behind each visit, needed to exclude same-patient cross pairs.
visit_patient <- stats::setNames(meta$patient_ID[match(triplets, meta$visit_id)],
                                 triplets)

# --- 3. alpha diversity by compartment -----------------------------------
alpha <- meta |>
  dplyr::mutate(
    shannon  = vegan::diversity(mat_genus, index = "shannon"),
    simpson  = vegan::diversity(mat_genus, index = "simpson"),
    richness = rowSums(mat_genus > 0),
    # Dominance: relative abundance of the most abundant genus.
    dominance = apply(mat_genus, 1, max)
  )

RESULTS$alpha_summary <- alpha |>
  dplyr::filter(visit_id %in% triplets) |>
  dplyr::summarise(
    n = dplyr::n(),
    shannon_median = round(stats::median(shannon), 2),
    shannon_iqr = paste0(round(stats::quantile(shannon, .25), 2), "-",
                         round(stats::quantile(shannon, .75), 2)),
    richness_median = stats::median(richness),
    dominance_median = round(stats::median(dominance), 1),
    .by = tissue_type
  ) |>
  dplyr::arrange(tissue_type) |>
  dplyr::mutate(compartment = unname(COMPARTMENTS[as.character(tissue_type)]),
                .before = 1)
print(RESULTS$alpha_summary)

# Paired test across the triplets: Friedman, then BAL-centred post hoc.
alpha_wide <- alpha |>
  dplyr::filter(visit_id %in% triplets) |>
  dplyr::select(visit_id, tissue_type, shannon, richness, dominance) |>
  tidyr::pivot_wider(names_from = tissue_type,
                     values_from = c(shannon, richness, dominance))

friedman_on <- function(prefix) {
  m <- as.matrix(alpha_wide[, paste0(prefix, "_", c("nasal", "ts", "bal"))])
  colnames(m) <- c("nasal", "ts", "bal")
  ft <- stats::friedman.test(m)
  tibble::tibble(
    metric = prefix,
    friedman_chi2 = round(unname(ft$statistic), 2),
    friedman_p = fmt_p(ft$p.value),
    p_bal_vs_ts = fmt_p(stats::wilcox.test(m[, "bal"], m[, "ts"], paired = TRUE,
                                           exact = FALSE)$p.value),
    p_bal_vs_nasal = fmt_p(stats::wilcox.test(m[, "bal"], m[, "nasal"],
                                              paired = TRUE,
                                              exact = FALSE)$p.value)
  )
}
RESULTS$alpha_tests <- purrr::map_dfr(c("shannon", "richness", "dominance"),
                                      friedman_on)
print(RESULTS$alpha_tests)

# --- 4. bacterial load, BAL versus TS ------------------------------------
# The nasal swab carries no quantification, so this is limited to BAL and TS.
load_all <- meta |>
  dplyr::filter(visit_id %in% pairs_bal_ts, tissue_type %in% c("bal", "ts")) |>
  dplyr::select(visit_id, tissue_type, bacterial_load) |>
  tidyr::pivot_wider(names_from = tissue_type, values_from = bacterial_load) |>
  tidyr::drop_na()

# Two BAL samples report 0 copies/ul (identifiers not reproduced here: the
# data use agreement does not permit record-level data to be shared), an
# implausible value for a bronchoalveolar lavage: almost certainly a failed
# qPCR recorded as zero rather than as missing. Left in, they make every ratio
# and every log difference infinite, so they are dropped from the load
# analyses. Rank statistics are barely affected; the rest are not.
n_zero_load <- sum(load_all$bal == 0 | load_all$ts == 0)
load_wide <- dplyr::filter(load_all, bal > 0, ts > 0)
message("Bacterial load: ", nrow(load_wide), " analysable BAL-TS pairs, ",
        n_zero_load, " excluded for zero values.")

RESULTS$load <- tibble::tibble(
  n_pairs = nrow(load_wide),
  n_excluded_zero = n_zero_load,
  bal_median = round(stats::median(load_wide$bal)),
  ts_median  = round(stats::median(load_wide$ts)),
  ratio_ts_over_bal = round(stats::median(load_wide$ts / load_wide$bal), 2),
  p_wilcoxon = fmt_p(stats::wilcox.test(load_wide$bal, load_wide$ts,
                                        paired = TRUE, exact = FALSE)$p.value),
  rho_spearman = round(stats::cor(log10(load_wide$bal), log10(load_wide$ts),
                                  method = "spearman"), 2)
)
print(RESULTS$load)

# --- 5. within-visit versus between-patient dissimilarity ----------------
# The central question: are two compartments from the same patient more alike
# than the same two compartments taken from different patients?
#
# The full genus-level distance matrix is computed once and then indexed. This
# is exact - every cross-patient pair is used, none is resampled - and far
# faster than computing pairwise distances one at a time.
all_trip_spec <- unique(c(s_bal, s_ts, s_nasal))
D <- as.matrix(vegan::vegdist(mat_genus[all_trip_spec, ], method = "bray"))

within_bc <- tibble::tibble(
  visit_id  = triplets,
  bal_ts    = D[cbind(s_bal, s_ts)],
  bal_nasal = D[cbind(s_bal, s_nasal)],
  ts_nasal  = D[cbind(s_ts, s_nasal)]
)

#' All BAL(i) vs other-compartment(j) distances with i and j from different
#' patients. Returns a plain vector.
cross_pairs <- function(a, b) {
  m <- D[a, b, drop = FALSE]
  different_patient <- outer(visit_patient, visit_patient, "!=")
  m[different_patient]
}
pool_bal_ts    <- cross_pairs(s_bal, s_ts)
pool_bal_nasal <- cross_pairs(s_bal, s_nasal)
message("Cross-patient pairs used: ", length(pool_bal_ts), " (BAL-TS), ",
        length(pool_bal_nasal), " (BAL-nasal).")

#' One-sided p: is the within-visit median lower than the median expected when
#' compartments are paired across different patients? The statistic of interest
#' is the MEDIAN of n dissimilarities, so the null distribution must be built
#' from medians of equally sized sets, not from single distances - otherwise
#' the "p" only measures how far the two clouds of points overlap and tests
#' nothing at all.
NPERM <- 999
perm_p_median <- function(obs, pool, nperm = NPERM) {
  n <- length(obs)
  null_med <- replicate(nperm, stats::median(sample(pool, n, replace = TRUE)))
  (sum(null_med <= stats::median(obs)) + 1) / (nperm + 1)
}

set.seed(SEED)
RESULTS$dissimilarity <- tibble::tibble(
  comparison = c("BAL vs tracheal aspirate", "BAL vs nasal swab",
                 "Tracheal aspirate vs nasal swab"),
  n = nrow(within_bc),
  bc_within_median = round(c(stats::median(within_bc$bal_ts),
                             stats::median(within_bc$bal_nasal),
                             stats::median(within_bc$ts_nasal)), 3),
  bc_between_median = round(c(stats::median(pool_bal_ts),
                              stats::median(pool_bal_nasal), NA), 3),
  p_permutation = c(fmt_p(perm_p_median(within_bc$bal_ts, pool_bal_ts)),
                    fmt_p(perm_p_median(within_bc$bal_nasal, pool_bal_nasal)),
                    NA)
)
print(RESULTS$dissimilarity)

# Effect size, more informative than the p-value: how much does dissimilarity
# drop when moving from different patients to the same patient?
auc_of <- function(within, pool) {
  # P(a cross-patient pair is less similar than a within-visit pair).
  mean(outer(sample(pool, 2000), within, ">"))
}
set.seed(SEED)
RESULTS$dissimilarity_effect <- tibble::tibble(
  comparison = c("BAL vs tracheal aspirate", "BAL vs nasal swab"),
  absolute_reduction = round(c(
    stats::median(pool_bal_ts) - stats::median(within_bc$bal_ts),
    stats::median(pool_bal_nasal) - stats::median(within_bc$bal_nasal)), 3),
  auc = round(c(auc_of(within_bc$bal_ts, pool_bal_ts),
                auc_of(within_bc$bal_nasal, pool_bal_nasal)), 3)
)
print(RESULTS$dissimilarity_effect)

# Is TS closer to BAL than the nasal swab is, within the same patient?
RESULTS$ts_closer_than_nasal <- tibble::tibble(
  n = nrow(within_bc),
  proportion_ts_closer = round(mean(within_bc$bal_ts < within_bc$bal_nasal), 3),
  p_wilcoxon = fmt_p(stats::wilcox.test(within_bc$bal_ts, within_bc$bal_nasal,
                                        paired = TRUE, exact = FALSE)$p.value)
)
print(RESULTS$ts_closer_than_nasal)

# --- 6. PERMANOVA --------------------------------------------------------
# How much variance does compartment explain, next to patient identity?
trip_spec <- c(s_bal, s_ts, s_nasal)
trip_meta <- meta[match(trip_spec, meta$specimen), ]
d_trip <- vegan::vegdist(mat_genus[trip_spec, ], method = "bray")

set.seed(SEED)
# Compartment effect, with permutations restricted within patient.
perm_ctrl <- permute::how(blocks = factor(trip_meta$patient_ID), nperm = 999)
RESULTS$permanova_compartment <- vegan::adonis2(
  d_trip ~ tissue_type, data = trip_meta, permutations = perm_ctrl
)
print(RESULTS$permanova_compartment)

set.seed(SEED)
# Sizes side by side: patient first, compartment second. No permutation test on
# this model: the only quantity wanted is R2, and nobody needs a p-value to
# establish that different patients carry different microbiomes. Permuting a
# 126-level factor means 999 refits of a 127-column model and dominates the
# runtime of the whole script, for a p-value that answers nothing.
RESULTS$permanova_patient <- vegan::adonis2(
  d_trip ~ factor(patient_ID) + tissue_type, data = trip_meta,
  permutations = 0, by = "terms"
)
print(RESULTS$permanova_patient)

# Homogeneous dispersions? A significant PERMANOVA with unequal dispersions
# must not be read as a difference in location.
RESULTS$betadisper <- anova(
  vegan::betadisper(d_trip, factor(trip_meta$tissue_type))
)
print(RESULTS$betadisper)

# --- 7. Procrustes and Mantel --------------------------------------------
# Do the two compartments order the patients the same way?
d_bal   <- vegan::vegdist(mat_genus[s_bal, ], method = "bray")
d_ts    <- vegan::vegdist(mat_genus[s_ts, ], method = "bray")
d_nasal <- vegan::vegdist(mat_genus[s_nasal, ], method = "bray")

pcoa <- function(d, k = 5) stats::cmdscale(d, k = k)

set.seed(SEED)
pro_ts <- vegan::protest(pcoa(d_bal), pcoa(d_ts), permutations = 999)
set.seed(SEED)
pro_nasal <- vegan::protest(pcoa(d_bal), pcoa(d_nasal), permutations = 999)
set.seed(SEED)
man_ts <- vegan::mantel(d_bal, d_ts, method = "spearman", permutations = 999)
set.seed(SEED)
man_nasal <- vegan::mantel(d_bal, d_nasal, method = "spearman",
                           permutations = 999)

RESULTS$ordination_concordance <- tibble::tibble(
  comparison = c("BAL vs tracheal aspirate", "BAL vs nasal swab"),
  procrustes_ss = round(c(pro_ts$ss, pro_nasal$ss), 3),
  procrustes_r = round(c(pro_ts$t0, pro_nasal$t0), 3),
  procrustes_p = fmt_p(c(pro_ts$signif, pro_nasal$signif)),
  mantel_r = round(c(man_ts$statistic, man_nasal$statistic), 3),
  mantel_p = fmt_p(c(man_ts$signif, man_nasal$signif))
)
print(RESULTS$ordination_concordance)

# --- 8. agreement on the dominant genus ----------------------------------
cohen_kappa <- function(a, b) {
  lv <- union(unique(a), unique(b))
  tab <- table(factor(a, lv), factor(b, lv))
  n <- sum(tab)
  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  c(agreement = po, kappa = (po - pe) / (1 - pe))
}

dom_genus <- function(spec) colnames(mat_genus)[max.col(mat_genus[spec, ], "first")]
dom <- tibble::tibble(
  visit_id = triplets,
  bal   = dom_genus(s_bal),
  ts    = dom_genus(s_ts),
  nasal = dom_genus(s_nasal)
)

k_ts    <- cohen_kappa(dom$bal, dom$ts)
k_nasal <- cohen_kappa(dom$bal, dom$nasal)
RESULTS$dominant_genus <- tibble::tibble(
  comparison = c("BAL vs tracheal aspirate", "BAL vs nasal swab"),
  n = nrow(dom),
  raw_agreement = round(c(k_ts["agreement"], k_nasal["agreement"]), 3),
  kappa = round(c(k_ts["kappa"], k_nasal["kappa"]), 3)
)
print(RESULTS$dominant_genus)

# --- 9. diagnostic accuracy for pathogen genera --------------------------
# BAL is the reference. A genus counts as present above the relative abundance
# threshold set in 00_setup.R.
present <- function(spec, g) {
  if (!g %in% colnames(mat_genus)) return(rep(NA, length(spec)))
  mat_genus[spec, g] >= PRESENCE_THRESHOLD
}

diag_metrics <- function(ref, test) {
  tp <- sum(ref & test); fp <- sum(!ref & test)
  fn <- sum(ref & !test); tn <- sum(!ref & !test)
  tibble::tibble(
    n_pos_bal = tp + fn,
    # Positivity of the index sample itself: when both are frequently positive,
    # a high sensitivity is close to tautological.
    positivity_index = round((tp + fp) / (tp + fp + fn + tn), 2),
    sensitivity = ifelse(tp + fn > 0, tp / (tp + fn), NA),
    specificity = ifelse(tn + fp > 0, tn / (tn + fp), NA),
    ppv = ifelse(tp + fp > 0, tp / (tp + fp), NA),
    npv = ifelse(tn + fn > 0, tn / (tn + fn), NA)
  )
}

genera_test <- intersect(PATHOGEN_GENERA, colnames(mat_genus))
RESULTS$pathogen_accuracy <- purrr::map_dfr(genera_test, function(g) {
  ref <- present(s_bal, g)
  dplyr::bind_rows(
    dplyr::bind_cols(tibble::tibble(genus = g, sample = "Tracheal aspirate"),
                     diag_metrics(ref, present(s_ts, g))),
    dplyr::bind_cols(tibble::tibble(genus = g, sample = "Nasal swab"),
                     diag_metrics(ref, present(s_nasal, g)))
  )
}) |>
  dplyr::filter(n_pos_bal >= 5) |>     # rarer genera: unstable estimates
  dplyr::mutate(dplyr::across(sensitivity:npv, ~ round(.x, 2))) |>
  dplyr::arrange(genus, sample)
print(RESULTS$pathogen_accuracy, n = 40)

# --- 10. reagent contamination check -------------------------------------
# Near-zero within-patient agreement, with all compartments equally diverse,
# is the classic signature of low-biomass samples dominated by reagent DNA.
# This quantifies how much weight the genera recognised in the literature as
# kit and extraction contaminants actually carry (KIT_CONTAMINANTS, defined in
# 00_setup.R; Salter et al., BMC Biol 2014).

contam_present <- intersect(KIT_CONTAMINANTS, colnames(mat_genus))
contam_share <- rowSums(mat_genus[, contam_present, drop = FALSE])

RESULTS$contaminants <- tibble::tibble(
  tissue_type = meta$tissue_type,
  share = contam_share
) |>
  dplyr::summarise(
    n = dplyr::n(),
    share_median = round(stats::median(share), 1),
    share_q75 = round(stats::quantile(share, .75), 1),
    samples_above_25pct = sum(share > 25),
    .by = tissue_type
  ) |>
  dplyr::arrange(tissue_type) |>
  dplyr::mutate(compartment = unname(COMPARTMENTS[as.character(tissue_type)]),
                .before = 1)

message("\nKit contaminant genera present in the table: ",
        length(contam_present), " of ", length(KIT_CONTAMINANTS), " searched.")
print(RESULTS$contaminants)

# The most abundant genera overall: if known contaminants or environmental taxa
# head the list, the distributed OTU table cannot support fine-grained
# comparisons without decontamination from the raw reads.
RESULTS$top_genera <- tibble::tibble(
  genus = colnames(mat_genus),
  mean_abundance = round(colMeans(mat_genus), 2),
  prevalence_pct = round(100 * colMeans(mat_genus >= PRESENCE_THRESHOLD), 1),
  known_contaminant = colnames(mat_genus) %in% KIT_CONTAMINANTS
) |>
  dplyr::arrange(dplyr::desc(mean_abundance)) |>
  head(25)
print(RESULTS$top_genera, n = 25)

# --- 11. write out -------------------------------------------------------
save_table(RESULTS$sample_size,            "01_sample_size")
save_table(RESULTS$alpha_summary,          "02_alpha_diversity")
save_table(RESULTS$alpha_tests,            "03_alpha_diversity_tests")
save_table(RESULTS$load,                   "04_bacterial_load")
save_table(RESULTS$dissimilarity,          "05_dissimilarity")
save_table(RESULTS$dissimilarity_effect,   "05b_dissimilarity_effect")
save_table(RESULTS$ts_closer_than_nasal,   "06_ts_versus_nasal")
save_table(RESULTS$ordination_concordance, "07_procrustes_mantel")
save_table(RESULTS$dominant_genus,         "08_dominant_genus")
save_table(RESULTS$pathogen_accuracy,      "09_pathogen_accuracy")
# Same columns as broom::tidy() on an adonis2 table, without the dependency.
tidy_adonis <- function(a) {
  tibble::tibble(term = rownames(a), df = a$Df, SumOfSqs = a$SumOfSqs,
                 R2 = a$R2, statistic = a$F, p.value = a$`Pr(>F)`)
}
save_table(tidy_adonis(RESULTS$permanova_compartment), "10_permanova_compartment")
save_table(RESULTS$contaminants,           "11_kit_contaminants")
save_table(RESULTS$top_genera,             "12_top_genera")

saveRDS(RESULTS, file.path(PATHS$tables, "concordance_results.rds"))
# Objects used by 03_figures.R.
saveRDS(list(alpha = alpha, within_bc = within_bc, dom = dom,
             pool_bal_ts = pool_bal_ts, pool_bal_nasal = pool_bal_nasal,
             d_trip = d_trip, trip_meta = trip_meta, triplets = triplets,
             load_wide = load_wide, contam_share = contam_share),
        file.path(PATHS$tables, "concordance_objects.rds"))

message("\nStudy 1 complete. Tables in ", PATHS$tables)
