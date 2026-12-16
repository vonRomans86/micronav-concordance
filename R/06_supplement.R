# 06_supplement.R --------------------------------------------------------
# Assembles every supplementary table for the Study 1 manuscript into
# output/tables/supplementary/, as TSV (several cells contain commas) plus a
# manifest that build_supplement.js reads to lay the document out.
# Run after 02_concordance.R, 04_table1.R, 05_sensitivity.R, 07_revision.R
# and 08_revision_exploratory.R. Tables S4-S17 are complementary analyses
# (point estimates, alternative schemes); S18-S32 the main analyses (all post hoc).

source("R/00_setup.R")

check_pkgs("jsonlite")

OBJ  <- readRDS(file.path(PATHS$tables, "concordance_objects.rds"))
RES  <- readRDS(file.path(PATHS$tables, "concordance_results.rds"))
otu  <- arrow::read_parquet(file.path(PATHS$data, "micronav_otu.parquet"))
sup  <- file.path(PATHS$tables, "supplementary")
sens <- file.path(PATHS$tables, "sensitivity")      # written by 05_sensitivity.R
rev_dir <- file.path(PATHS$tables, "revision")      # 07 and 08
# Start clean, so that a retitled table never leaves a stale file behind.
unlink(list.files(sup, full.names = TRUE))
dir.create(sup, recursive = TRUE, showWarnings = FALSE)

# Numbers quoted in footnotes are computed, never typed.
fmt_int <- function(x) format(x, big.mark = ",", trim = TRUE)
SESSION07 <- readLines(file.path(rev_dir, "session_info_07.txt"))
B_BOOT <- as.integer(sub(".*Bootstrap replicates: ([0-9]+).*", "\\1",
                         grep("Bootstrap replicates", SESSION07, value = TRUE)))
N_PERM <- as.integer(sub(".*permutations \\(median\\): ([0-9]+).*", "\\1",
                         grep("Bootstrap replicates", SESSION07, value = TRUE)))
stopifnot(length(B_BOOT) == 1, !is.na(B_BOOT), length(N_PERM) == 1, !is.na(N_PERM))

MANIFEST <- list()
emit <- function(x, id, title, footnote = NA_character_) {
  file <- sprintf("%s_%s.tsv", id, gsub("[^a-z0-9]+", "_", tolower(substr(title, 1, 40))))
  readr::write_tsv(x, file.path(sup, file), na = "")
  MANIFEST[[length(MANIFEST) + 1]] <<- list(id = id, title = title,
                                            file = file, footnote = footnote)
  message(sprintf("  %-6s %-62s %3d x %d", id, substr(title, 1, 62), nrow(x), ncol(x)))
  invisible(x)
}
read_res <- function(f) readr::read_csv(file.path(PATHS$tables, f), show_col_types = FALSE)
read_sens <- function(f) readr::read_tsv(file.path(sens, paste0(f, ".tsv")), show_col_types = FALSE)
# Readable labels for columns (rows, once build_supplement.js transposes a wide
# table) and for coded cell values. Every key must be present.
relabel_cols <- function(x, map) {
  stopifnot(all(names(map) %in% names(x)))
  names(x)[match(names(map), names(x))] <- unname(map)
  x
}
relabel_vals <- function(v, map) {
  stopifnot(all(names(map) %in% v))
  i <- match(v, names(map)); v[!is.na(i)] <- unname(map[i[!is.na(i)]]); v
}
AUC_LABELS <- c(auc_ts = "AUC, tracheal aspirate", auc_ts_low = "AUC, tracheal aspirate, 95% CI lower",
                auc_ts_high = "AUC, tracheal aspirate, 95% CI upper", auc_nasal = "AUC, nasal swab",
                auc_nasal_low = "AUC, nasal swab, 95% CI lower", auc_nasal_high = "AUC, nasal swab, 95% CI upper")
TS_CLOSER <- "Proportion of visits with the tracheal aspirate closer to BAL"

message("Supplementary tables:")

# ---- S2 participant and specimen flow ----------------------------------
emit(read_sens("participant_specimen_flow"), "S2",
     "Participant and specimen flow",
     "Visits are counted on the time point used throughout the analysis. Bacterial load pairs are counted over all visits with both BAL and tracheal aspirate quantified, including visits without a nasal swab.")

# ---- S3 specimens by compartment, time point and batch ------------------
s3 <- otu |>
  dplyr::count(batch, timepoint, tissue_type) |>
  tidyr::pivot_wider(names_from = tissue_type, values_from = n, values_fill = 0L) |>
  dplyr::arrange(batch, timepoint)
s3 <- s3 |> dplyr::mutate(total = rowSums(dplyr::across(dplyr::any_of(names(COMPARTMENTS)))))
emit(s3, "S3", "Specimen counts by sequencing batch, time point and compartment",
     "Compartment is taken from the specimen identifier. The three batch prefixes cover contiguous ranges of patient identifier and are therefore confounded with enrolment period.")

# ---- S4, S5 alpha diversity --------------------------------------------
emit(read_res("02_alpha_diversity.csv"), "S4",
     "Alpha diversity by compartment",
     "Median and interquartile range across the 264 complete triplets. Dominance is the relative abundance of the single most abundant genus, as a percentage.")
emit(read_res("03_alpha_diversity_tests.csv"), "S5",
     "Alpha diversity: Friedman tests and post hoc comparisons",
     "Friedman test across the three paired compartments, with Wilcoxon signed-rank post hoc comparisons against BAL.")

# ---- S6, S7 dissimilarity ----------------------------------------------
s6 <- dplyr::left_join(read_res("05_dissimilarity.csv"),
                       read_res("05b_dissimilarity_effect.csv"), by = "comparison")
emit(s6, "S6", "Bray-Curtis dissimilarity within visit against all between-patient pairs",
     paste0("Complementary analysis without batch matching or patient-level resampling; the primary analysis is in Supplementary Tables S18 and S19. The between-patient reference uses all pairings of the same two compartments taken from different patients, ", fmt_int(length(OBJ$pool_bal_ts)), " per comparison, not a sample. The permutation P value compares the observed median against 999 medians of equally sized resamples of that pool. AUC is the probability that a within-visit pair is more similar than a randomly drawn between-patient pair; 0.5 means no information."))
emit(read_res("06_ts_versus_nasal.csv"), "S7",
     "Is the tracheal aspirate closer to BAL than the nasal swab?",
     "Proportion of visits in which the within-visit BAL to tracheal aspirate dissimilarity was lower than the BAL to nasal swab dissimilarity, with a paired Wilcoxon test on the difference.")

# ---- S8 PERMANOVA -------------------------------------------------------
pm <- read_res("10_permanova_compartment.csv") |>
  dplyr::mutate(dplyr::across(dplyr::where(is.numeric), ~ signif(.x, 4)))
emit(pm, "S8", "PERMANOVA for compartment, with permutations restricted within patient",
     paste0("Genus-level Bray-Curtis dissimilarity across the ", 3 * length(OBJ$triplets), " specimens of the ", length(OBJ$triplets), " complete triplets. Permutations restricted within patient, an alternative scheme; the primary model restricts permutations within visit (Supplementary Table S22a). Multivariate dispersions were homogeneous across compartments (P = ", fmt_p(RES$betadisper$`Pr(>F)`[1]), ")."))

# ---- S9 Procrustes and Mantel ------------------------------------------
emit(read_res("07_procrustes_mantel.csv"), "S9",
     "Procrustes and Mantel concordance with the BAL ordination",
     "Procrustes sum of squares and correlation from PROTEST, and Mantel correlation (Spearman), each over the same 264 visits. Both P values are from 999 permutations.")

# ---- S10 dominant genus -------------------------------------------------
emit(read_res("08_dominant_genus.csv"), "S10",
     "Agreement on the single most abundant genus",
     "Raw agreement and Cohen kappa against BAL. Kappa below 0.20 is conventionally described as slight.")

# ---- S11 bacterial load -------------------------------------------------
load_pairs <- otu |>
  dplyr::filter(tissue_type %in% c("bal", "ts")) |>
  dplyr::select(visit_id, tissue_type, bacterial_load) |>
  tidyr::pivot_wider(names_from = tissue_type, values_from = bacterial_load) |>
  tidyr::drop_na()
RHO_WITH_ZERO <- stats::cor(load_pairs$bal, load_pairs$ts, method = "spearman")
RHO_WITHOUT_ZERO <- stats::cor(OBJ$load_wide$bal, OBJ$load_wide$ts, method = "spearman")
emit(read_res("04_bacterial_load.csv"), "S11",
     "Bacterial load in BAL and tracheal aspirate, point estimates",
     paste0("16S gene copies per microliter. ", spell_n(RES$load$n_excluded_zero), " BAL specimens recording zero copies per microliter were excluded, as every ratio involving them is infinite; Spearman rho was ", sprintf("%.3f", RHO_WITH_ZERO), " including them and ", sprintf("%.3f", RHO_WITHOUT_ZERO), " excluding them. Nasal swabs carry no quantification."))

# ---- S12 diagnostic accuracy -------------------------------------------
s12 <- read_res("09_pathogen_accuracy.csv") |>
  dplyr::arrange(dplyr::desc(n_pos_bal), genus, sample)
emit(s12, "S12", "BAL-referenced detection of potentially pathogenic genera, point estimates",
     "A genus counts as present above 1% relative abundance. Restricted to genera positive in at least five BAL specimens. n_pos_bal is the number of BAL-positive triplets; positivity_index is the prevalence of the genus in the index specimen, which governs the predictive values. Sensitivity for Streptococcus is inflated by its prevalence: two independent tests with 73% and 76% positivity would agree 62% of the time by chance.")

# ---- S13, S14 sensitivity analyses --------------------------------------
N_RELABELLED <- sum(otu$tissue_mismatch)
N_RELABELLED_VISITS <- dplyr::n_distinct(otu$visit_id[otu$tissue_mismatch])
emit(read_sens("aitchison_dissimilarity"), "S13a",
     "Sensitivity analysis: Aitchison distance on centered log-ratio data",
     "Zeros were replaced by half the smallest observed non-zero proportion before renormalization and the centered log-ratio transform; Aitchison distance is the Euclidean distance between the resulting coordinates. The conclusion is unchanged and the effect slightly larger than for Bray-Curtis.")
emit(read_sens("aitchison_ts_vs_nasal"), "S13b",
     "Sensitivity analysis: is the tracheal aspirate closer to BAL, on the Aitchison distance?",
     "Exact binomial test against 0.5. As with Bray-Curtis, the tracheal aspirate is no closer to BAL than the nasal swab.")
s13c <- read_sens("aitchison_permanova")
stopifnot(nrow(s13c) == 2)
# Labels set here as well, so that outputs of 05_sensitivity.R written before
# its labels were corrected are rendered the same way.
s13c$metric <- c("Bray-Curtis", "Aitchison (centered log-ratio)")
s13c <- relabel_cols(s13c, c(p_compartment = "P, compartment (permutations within patient)",
                             dispersion_p = "P, dispersion (no blocking)"))
emit(s13c, "S13c",
     "Sensitivity analysis: PERMANOVA under both distance metrics",
     "Complementary analysis: PERMANOVA with 999 permutations restricted within patient; dispersion tested without blocking. The primary analyses restrict permutations within visit: Bray-Curtis in Supplementary Table S22a and the Aitchison distance under six treatments of zeros in Supplementary Table S28. P values from 999 permutations vary slightly with the permutation scheme and the random permutation set. Under both metrics compartment explains less than 0.5% of community variance. Aitchison distance on centered log-ratio data, zeros replaced by half the smallest non-zero proportion.")
s14 <- read_sens("excluding_discrepant_labels")
emit(s14, "S14",
     "Sensitivity analysis: excluding visits with a discrepant compartment label",
     paste0(spell_n(N_RELABELLED), " specimens carry a compartment label contradicting their identifier (Supplementary Table S17); they fall in ", spell_n(N_RELABELLED_VISITS, FALSE), " distinct visits, ", spell_n(length(OBJ$triplets) - s14$n_triplets[2], FALSE), " of them complete triplets. Excluding those visits leaves ", s14$n_triplets[2], " triplets and changes no conclusion."))

# ---- S15, S16 contamination --------------------------------------------
genera_in_table <- unique(arrow::read_parquet(file.path(PATHS$data, "micronav_genus.parquet"),
                                              col_select = "genus")$genus)
N_CONTAM_PRESENT <- length(intersect(KIT_CONTAMINANTS, genera_in_table))
emit(read_res("11_kit_contaminants.csv"), "S15",
     "Share of reads assigned to recognized kit and extraction contaminant genera",
     paste0(spell_n(N_CONTAM_PRESENT), " of the ", length(KIT_CONTAMINANTS), " genera on the published contaminant list are present in the table. Share is the summed relative abundance of those genera, as a percentage. No negative control sequences accompany the dataset, so a formal decontamination procedure could not be applied."))
emit(read_res("12_top_genera.csv"), "S16",
     paste("The 25 most abundant genera across all", nrow(otu), "specimens"),
     "Mean relative abundance as a percentage, and prevalence as the percentage of specimens in which the genus is detected. known_contaminant marks membership of the published kit contaminant list; none of the 25 is a member.")

# ---- S17 label discrepancies -------------------------------------------
# Specimen and patient identifiers are replaced by sequential labels: the table
# documents a data-quality problem, and the identifiers would be the only
# record-level values in the published results. Patient labels are shared where
# the same patient contributed more than one of these specimens.
s17 <- otu |>
  dplyr::filter(tissue_mismatch | timepoint_mismatch) |>
  dplyr::arrange(specimen) |>
  dplyr::transmute(
    specimen_label = paste("Specimen", dplyr::row_number()),
    patient_label  = paste("Patient", match(patient_ID, unique(patient_ID))),
    batch,
    timepoint_from_identifier = id_timepoint,
    timepoint_in_file = timepoint,
    compartment_from_identifier = tissue_type,
    compartment_in_file = tissue_type_file,
    compartment_mismatch = tissue_mismatch,
    timepoint_mismatch
  )
emit(s17, "S17", "Specimens whose label contradicts the specimen identifier",
     paste0("Specimens and patients are given sequential labels; the dataset identifiers are not reproduced, as the data use agreement does not permit record-level data to be redistributed. The identifier was given precedence for compartment: it agreed with the compartment label in the other ", fmt_int(nrow(otu) - sum(s17$compartment_mismatch)), " specimens and across every other key. ",
            paste(s17$specimen_label[!s17$compartment_mismatch], collapse = ", "), " differs in time point only. One further specimen, not listed, has a non-conforming identifier from which no time point can be read; the file's time point was used."))


# =====================================================================
# S18-S32: SAP v2 revision (07_revision.R, 08_revision_exploratory.R).
# All post hoc. Numbers rounded for display only.
# =====================================================================
read_rev <- function(f) readr::read_csv(file.path(rev_dir, paste0(f, ".csv")), show_col_types = FALSE)
rnd <- function(x, d = 3) dplyr::mutate(x, dplyr::across(dplyr::where(is.double), ~ round(.x, d)))
CL <- paste0("95% CIs are percentiles of ", B_BOOT, " patient-level cluster bootstrap resamples (patients drawn with replacement, each bringing all of their triplets).")

s18 <- rnd(read_rev("R01_reference_distributions")) |>
  relabel_cols(c(n_triplets = "Triplets, n", n_patients = "Patients, n", n_between_pairs = "Between-patient pairs, n",
                 median_within = "Within-visit median", median_between = "Between-patient median",
                 median_difference = "Difference in medians", auc_equal_weight = "AUC, equal patient weights",
                 median_difference_equal_weight = "Difference in medians, equal patient weights",
                 median_within_low = "Within-visit median, 95% CI lower", median_within_high = "Within-visit median, 95% CI upper",
                 median_between_low = "Between-patient median, 95% CI lower", median_between_high = "Between-patient median, 95% CI upper",
                 median_difference_low = "Difference in medians, 95% CI lower", median_difference_high = "Difference in medians, 95% CI upper",
                 auc_low = "AUC, 95% CI lower", auc_high = "AUC, 95% CI upper"))
emit(s18, "S18",
     "Within-visit against between-patient Bray-Curtis dissimilarity under three reference distributions",
     paste("The same-batch reference is primary. Between-patient pairs are ordered pairs (BAL of one patient, index specimen of another); batch is read from the two specimens compared. AUC is the probability that a within-visit pair is less dissimilar than a between-patient pair, ties counted as 0.5. The difference in medians is the between-patient minus the within-visit median.", CL,
           "Rows marked equal patient weights give each patient the same total weight regardless of the number of triplets."))
emit(rnd(read_rev("R02_permutation_tests"), 4), "S19",
     "Permutation tests of the within-visit median respecting batch and the longitudinal structure",
     paste0("One-sided P from ", N_PERM, " permutations. Scheme A (primary) permutes whole patients within strata of sequencing batch and set of sampled time points, so a patient's BAL series is paired with another patient's complete series of the index specimen; patients alone in their stratum stay fixed. Scheme B permutes visits within batch and time point. Scheme C uses the first triplet per patient, permuted within batch."))
emit(rnd(read_rev("R03_delta_summary")), "S20a",
     "Paired difference between nasal swab and tracheal aspirate in dissimilarity to BAL",
     paste("dBC = BC(BAL, nasal swab) - BC(BAL, tracheal aspirate) per visit; positive values mean the tracheal aspirate is closer to BAL.", CL))
emit(rnd(read_rev("R04_delta_mixed_model"), 4), "S20b",
     "Linear mixed model for the paired difference",
     "Random intercept for patient, REML. Profile-likelihood and cluster-bootstrap 95% CIs for the intercept, which is the mean paired difference accounting for repeated visits.")
emit(rnd(read_rev("R05_delta_tost_illustrative"), 4), "S20c",
     "Two one-sided tests at three margins: illustrative only",
     "Equivalence at alpha 0.05 holds when the 90% cluster-bootstrap CI of the mean paired difference lies inside the margin. No margin was justified before the data were seen, so these results are shown for transparency and are not used to claim equivalence.")
emit(rnd(read_rev("R06_alpha_cluster_ci")), "S21a",
     "Alpha diversity with cluster-bootstrap CIs", CL)
emit(rnd(read_rev("R08_within_visit_bc_cluster_ci")), "S21b",
     "Within-visit Bray-Curtis dissimilarity with cluster-bootstrap CIs", CL)
emit(rnd(read_rev("R07_dominant_genus_cluster_ci")), "S21c",
     "Agreement on the dominant genus with cluster-bootstrap CIs", CL)
emit(rnd(read_rev("R09_permanova"), 4), "S22a",
     "PERMANOVA for compartment with permutations restricted within visit",
     "999 permutations. p_blocked_visit is the primary test; p_blocked_patient restricts permutations within patient instead. Dispersion (PERMDISP) uses the same within-visit blocking. The second row restricts the data to the first triplet per patient, where visit and patient coincide.")
emit(rnd(read_rev("R10_variance_partition"), 4), "S22b",
     "Hierarchical partition of community variance",
     "Sequential (type I) sums of squares from PERMANOVA in the order patient, visit within patient, compartment. Each visit carries one specimen of each compartment, so compartment is orthogonal to patient and visit and its share does not depend on the order of entry (verified); the patient and visit shares are reported in nesting order. The residual is the visit-by-compartment interaction: compartment-specific deviation within a visit.")
emit(rnd(read_rev("R11_bland_altman_mixed")), "S23a",
     "Repeated-measures Bland-Altman analysis of bacterial load",
     paste("Difference log10(tracheal aspirate) - log10(BAL) modeled with a random intercept for patient. Limits of agreement use the total standard deviation (between- plus within-patient). Proportional bias and heteroscedasticity by likelihood-ratio tests in mixed models. Conventional Bland-Altman estimates shown for comparison. 16S copies per microliter in BAL are diluted by the lavage, so the bias is not an estimate of the in vivo difference in biomass.", CL))
emit(rnd(read_rev("R12_load_rank_cluster_ci")), "S23b",
     "Median load ratio and Spearman correlation with cluster-bootstrap CIs", CL)
emit(rnd(read_rev("R13_load_zero_sensitivity")), "S23c",
     "Bacterial load: sensitivity to the two BAL values recorded as zero",
     "No limit of detection is distributed for the 16S assay; the zeros are set to half the smallest positive value as a range check.")
det <- read_rev("R14_detection_thresholds")
emit(rnd(dplyr::filter(det, threshold_pct == 1) |> dplyr::select(-threshold_pct, -family)), "S24",
     "BAL-referenced detection of potentially pathogenic genera with cluster-bootstrap CIs (1% threshold)",
     paste("BAL is the microbiological reference, not a diagnostic gold standard for VAP. Balanced accuracy is the mean of sensitivity and specificity. Difference rows are tracheal aspirate minus nasal swab within the same visits; p_bh is Benjamini-Hochberg adjusted across the 21 differences in sensitivity, specificity and balanced accuracy (family F4).", CL))
det_wide <- det |>
  dplyr::filter(specimen != "Difference (TA - nasal)",
                metric %in% c("sensitivity", "specificity", "balanced_accuracy", "kappa")) |>
  dplyr::mutate(value = sprintf("%.2f (%.2f-%.2f)", estimate, ci_low, ci_high),
                value = ifelse(is.na(estimate), "not estimable", value)) |>
  dplyr::select(threshold_pct, genus, n_bal_positive, n_patients_bal_positive, sparse,
                specimen, metric, value) |>
  tidyr::pivot_wider(names_from = metric, values_from = value)
emit(det_wide, "S25",
     "Detection of potentially pathogenic genera across relative abundance thresholds",
     paste("Thresholds 0.5, 1 (primary), 2 and 5%. The genus set is fixed at the seven genera of the primary analysis. sparse marks fewer than five BAL-positive triplets, where estimates are unstable.", CL))
s26 <- rnd(read_rev("R15_subset_sensitivity")) |>
  dplyr::mutate(analysis = gsub("copies/uL", "copies/\u03bcL", gsub("<= ", "\u2264", analysis, fixed = TRUE), fixed = TRUE)) |>
  relabel_cols(c(n_triplets = "Triplets, n", n_patients = "Patients, n",
                 bc_bal_ts_median = "Bray-Curtis, BAL vs tracheal aspirate, median",
                 bc_bal_nasal_median = "Bray-Curtis, BAL vs nasal swab, median",
                 bc_ts_nasal_median = "Bray-Curtis, tracheal aspirate vs nasal swab, median",
                 AUC_LABELS, median_between_ts = "Between-patient median, BAL vs tracheal aspirate",
                 mean_delta = "Mean \u0394BC", mean_delta_low = "Mean \u0394BC, 95% CI lower",
                 mean_delta_high = "Mean \u0394BC, 95% CI upper", median_delta = "Median \u0394BC",
                 prop_ts_closer = TS_CLOSER))
emit(s26, "S26",
     "Sensitivity analyses: first triplet per patient, contamination and low-biomass exclusions",
     paste("AUC against the same-batch between-patient reference. \u0394BC = BC(BAL, nasal swab) \u2212 BC(BAL, tracheal aspirate), positive when the tracheal aspirate is closer to BAL. Contaminant share is the summed relative abundance of the", N_CONTAM_PRESENT, "recognized kit contaminant genera present in the table; a triplet is excluded when any of its three specimens exceeds the threshold.", CL))
f_a <- read_rev("R16a_first_triplet_alpha") |> rnd()
emit(f_a, "S27a", "First triplet per patient: alpha diversity",
     paste0("Friedman tests across the three compartments, ", dplyr::n_distinct(OBJ$trip_meta$patient_ID), " triplets."))
emit(rnd(read_rev("R16b_first_triplet_dominant")), "S27b", "First triplet per patient: dominant genus", "Raw agreement and Cohen kappa against BAL.")
emit(rnd(read_rev("R16c_first_triplet_load")), "S27c", "First triplet per patient: bacterial load", "Pairs with both quantifications and no zero value. bias and sd are the conventional Bland-Altman quantities, appropriate here because each patient contributes one pair.")
emit(rnd(read_rev("R16d_first_triplet_detection")), "S27d", "First triplet per patient: detection of potentially pathogenic genera", "1% threshold.")
s28 <- rnd(read_rev("R17_compositional_sensitivity")) |>
  relabel_cols(c(median_within_ts = "Within-visit median, BAL vs tracheal aspirate",
                 median_between_ts = "Between-patient median, BAL vs tracheal aspirate",
                 AUC_LABELS, mean_delta = "Mean paired difference",
                 mean_delta_low = "Mean paired difference, 95% CI lower",
                 mean_delta_high = "Mean paired difference, 95% CI upper", prop_ts_closer = TS_CLOSER,
                 permanova_r2 = "PERMANOVA R\u00b2, compartment",
                 permanova_p_blocked_visit = "PERMANOVA P, compartment (permutations within visit)"))
emit(s28, "S28",
     "Aitchison distance under six treatments of zeros",
     paste("AUC against the same-batch reference. The mean paired difference is the Aitchison distance between BAL and nasal swab minus that between BAL and tracheal aspirate, positive when the tracheal aspirate is closer to BAL. PERMANOVA blocked within visit, 999 permutations. Multiplicative replacement uses delta = 0.65 x the smallest non-zero proportion in the table, since no detection limit is distributed. Robust Aitchison uses the robust centered log-ratio on non-zero parts only.", CL))
mult <- dplyr::bind_rows(read_rev("R18_multiplicity_secondary") |> dplyr::rename(p_adjusted = p_holm) |> dplyr::mutate(method = "Holm"),
                         read_rev("X15_multiplicity_exploratory") |> dplyr::select(family, test, p, p_adjusted = p_bh) |> dplyr::mutate(method = "Benjamini-Hochberg")) |>
  rnd(4)
emit(mult, "S29", "Multiplicity adjustment within families of secondary and exploratory tests",
     "F2: secondary endpoints, Holm. F5: exploratory likelihood-ratio tests at the primary VAP window, Benjamini-Hochberg. F4 (detection differences) is in Supplementary Table S24. The primary endpoint is a single test and is not adjusted.")
s30a <- rnd(dplyr::bind_rows(read_rev("X12a_load_fixed_effects") |> dplyr::mutate(table = "fixed effects"))) |>
  dplyr::mutate(model = relabel_vals(model, c("bal_ts ~ log10 BAL load (linear)" = "BAL vs tracheal aspirate ~ log10 BAL load (linear)",
                                              "bal_nasal ~ log10 BAL load (linear)" = "BAL vs nasal swab ~ log10 BAL load (linear)",
                                              "joint: bc ~ type * log10 BAL load" = "Joint: Bray-Curtis ~ index specimen \u00d7 log10 BAL load")),
                term = relabel_vals(term, c(log_load_c = "log10 BAL load (centered)",
                                            "typeNasal swab" = "Nasal swab (vs tracheal aspirate)",
                                            "typeNasal swab:log_load_c" = "Nasal swab \u00d7 log10 BAL load"))) |>
  relabel_cols(c(se = "SE"))
emit(s30a, "S30a",
     "Exploratory: BAL bacterial load and dissimilarity, mixed-model fixed effects",
     "Linear mixed models with a random intercept for patient; log10 BAL load centered. Joint model in long format with random intercepts for patient and visit.")
s30b <- rnd(read_rev("X12b_load_ordered_beta"), 4) |>
  dplyr::mutate(outcome = relabel_vals(outcome, c(bal_ts = "BAL vs tracheal aspirate", bal_nasal = "BAL vs nasal swab"))) |>
  relabel_cols(c(slope_logit = "Slope (logit scale)", se = "SE",
                 n_exact_one = "Pairs with dissimilarity of 1, n", n_exact_zero = "Pairs with dissimilarity of 0, n"))
emit(s30b, "S30b",
     "Exploratory: ordered beta mixed models for the bounded outcome",
     "Bray-Curtis lies in [0, 1] and equals 1 when two specimens share no genus; the ordered beta family accommodates exact 0 and 1. Slope on the logit scale per log10 unit of BAL load.")
emit(rnd(read_rev("X12c_load_quartiles")), "S30c", "Exploratory: dissimilarity by quartile of BAL bacterial load", "Medians of within-visit Bray-Curtis; delta_mean is the mean paired difference.")
emit(rnd(read_rev("X13a_time_counts")), "S31a", "Exploratory: triplets and dissimilarity by time point", "Time point 5 (two triplets) is pooled with time point 4.")
emit(rnd(read_rev("X13b_time_predicted")), "S31b", "Exploratory: model-predicted dissimilarity to BAL by time point", "Linear mixed model bc ~ index specimen x time point with random intercepts for patient and visit; fixed-effect predictions with Wald 95% CIs.")
emit(rnd(read_rev("X13d_sampling_days")), "S31c", "Exploratory: recorded sampling days against the protocol schedule", "Protocol days 0, 3, 5 and 7. Year typos within five days of a whole year were corrected.")
emit(rnd(read_rev("X13e_dropout"), 4), "S31d", "Exploratory: first-triplet concordance by later sampling", "Patients who contributed only one triplet against those who contributed later triplets, a check for informative dropout; Mann-Whitney tests.")
emit(rnd(read_rev("X14a_vap_counts")), "S32a", "Exploratory: triplets by VAP status at the visit", "Status from the sampling date relative to the date of VAP diagnosis: peri-VAP within the window, pre-VAP before it, post-VAP after it; No VAP for patients never diagnosed. Windows of 2 (primary), 1 and 3 days.")
VAP_DATES <- read_rev("X14c_vap_dates")
s32b <- rnd(read_rev("X14b_vap_effects"))
N_VAP_CLASSIFIED <- max(s32b$n_visits)
N_ADJ_DROPPED <- N_VAP_CLASSIFIED - min(s32b$n_visits[grepl("adjusted", s32b$outcome)])
N_TRIPLETS_ALL <- nrow(OBJ$trip_meta) / 3
stopifnot(N_TRIPLETS_ALL - N_VAP_CLASSIFIED == VAP_DATES$n_visits_rel_missing)
s32b <- s32b |>
  dplyr::mutate(outcome = relabel_vals(outcome, c("log10 load TA minus BAL" = "log10 load, tracheal aspirate minus BAL"))) |>
  relabel_cols(c(window_days = "Window, days", n_visits = "Triplets, n"))
NUM_WORD <- c("One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine")
emit(s32b, "S32b", "Exploratory: concordance at peri-VAP visits against visits of patients without VAP",
     paste0(NUM_WORD[VAP_DATES$n_visits_rel_missing], " triplet", ifelse(VAP_DATES$n_visits_rel_missing > 1, "s", ""),
            " from a patient with VAP had no recorded sampling date and could not be classified, leaving ",
            N_VAP_CLASSIFIED, " of ", N_TRIPLETS_ALL, " triplets; the adjusted models exclude ", tolower(NUM_WORD[N_ADJ_DROPPED]),
            " further triplets with missing covariates. ",
     "Linear mixed models with random intercepts for patient and visit, adjusted for time point; dominant-genus agreement by binomial mixed model (odds ratio); load difference by linear mixed model. Adjusted model adds SOFA at the visit and antibiotics in the first 24 hours; later antibiotic exposure fields are all or almost all zero in the dataset and could not be used."))
emit(rnd(read_rev("X14d_vap_detection")), "S32c", "Exploratory: detection of selected genera at peri-VAP visits", "Descriptive; 1% threshold; window 2 days.")

jsonlite::write_json(MANIFEST, file.path(sup, "manifest.json"),
                     auto_unbox = TRUE, pretty = TRUE)
message("\nmanifest.json written: ", length(MANIFEST), " tables")
message("Table S1, the STROBE checklist, is authored by hand (S1_strobe_checklist.tsv, read by build_supplement.js)")
