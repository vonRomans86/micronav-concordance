# 04_table1.R ------------------------------------------------------------
# Table 1 for the Study 1 manuscript: characteristics of the patients who
# contributed at least one complete BAL / tracheal aspirate / nasal triplet,
# compared with the rest of the cohort.
# Run after 02_concordance.R.

source("R/00_setup.R")

clin <- arrow::read_parquet(file.path(PATHS$data, "micronav_clinical.parquet"))
otu  <- arrow::read_parquet(file.path(PATHS$data, "micronav_otu.parquet"))
OBJ  <- readRDS(file.path(PATHS$tables, "concordance_objects.rds"))

included <- unique(OBJ$trip_meta$patient_ID)

# Outcomes live in the OTU file, one row per sample: collapse to one per patient.
outcomes <- otu |>
  dplyr::summarise(
    dplyr::across(c(hospital_mortality, mortality_28d, mortality_90d,
                    intubation_days, length_stay, tracheostomy),
                  ~ dplyr::first(.x)),
    .by = patient_ID
  )

pt <- clin |>
  dplyr::select(patient_ID, age, sex, bmi, apache_score_intubation,
                sofa_score_intubation,
                vap_development, delirium_icu, copd, diabetes_mellitus,
                active_cancer, chronic_kidney_disease, invt_24h_vasopressors) |>
  dplyr::left_join(outcomes, by = "patient_ID") |>
  dplyr::mutate(group = ifelse(patient_ID %in% included,
                               "Triplet subset", "Not included"))

num_row <- function(var, label, digits = 1) {
  d <- pt[[var]]
  f <- function(i) {
    x <- d[i]; x <- x[!is.na(x)]
    if (!length(x)) return("-")
    sprintf("%.*f (%.*f-%.*f)", digits, stats::median(x),
            digits, stats::quantile(x, .25), digits, stats::quantile(x, .75))
  }
  tibble::tibble(characteristic = label,
                 triplet = f(pt$group == "Triplet subset"),
                 other   = f(pt$group != "Triplet subset"),
                 p = fmt_p(tryCatch(
                   stats::wilcox.test(d ~ pt$group, exact = FALSE)$p.value,
                   error = function(e) NA_real_)))
}

bin_row <- function(var, label, positive = 1) {
  d <- pt[[var]]
  f <- function(i) {
    x <- d[i]; x <- x[!is.na(x)]
    if (!length(x)) return("-")
    sprintf("%d (%.0f%%)", sum(x == positive), 100 * mean(x == positive))
  }
  tab <- table(pt$group, d == positive)
  tibble::tibble(characteristic = label,
                 triplet = f(pt$group == "Triplet subset"),
                 other   = f(pt$group != "Triplet subset"),
                 p = fmt_p(tryCatch(stats::fisher.test(tab)$p.value,
                                    error = function(e) NA_real_)))
}

table1 <- dplyr::bind_rows(
  num_row("age", "Age (years)"),
  bin_row("sex", "Male sex", positive = "M"),
  num_row("bmi", "Body mass index (kg/m2)"),
  num_row("apache_score_intubation", "APACHE II at intubation"),
  num_row("sofa_score_intubation", "SOFA at intubation"),
  # saps_score_intubation is excluded: the data dictionary calls it a SAPS II
  # score, but the values run 1-14 with a mode of 2, which is impossible for a
  # scale that ranges 0-163. The field does not hold what it claims to.
  bin_row("invt_24h_vasopressors", "Vasopressors in first 24 h"),
  bin_row("copd", "COPD"),
  bin_row("diabetes_mellitus", "Diabetes mellitus"),
  bin_row("active_cancer", "Active cancer"),
  bin_row("chronic_kidney_disease", "Chronic kidney disease"),
  num_row("intubation_days", "Days of intubation", 0),
  num_row("length_stay", "Length of stay (days)", 0),
  bin_row("tracheostomy", "Tracheostomy"),
  bin_row("vap_development", "Ventilator-associated pneumonia"),
  bin_row("delirium_icu", "Delirium in ICU"),
  bin_row("hospital_mortality", "In-hospital mortality"),
  bin_row("mortality_28d", "28-day mortality"),
  bin_row("mortality_90d", "90-day mortality")
)

n_tri <- sum(pt$group == "Triplet subset")
n_oth <- sum(pt$group != "Triplet subset")
names(table1) <- c("Characteristic",
                   paste0("Triplet subset (n = ", n_tri, ")"),
                   paste0("Not included (n = ", n_oth, ")"),
                   "P value")

print(as.data.frame(table1), row.names = FALSE)
save_table(table1, "13_table1_patient_characteristics")
message("\nContinuous variables: median (IQR), Mann-Whitney. Binary: n (%), Fisher exact.")
