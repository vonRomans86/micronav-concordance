# 08_revision_exploratory.R ----------------------------------------------
# Exploratory analyses added in the methodological revision (SAP v2, items
# 12-14). Introduced after the original results were seen; hypothesis-
# generating only. P values are reported with Benjamini-Hochberg adjustment
# within the exploratory family (F5) and are not used for confirmatory claims.
#
#   12  BAL bacterial load and within-visit dissimilarity
#   13  change in concordance over the course of ventilation
#   14  concordance at visits close to a VAP diagnosis
#
# Run after 07_revision.R.

source("R/00_setup.R")
check_pkgs(c("lme4", "glmmTMB", "splines"))
suppressPackageStartupMessages({ library(lme4) })

REV <- file.path(PATHS$tables, "revision")
O   <- readRDS(file.path(REV, "revision_objects.rds"))
save_rev <- function(x, name) {
  readr::write_csv(x, file.path(REV, paste0(name, ".csv")), na = "")
  message(sprintf("  %-44s %4d rows", name, nrow(x)))
  invisible(x)
}
set.seed(SEED)

V <- O$V; W <- O$W
W <- dplyr::left_join(W, V[, c("visit_id", "load_bal")], by = "visit_id")
ctrl <- lme4::lmerControl(optimizer = "bobyqa")
conv_ok <- function(f) is.null(f@optinfo$conv$lme4$messages) && !lme4::isSingular(f)

#' Long format: one row per visit x index specimen.
to_long <- function(df) {
  dplyr::bind_rows(
    dplyr::mutate(df, type = "Tracheal aspirate", bc = bal_ts),
    dplyr::mutate(df, type = "Nasal swab", bc = bal_nasal)) |>
    dplyr::mutate(type = factor(type, levels = c("Tracheal aspirate", "Nasal swab")))
}

#' Tidy a fixed-effect table with Wald CIs.
fx <- function(f, model) {
  co <- summary(f)$coefficients
  tibble::tibble(model = model, term = rownames(co), estimate = co[, 1],
                 se = co[, 2], ci_low = co[, 1] - 1.96 * co[, 2],
                 ci_high = co[, 1] + 1.96 * co[, 2])
}
lrt <- function(f0, f1, label) {
  a <- stats::anova(f0, f1)
  tibble::tibble(test = label, chisq = a$Chisq[2], df = a$Df[2], p = a$`Pr(>Chisq)`[2])
}

# =========================================================================
# 12. BAL bacterial load and dissimilarity
# =========================================================================
message("Item 12: bacterial load and dissimilarity ...")
L12 <- W |>
  dplyr::filter(!is.na(load_bal), load_bal > 0) |>
  dplyr::mutate(log_load = log10(load_bal),
                log_load_c = log_load - mean(log_load),
                load_quartile = dplyr::ntile(log_load, 4))
message("  triplets with positive BAL load: ", nrow(L12))

fit_load <- function(y) {
  d <- dplyr::mutate(L12, y = .data[[y]])
  m0 <- lme4::lmer(y ~ 1 + (1 | patient), data = d, REML = FALSE, control = ctrl)
  m1 <- lme4::lmer(y ~ log_load_c + (1 | patient), data = d, REML = FALSE, control = ctrl)
  m2 <- lme4::lmer(y ~ splines::ns(log_load_c, df = 3) + (1 | patient), data = d,
                   REML = FALSE, control = ctrl)
  # Bounded outcome check: Bray-Curtis lies in [0, 1] and reaches exactly 1
  # when two specimens share no genus, so an ordered beta model (which allows
  # 0 and 1) is fitted alongside the Gaussian one.
  mb <- glmmTMB::glmmTMB(y ~ log_load_c + (1 | patient), data = d,
                         family = glmmTMB::ordbeta())
  cb <- summary(mb)$coefficients$cond
  list(
    fixed = dplyr::bind_rows(fx(m1, paste0(y, " ~ log10 BAL load (linear)"))),
    tests = dplyr::bind_rows(
      lrt(m0, m1, paste0(y, ": linear term for log10 BAL load")),
      lrt(m1, m2, paste0(y, ": non-linearity (natural spline, 3 df) vs linear"))),
    beta = tibble::tibble(outcome = y, model = "ordered beta, random intercept",
                          slope_logit = cb[2, 1], se = cb[2, 2], p = cb[2, 4],
                          n_exact_one = sum(d$y == 1), n_exact_zero = sum(d$y == 0)),
    converged = c(conv_ok(m1), conv_ok(m2))
  )
}
F12_ts <- fit_load("bal_ts"); F12_na <- fit_load("bal_nasal")

# Joint model: does the load association differ between index specimens?
L12l <- to_long(L12)
j0 <- lme4::lmer(bc ~ type + log_load_c + (1 | patient) + (1 | visit_id),
                 data = L12l, REML = FALSE, control = ctrl)
j1 <- lme4::lmer(bc ~ type * log_load_c + (1 | patient) + (1 | visit_id),
                 data = L12l, REML = FALSE, control = ctrl)
LOAD_ASSOC <- list(
  fixed = dplyr::bind_rows(F12_ts$fixed, F12_na$fixed,
                           fx(j1, "joint: bc ~ type * log10 BAL load")),
  tests = dplyr::bind_rows(F12_ts$tests, F12_na$tests,
                           lrt(j0, j1, "joint: type x log10 BAL load interaction")),
  beta = dplyr::bind_rows(F12_ts$beta, F12_na$beta),
  quartiles = L12 |>
    dplyr::summarise(n = dplyr::n(),
                     load_min = min(load_bal), load_max = max(load_bal),
                     bc_bal_ts_median = stats::median(bal_ts),
                     bc_bal_nasal_median = stats::median(bal_nasal),
                     delta_mean = mean(delta), .by = load_quartile) |>
    dplyr::arrange(load_quartile)
)
print(LOAD_ASSOC$tests); print(LOAD_ASSOC$quartiles)

# =========================================================================
# 13. time course of concordance
# =========================================================================
message("Item 13: time course ...")
# Time point 5 holds two triplets; it is pooled with time point 4.
W13 <- W |>
  dplyr::mutate(tp = factor(ifelse(timepoint >= 4, "4+", as.character(timepoint)),
                            levels = c("1", "2", "3", "4+")))
N_TP <- W13 |>
  dplyr::summarise(n_triplets = dplyr::n(), n_patients = dplyr::n_distinct(patient),
                   bc_bal_ts_median = stats::median(bal_ts),
                   bc_bal_nasal_median = stats::median(bal_nasal),
                   delta_mean = mean(delta), .by = tp) |>
  dplyr::arrange(tp)

W13l <- to_long(W13)
t0m <- lme4::lmer(bc ~ type + (1 | patient) + (1 | visit_id), data = W13l,
                  REML = FALSE, control = ctrl)
t1m <- lme4::lmer(bc ~ type + tp + (1 | patient) + (1 | visit_id), data = W13l,
                  REML = FALSE, control = ctrl)
t2m <- lme4::lmer(bc ~ type * tp + (1 | patient) + (1 | visit_id), data = W13l,
                  REML = FALSE, control = ctrl)

# Predicted means by type x time point with Wald CIs (fixed effects only).
nd <- expand.grid(type = levels(W13l$type), tp = levels(W13l$tp))
X <- stats::model.matrix(~ type * tp, nd)
b <- lme4::fixef(t2m); Vb <- as.matrix(stats::vcov(t2m))
nd$estimate <- as.vector(X %*% b)
nd$se <- sqrt(diag(X %*% Vb %*% t(X)))
nd$ci_low <- nd$estimate - 1.96 * nd$se; nd$ci_high <- nd$estimate + 1.96 * nd$se

# Actual sampling day, from the recorded dates, against the protocol schedule
# (days 0, 3, 5, 7). Year typos (differences within 5 days of +-365/366) are
# corrected and counted.
clin <- arrow::read_parquet(file.path(PATHS$data, "micronav_clinical.parquet"))
DATE_COLS <- c(`1` = "date_first_sample", `2` = "date_72h", `3` = "date_third_samples",
               `4` = "date_fourth_samples", `5` = "date_fifth_samples")
pdate <- function(x) as.Date(as.character(x), format = "%d/%m/%Y")
fix_year <- function(d) {
  out <- d
  k <- !is.na(d) & abs(abs(d) - 365.5) <= 5
  out[k] <- d[k] - sign(d[k]) * round(abs(d[k]) / 365.25) * 365
  attr(out, "n_fixed") <- sum(k)
  out
}
day_rel <- purrr::map_dfr(seq_len(nrow(W13)), function(r) {
  p <- W13$patient[r]; tp <- W13$timepoint[r]
  row <- clin[clin$patient_ID == p, ]
  d1 <- pdate(row$date_first_sample); dk <- pdate(row[[DATE_COLS[[as.character(tp)]]]])
  tibble::tibble(visit_id = W13$visit_id[r], raw_day = as.numeric(dk - d1))
})
day_fixed <- fix_year(day_rel$raw_day)
W13$day <- as.numeric(day_fixed)
W13$protocol_day <- c(0, 3, 5, 7, 9)[W13$timepoint]
DAYS <- tibble::tibble(
  n_triplets = nrow(W13), n_with_date = sum(!is.na(W13$day)),
  n_year_typos_corrected = attr(day_fixed, "n_fixed"),
  n_on_protocol_day = sum(W13$day == W13$protocol_day, na.rm = TRUE),
  n_within_1_day = sum(abs(W13$day - W13$protocol_day) <= 1, na.rm = TRUE),
  n_implausible = sum(W13$day < 0 | W13$day > 30, na.rm = TRUE)
)
print(DAYS)

# Informative dropout. Patients sampled later are those still ventilated.
# (a) Is first-visit concordance different in patients who went on to
#     contribute later triplets? (b) Repeat the time model in patients with
#     triplets at both time points 1 and 2 only.
n_tr <- W13 |> dplyr::count(patient, name = "n_tr")
first <- W13 |> dplyr::filter(visit_id %in% O$first_visit) |>
  dplyr::left_join(n_tr, by = "patient") |>
  dplyr::mutate(later = n_tr > 1)
DROPOUT <- tibble::tibble(
  comparison = c("bal_ts at first triplet", "bal_nasal at first triplet", "delta at first triplet"),
  median_single_triplet = c(stats::median(first$bal_ts[!first$later]),
                            stats::median(first$bal_nasal[!first$later]),
                            stats::median(first$delta[!first$later])),
  median_later_triplets = c(stats::median(first$bal_ts[first$later]),
                            stats::median(first$bal_nasal[first$later]),
                            stats::median(first$delta[first$later])),
  n_single = sum(!first$later), n_later = sum(first$later),
  p_wilcoxon = c(stats::wilcox.test(bal_ts ~ later, first)$p.value,
                 stats::wilcox.test(bal_nasal ~ later, first)$p.value,
                 stats::wilcox.test(delta ~ later, first)$p.value)
)
both12 <- W13 |> dplyr::filter(timepoint %in% 1:2) |>
  dplyr::filter(dplyr::n() == 2, .by = patient)
b12l <- to_long(both12) |> dplyr::mutate(tp = droplevels(tp))
b0 <- lme4::lmer(bc ~ type + tp + (1 | patient), data = b12l, REML = FALSE, control = ctrl)
b1 <- lme4::lmer(bc ~ type * tp + (1 | patient), data = b12l, REML = FALSE, control = ctrl)

TIME <- list(
  n = N_TP, predicted = tibble::as_tibble(nd),
  tests = dplyr::bind_rows(
    lrt(t0m, t1m, "time point main effect (4 levels)"),
    lrt(t1m, t2m, "type x time point interaction"),
    lrt(b0, b1, sprintf("type x time interaction, patients with T1 and T2 (n = %d)",
                        dplyr::n_distinct(both12$patient)))),
  fixed = fx(t2m, "bc ~ type * time point + (1|patient) + (1|visit)"),
  days = DAYS, dropout = DROPOUT,
  converged = c(conv_ok(t1m), conv_ok(t2m), conv_ok(b1))
)
print(TIME$tests); print(TIME$n)

# =========================================================================
# 14. visits close to a VAP diagnosis
# =========================================================================
message("Item 14: VAP ...")
# VAP status is defined per visit from the sampling date relative to the date
# of VAP diagnosis (follow_up_date_vap). A patient-level "ever VAP" flag is
# not used, since it says nothing about the state of the airway at a given
# visit. Primary window: within 2 days of diagnosis ("peri-VAP"); windows of
# 1 and 3 days as sensitivity analyses. Visits of VAP patients more than the
# window before diagnosis are "pre-VAP", after it "post-VAP"; visits of
# patients who never developed VAP are the reference.
vap_rel <- purrr::map_dfr(seq_len(nrow(W13)), function(r) {
  p <- W13$patient[r]; tp <- W13$timepoint[r]
  row <- clin[clin$patient_ID == p, ]
  dk <- pdate(row[[DATE_COLS[[as.character(tp)]]]])
  dv <- pdate(row$follow_up_date_vap)
  tibble::tibble(visit_id = W13$visit_id[r], vap_patient = !is.na(dv),
                 raw_rel = as.numeric(dk - dv))
})
rel_fixed <- fix_year(vap_rel$raw_rel)
vap_rel$rel <- as.numeric(rel_fixed)
W14 <- dplyr::left_join(W13, vap_rel, by = "visit_id")
# SOFA at the matching time point (intubation, 72 h, day 5, day 7).
SOFA_COLS <- c(`1` = "sofa_score_intubation", `2` = "sofa_score_72h",
               `3` = "sofa_score_day_5", `4` = "sofa_score_day7", `5` = "sofa_score_day7")
W14$sofa <- purrr::map2_dbl(W14$patient, W14$timepoint, function(p, tp)
  suppressWarnings(as.numeric(clin[[SOFA_COLS[[as.character(tp)]]]][clin$patient_ID == p])))
W14$ab_24h <- clin$ab_24h[match(W14$patient, clin$patient_ID)]

classify <- function(rel, vap_patient, win) {
  dplyr::case_when(!vap_patient ~ "No VAP",
                   is.na(rel) ~ NA_character_,
                   rel < -win ~ "Pre-VAP",
                   rel <= win ~ "Peri-VAP",
                   TRUE ~ "Post-VAP")
}
vap_levels <- c("No VAP", "Pre-VAP", "Peri-VAP", "Post-VAP")

DOM <- readRDS(file.path(PATHS$tables, "concordance_objects.rds"))$dom
W14 <- dplyr::left_join(W14, DOM, by = "visit_id") |>
  dplyr::mutate(agree_ts = bal == ts, agree_nasal = bal == nasal)
LV <- O$LVp |> dplyr::select(visit_id, d_load = d)
W14 <- dplyr::left_join(W14, LV, by = "visit_id")

vap_models <- function(win) {
  d <- W14 |> dplyr::mutate(status = factor(classify(rel, vap_patient, win), levels = vap_levels)) |>
    dplyr::filter(!is.na(status))
  dl <- to_long(d)
  m0 <- lme4::lmer(bc ~ type + tp + (1 | patient) + (1 | visit_id), data = dl,
                   REML = FALSE, control = ctrl)
  m1 <- lme4::lmer(bc ~ type + tp + status + (1 | patient) + (1 | visit_id), data = dl,
                   REML = FALSE, control = ctrl)
  m2 <- lme4::lmer(bc ~ type * status + tp + (1 | patient) + (1 | visit_id), data = dl,
                   REML = FALSE, control = ctrl)
  # Adjusted for SOFA at the visit and antibiotics in the first 24 h, on the
  # visits where SOFA is recorded.
  da <- dplyr::filter(dl, !is.na(sofa), !is.na(ab_24h))
  ma0 <- lme4::lmer(bc ~ type + tp + sofa + ab_24h + (1 | patient) + (1 | visit_id),
                    data = da, REML = FALSE, control = ctrl)
  ma1 <- lme4::lmer(bc ~ type + tp + sofa + ab_24h + status + (1 | patient) + (1 | visit_id),
                    data = da, REML = FALSE, control = ctrl)
  peri <- function(f) {
    co <- summary(f)$coefficients["statusPeri-VAP", ]
    c(estimate = co[[1]], ci_low = co[[1]] - 1.96 * co[[2]], ci_high = co[[1]] + 1.96 * co[[2]])
  }
  # Dominant-genus agreement, TA and nasal, and load difference.
  ga <- function(y) {
    dd <- dplyr::mutate(d, y = .data[[y]])
    g <- suppressMessages(lme4::glmer(y ~ status + tp + (1 | patient), data = dd,
                                      family = stats::binomial,
                                      control = lme4::glmerControl(optimizer = "bobyqa")))
    co <- summary(g)$coefficients
    if (!"statusPeri-VAP" %in% rownames(co)) return(c(or = NA, ci_low = NA, ci_high = NA))
    co <- co["statusPeri-VAP", ]
    c(or = exp(co[[1]]), ci_low = exp(co[[1]] - 1.96 * co[[2]]),
      ci_high = exp(co[[1]] + 1.96 * co[[2]]))
  }
  dld <- dplyr::filter(d, !is.na(d_load))
  ml <- lme4::lmer(d_load ~ status + tp + (1 | patient), data = dld, REML = TRUE, control = ctrl)
  col <- summary(ml)$coefficients["statusPeri-VAP", ]
  pu <- peri(m1); pa <- peri(ma1)
  # Type-specific peri-VAP contrasts from the interaction model.
  b2 <- lme4::fixef(m2); V2 <- as.matrix(stats::vcov(m2))
  cvec <- function(nasal) {
    v <- stats::setNames(numeric(length(b2)), names(b2))
    v["statusPeri-VAP"] <- 1
    if (nasal) v["typeNasal swab:statusPeri-VAP"] <- 1
    est <- sum(v * b2); se <- sqrt(as.numeric(t(v) %*% V2 %*% v))
    c(estimate = est, ci_low = est - 1.96 * se, ci_high = est + 1.96 * se)
  }
  pt <- cvec(FALSE); pn <- cvec(TRUE)
  list(
    counts = d |> dplyr::count(status, name = "n_triplets") |>
      dplyr::left_join(d |> dplyr::summarise(n_patients = dplyr::n_distinct(patient),
                                             bc_bal_ts_median = stats::median(bal_ts),
                                             bc_bal_nasal_median = stats::median(bal_nasal),
                                             agree_ts = mean(agree_ts),
                                             agree_nasal = mean(agree_nasal),
                                             .by = status), by = "status") |>
      dplyr::mutate(window_days = win, .before = 1),
    effects = tibble::tibble(
      window_days = win,
      outcome = c("Bray-Curtis BAL vs tracheal aspirate (peri-VAP vs no VAP)",
                  "Bray-Curtis BAL vs nasal swab (peri-VAP vs no VAP)",
                  "Bray-Curtis to BAL, both index specimens (peri-VAP vs no VAP)",
                  "Same, adjusted for SOFA and antibiotics in first 24 h",
                  "Dominant genus agrees with BAL, tracheal aspirate (OR)",
                  "Dominant genus agrees with BAL, nasal swab (OR)",
                  "log10 load TA minus BAL"),
      estimate = c(pt[["estimate"]], pn[["estimate"]], pu[["estimate"]], pa[["estimate"]], ga("agree_ts")[["or"]],
                   ga("agree_nasal")[["or"]], col[[1]]),
      ci_low = c(pt[["ci_low"]], pn[["ci_low"]], pu[["ci_low"]], pa[["ci_low"]], ga("agree_ts")[["ci_low"]],
                 ga("agree_nasal")[["ci_low"]], col[[1]] - 1.96 * col[[2]]),
      ci_high = c(pt[["ci_high"]], pn[["ci_high"]], pu[["ci_high"]], pa[["ci_high"]], ga("agree_ts")[["ci_high"]],
                  ga("agree_nasal")[["ci_high"]], col[[1]] + 1.96 * col[[2]]),
      n_visits = c(nrow(d), nrow(d), nrow(d), dplyr::n_distinct(da$visit_id), nrow(d), nrow(d), nrow(dld))
    ),
    singular = c(lme4::isSingular(m1), lme4::isSingular(m2)),
    tests = dplyr::bind_rows(lrt(m0, m1, sprintf("VAP status main effect (window +-%d d)", win)),
                             lrt(m1, m2, sprintf("type x VAP status (window +-%d d)", win)),
                             lrt(ma0, ma1, sprintf("VAP status, adjusted (window +-%d d)", win)))
  )
}
VAPM <- purrr::map(c(2, 1, 3), vap_models)
VAP <- list(
  counts = purrr::map_dfr(VAPM, "counts"),
  effects = purrr::map_dfr(VAPM, "effects"),
  tests = purrr::map_dfr(VAPM, "tests"),
  dates = tibble::tibble(n_vap_patients_in_triplets = dplyr::n_distinct(W14$patient[W14$vap_patient]),
                         n_visits_vap_patients = sum(W14$vap_patient),
                         n_visits_rel_missing = sum(W14$vap_patient & is.na(W14$rel)),
                         n_year_typos_corrected = attr(rel_fixed, "n_fixed"))
)
print(VAP$counts); print(VAP$effects); print(VAP$tests)

# Pathogen detection at peri-VAP visits (descriptive, primary window).
GEN <- c("Staphylococcus", "Pseudomonas", "Acinetobacter", "Haemophilus")
genus_tbl <- arrow::read_parquet(file.path(PATHS$data, "micronav_genus.parquet"))
ab <- function(spec, g) {
  x <- genus_tbl[genus_tbl$genus == g, c("specimen", "abundance")]
  v <- x$abundance[match(spec, x$specimen)]; ifelse(is.na(v), 0, v) >= PRESENCE_THRESHOLD
}
st2 <- classify(W14$rel, W14$vap_patient, 2)
VAP_DET <- purrr::map_dfr(GEN, function(g) {
  ref <- ab(O$s_bal, g); ts <- ab(O$s_ts, g); na <- ab(O$s_nasal, g)
  purrr::map_dfr(c("Peri-VAP", "No VAP"), function(s) {
    k <- st2 %in% s
    tibble::tibble(genus = g, status = s, n_visits = sum(k), n_bal_positive = sum(ref[k]),
                   sens_ts = if (sum(ref[k])) sum(ref[k] & ts[k]) / sum(ref[k]) else NA,
                   sens_nasal = if (sum(ref[k])) sum(ref[k] & na[k]) / sum(ref[k]) else NA)
  })
})

# =========================================================================
# exploratory family F5: Benjamini-Hochberg across the primary-window tests
# =========================================================================
F5 <- dplyr::bind_rows(
  LOAD_ASSOC$tests |> dplyr::mutate(item = "12"),
  TIME$tests |> dplyr::mutate(item = "13"),
  VAP$tests |> dplyr::filter(grepl("2 d", test)) |> dplyr::mutate(item = "14")
) |> dplyr::mutate(family = "F5 exploratory", p_bh = stats::p.adjust(p, "BH"))
print(F5)

# =========================================================================
# write out
# =========================================================================
message("Writing exploratory tables:")
save_rev(LOAD_ASSOC$fixed, "X12a_load_fixed_effects")
save_rev(LOAD_ASSOC$beta, "X12b_load_ordered_beta")
save_rev(LOAD_ASSOC$quartiles, "X12c_load_quartiles")
save_rev(TIME$n, "X13a_time_counts")
save_rev(TIME$predicted, "X13b_time_predicted")
save_rev(TIME$fixed, "X13c_time_fixed_effects")
save_rev(TIME$days, "X13d_sampling_days")
save_rev(TIME$dropout, "X13e_dropout")
save_rev(VAP$counts, "X14a_vap_counts")
save_rev(VAP$effects, "X14b_vap_effects")
save_rev(VAP$dates, "X14c_vap_dates")
save_rev(VAP_DET, "X14d_vap_detection")
save_rev(F5, "X15_multiplicity_exploratory")

saveRDS(list(L12 = L12, LOAD_ASSOC = LOAD_ASSOC, W13 = W13, TIME = TIME,
             W14 = W14, VAP = VAP, VAP_DET = VAP_DET, F5 = F5),
        file.path(REV, "exploratory_objects.rds"))
writeLines(c(paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             paste("Converged and non-singular, item 12 (TA linear, TA spline, nasal linear, nasal spline):",
                   paste(c(F12_ts$converged, F12_na$converged), collapse = " ")),
             paste("Converged and non-singular, item 13 (main, interaction, T1-T2):",
                   paste(TIME$converged, collapse = " ")),
             paste("Singular fit, item 14 (main, interaction) by window 2/1/3 d:",
                   paste(unlist(purrr::map(VAPM, "singular")), collapse = " ")),
             "Singular fits arise because, with two index specimens per visit, the visit",
             "random intercept is estimated at or near zero once patient is in the model;",
             "fixed effects are unaffected and the fits were retained.",
             "", utils::capture.output(utils::sessionInfo())),
           file.path(REV, "session_info_08.txt"))
message("08_revision_exploratory complete.")
