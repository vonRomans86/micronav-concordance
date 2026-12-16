# 05_sensitivity.R -------------------------------------------------------
# Sensitivity analyses for Study 1, promised in the analysis plan:
#   (a) Aitchison distance on centred log-ratio data, as an alternative to
#       Bray-Curtis on proportions. The dataset ships relative abundances
#       only, so a compositional metric is the natural robustness check.
#   (b) Repeating the primary comparison after excluding every visit that
#       contains a specimen whose compartment label contradicts its
#       identifier, to show the curation decision does not drive the result.
#   (c) Participant and specimen flow, for STROBE item 13.
# Intermediate tables go to output/tables/sensitivity/ (TSV); 06_supplement.R
# turns them into Supplementary Tables S2, S13a-c and S14.
# Run after 02_concordance.R.

source("R/00_setup.R")

check_pkgs(pkg_eco)

OBJ <- readRDS(file.path(PATHS$tables, "concordance_objects.rds"))
RES <- readRDS(file.path(PATHS$tables, "concordance_results.rds"))
otu <- arrow::read_parquet(file.path(PATHS$data, "micronav_otu.parquet"))
genus <- arrow::read_parquet(file.path(PATHS$data, "micronav_genus.parquet"))
clin <- arrow::read_parquet(file.path(PATHS$data, "micronav_clinical.parquet"))

sens <- file.path(PATHS$tables, "sensitivity")
dir.create(sens, showWarnings = FALSE, recursive = TRUE)
write_sens <- function(x, name) {
  readr::write_tsv(x, file.path(sens, paste0(name, ".tsv")))
  message(sprintf("  %-46s %3d rows", paste0(name, ".tsv"), nrow(x)))
  invisible(x)
}

set.seed(SEED)

# ---- genus matrix, samples x genera ------------------------------------
mat <- genus |>
  tidyr::pivot_wider(id_cols = specimen, names_from = genus,
                     values_from = abundance, values_fill = 0) |>
  tibble::column_to_rownames("specimen") |>
  as.matrix()

meta <- OBJ$trip_meta
by_comp <- function(comp) meta$specimen[meta$tissue_type == comp][
  match(OBJ$triplets, meta$visit_id[meta$tissue_type == comp])]
s_bal   <- by_comp("bal")
s_ts    <- by_comp("ts")
s_nasal <- by_comp("nasal")
stopifnot(!anyNA(c(s_bal, s_ts, s_nasal)))

# ===== (a) Aitchison distance on CLR-transformed data ====================
# Zeros are structural in a proportions table. We replace them with half the
# smallest observed non-zero proportion, a standard multiplicative-style
# replacement, then renormalise and take the centred log-ratio. Euclidean
# distance on CLR coordinates is the Aitchison distance.
pseudo <- min(mat[mat > 0]) / 2
m2 <- mat
m2[m2 == 0] <- pseudo
m2 <- m2 / rowSums(m2)
clr <- t(apply(m2, 1, function(x) log(x) - mean(log(x))))

all_spec <- unique(c(s_bal, s_ts, s_nasal))
D_ait <- as.matrix(stats::dist(clr[all_spec, ], method = "euclidean"))

within_ait <- tibble::tibble(
  visit_id  = OBJ$triplets,
  bal_ts    = D_ait[cbind(s_bal, s_ts)],
  bal_nasal = D_ait[cbind(s_bal, s_nasal)],
  ts_nasal  = D_ait[cbind(s_ts, s_nasal)]
)

visit_patient <- meta$patient_ID[match(OBJ$triplets, meta$visit_id)]
different_patient <- outer(visit_patient, visit_patient, "!=")
cross_pairs <- function(a, b) D_ait[a, b, drop = FALSE][different_patient]

perm_p_median <- function(obs, pool, nperm = 999) {
  n <- length(obs)
  null_med <- replicate(nperm, stats::median(sample(pool, n, replace = TRUE)))
  (sum(null_med <= stats::median(obs)) + 1) / (nperm + 1)
}
auc_vs_pool <- function(obs, pool, n = 20000) {
  a <- sample(obs, n, replace = TRUE); b <- sample(pool, n, replace = TRUE)
  mean(a < b) + 0.5 * mean(a == b)
}

pool_ts    <- cross_pairs(s_bal, s_ts)
pool_nasal <- cross_pairs(s_bal, s_nasal)

s_ait <- tibble::tibble(
  comparison = c("BAL vs tracheal aspirate", "BAL vs nasal swab",
                 "Tracheal aspirate vs nasal swab"),
  n_within = nrow(within_ait),
  aitchison_within_median = round(c(stats::median(within_ait$bal_ts),
                                    stats::median(within_ait$bal_nasal),
                                    stats::median(within_ait$ts_nasal)), 2),
  n_between = c(length(pool_ts), length(pool_nasal), NA_integer_),
  aitchison_between_median = c(round(stats::median(pool_ts), 2),
                               round(stats::median(pool_nasal), 2), NA_real_),
  p_permutation = c(fmt_p(perm_p_median(within_ait$bal_ts, pool_ts)),
                    fmt_p(perm_p_median(within_ait$bal_nasal, pool_nasal)), NA_character_),
  auc = c(round(auc_vs_pool(within_ait$bal_ts, pool_ts), 3),
          round(auc_vs_pool(within_ait$bal_nasal, pool_nasal), 3), NA_real_)
)

# Is the tracheal aspirate closer to BAL than the nasal swab, on this metric?
closer <- within_ait$bal_ts < within_ait$bal_nasal
bt <- stats::binom.test(sum(closer), length(closer), 0.5)
s_ait_closer <- tibble::tibble(
  metric = "Aitchison (CLR)",
  n_visits = length(closer),
  ts_closer_to_bal_n = sum(closer),
  ts_closer_to_bal_pct = round(100 * mean(closer), 1),
  ci_low = round(100 * bt$conf.int[1], 1),
  ci_high = round(100 * bt$conf.int[2], 1),
  p_binomial = fmt_p(bt$p.value)
)

# PERMANOVA on the Aitchison distance, same restricted permutation scheme
d_ait_trip <- stats::as.dist(D_ait[meta$specimen, meta$specimen])
perm_ctrl <- permute::how(blocks = factor(meta$patient_ID), nperm = 999)
pm_ait <- vegan::adonis2(d_ait_trip ~ tissue_type, data = meta,
                         permutations = perm_ctrl)
bd_ait <- vegan::betadisper(d_ait_trip, factor(meta$tissue_type))
bd_ait_p <- vegan::permutest(bd_ait, permutations = 999)$tab$`Pr(>F)`[1]

# The Bray-Curtis row is the PERMANOVA of 02_concordance.R: permutations within
# patient, dispersion by ANOVA without blocking. The primary analyses, blocked
# within visit, are in 07_revision.R (R09, R17).
pm_bc <- RES$permanova_compartment
s_ait_permanova <- tibble::tibble(
  metric = c("Bray-Curtis", "Aitchison (centered log-ratio)"),
  r2_compartment = round(c(pm_bc$R2[1], pm_ait$R2[1]), 5),
  p_compartment = fmt_p(c(pm_bc$`Pr(>F)`[1], pm_ait$`Pr(>F)`[1])),
  dispersion_p = fmt_p(c(RES$betadisper$`Pr(>F)`[1], bd_ait_p))
)

# ===== (b) excluding visits with a discrepant compartment label ==========
flagged_specimens <- otu$specimen[otu$tissue_mismatch]
flagged_visits <- OBJ$alpha$visit_id[OBJ$alpha$specimen %in% flagged_specimens] |> unique()
message("  flagged specimens: ", length(flagged_specimens),
        " in ", length(flagged_visits), " visits")

keep <- !(OBJ$triplets %in% flagged_visits)
w <- OBJ$within_bc[keep, ]
s_excl <- tibble::tibble(
  analysis = c("All complete triplets (primary)",
               "Excluding visits with a discrepant compartment label"),
  n_triplets = c(nrow(OBJ$within_bc), nrow(w)),
  bc_bal_ts_median = round(c(stats::median(OBJ$within_bc$bal_ts),
                             stats::median(w$bal_ts)), 3),
  bc_bal_nasal_median = round(c(stats::median(OBJ$within_bc$bal_nasal),
                                stats::median(w$bal_nasal)), 3),
  bc_ts_nasal_median = round(c(stats::median(OBJ$within_bc$ts_nasal),
                               stats::median(w$ts_nasal)), 3),
  ts_closer_to_bal_pct = round(100 * c(mean(OBJ$within_bc$bal_ts < OBJ$within_bc$bal_nasal),
                                       mean(w$bal_ts < w$bal_nasal)), 1)
)

# ===== (c) participant and specimen flow (STROBE item 13) ===============
n_visits_all <- dplyr::n_distinct(OBJ$alpha$visit_id)
n_zero_load <- RES$load$n_excluded_zero
s_flow <- tibble::tribble(
  ~step, ~patients, ~visits, ~specimens,
  "Enrolled in the MicroNAV cohort", nrow(clin), NA_integer_, NA_integer_,
  "With at least one sequenced specimen",
    dplyr::n_distinct(otu$patient_ID), n_visits_all, nrow(otu),
  "Visits with all three compartments sampled",
    dplyr::n_distinct(OBJ$trip_meta$patient_ID), length(OBJ$triplets),
    length(OBJ$triplets) * 3L,
  "Visits with paired bacterial load in BAL and tracheal aspirate (complete triplet not required)",
    NA_integer_, nrow(OBJ$load_wide) + n_zero_load, NA_integer_,
  paste("After excluding", spell_n(n_zero_load, FALSE), "BAL specimens recording zero copies per microliter"),
    NA_integer_, nrow(OBJ$load_wide), NA_integer_
)
s_flow$note <- c(
  "As reported by the data providers",
  {n_unseq <- nrow(clin) - dplyr::n_distinct(otu$patient_ID)
   paste(spell_n(n_unseq), ifelse(n_unseq == 1, "enrolled patient has", "enrolled patients have"),
         "no sequenced specimen")},
  paste0("Analysis sample for every primary comparison; ",
         spell_n(dplyr::n_distinct(otu$patient_ID) - dplyr::n_distinct(OBJ$trip_meta$patient_ID), FALSE),
         " of the sequenced patients contributed no complete triplet"),
  "Nasal swabs carry no quantification",
  "Excluded from load analyses only; rank statistics essentially unaffected"
)

message("Sensitivity and flow tables:")
write_sens(s_flow,            "participant_specimen_flow")
write_sens(s_ait,             "aitchison_dissimilarity")
write_sens(s_ait_closer,      "aitchison_ts_vs_nasal")
write_sens(s_ait_permanova,   "aitchison_permanova")
write_sens(s_excl,            "excluding_discrepant_labels")

message("\nAitchison pseudocount used: ", signif(pseudo, 3), " (half the smallest non-zero proportion)")
