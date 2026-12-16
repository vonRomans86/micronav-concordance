# 07_revision.R ----------------------------------------------------------
# Main analyses of Study 1 (docs/statistical-analysis-plan.md).
# Every analysis in this script was introduced AFTER the original results
# had been seen. None of it is pre-specified, and the manuscript says so.
#
# What it adds to 02_concordance.R, by item of the revision plan:
#   1  patient-level cluster bootstrap (B = 5000) for every effect measure,
#      and an equal-weight-per-patient sensitivity analysis
#   2  three between-patient reference distributions (all pairs, same batch,
#      same batch and time point), AUC with ties at 0.5, and permutation
#      tests that respect batch and the longitudinal structure
#   3  paired difference dBC = BC(BAL,nasal) - BC(BAL,TA): summaries, mixed
#      model, illustrative TOST
#   4  PERMANOVA blocked within visit, hierarchical variance partition,
#      PERMDISP with the same permutation scheme
#   6  repeated-measures Bland-Altman from a mixed model
#   7  cluster-bootstrap CIs for detection metrics, kappa, balanced accuracy,
#      paired TA-minus-nasal differences
#   8  first-triplet-per-patient sensitivity analysis
#   9  relative abundance thresholds 0.5, 1, 2, 5%
#  10  contamination and low-biomass exclusions
#  11  zero-replacement variants of the Aitchison distance
# Items 12-14 (exploratory) are in 08_revision_exploratory.R.
#
# Bootstrap engine. Resampling patients with replacement is equivalent to
# giving each visit a weight equal to the number of times its patient was
# drawn. Every statistic below is therefore written as a weighted statistic,
# and the same B x patients count matrix drives every analysis, so all
# intervals come from the same 5000 resamples. Between-patient pairs carry the
# weight w_i * w_j and same-patient pairs are never formed, so two bootstrap
# copies of one patient are never treated as two patients.
#
# Run after 02_concordance.R.

source("R/00_setup.R")
check_pkgs(c(pkg_eco, "lme4"))
suppressPackageStartupMessages({ library(vegan); library(lme4) })

REV <- file.path(PATHS$tables, "revision")
dir.create(REV, showWarnings = FALSE, recursive = TRUE)
save_rev <- function(x, name) {
  readr::write_csv(x, file.path(REV, paste0(name, ".csv")), na = "")
  message(sprintf("  %-44s %4d rows", name, nrow(x)))
  invisible(x)
}

B        <- as.integer(Sys.getenv("REV_B", "5000"))   # cluster bootstrap replicates (env override only for quick tests)
NPERM    <- as.integer(Sys.getenv("REV_NPERM", "9999"))  # permutation tests on the median
NPERM_PM <- 999           # PERMANOVA / PERMDISP
SEED_BOOT <- SEED         # 20261213
SEED_PERM <- SEED + 1L
t0 <- Sys.time()

# =========================================================================
# 0. data
# =========================================================================
otu_tbl   <- arrow::read_parquet(file.path(PATHS$data, "micronav_otu.parquet"))
genus_tbl <- arrow::read_parquet(file.path(PATHS$data, "micronav_genus.parquet"))

mat_genus <- genus_tbl |>
  dplyr::select(specimen, genus, abundance) |>
  tidyr::pivot_wider(names_from = genus, values_from = abundance, values_fill = 0) |>
  tibble::column_to_rownames("specimen") |>
  as.matrix()
mat_genus <- mat_genus[otu_tbl$specimen, ]

meta <- otu_tbl |>
  dplyr::select(specimen, visit_id, patient_ID, timepoint, tissue_type, batch,
                bacterial_load, vap)

vw <- meta |>
  dplyr::count(visit_id, tissue_type) |>
  tidyr::pivot_wider(names_from = tissue_type, values_from = n, values_fill = 0)
triplets <- vw$visit_id[vw$bal > 0 & vw$ts > 0 & vw$nasal > 0]

spec_of <- function(comp) {
  m <- meta[meta$visit_id %in% triplets & meta$tissue_type == comp, ]
  stats::setNames(m$specimen, m$visit_id)[triplets]
}
s_bal <- spec_of("bal"); s_ts <- spec_of("ts"); s_nasal <- spec_of("nasal")
stopifnot(!anyNA(c(s_bal, s_ts, s_nasal)))

# One row per triplet. Time point is read from the visit identifier (P6_T1),
# batch from the BAL specimen (one patient, 226, straddles two batches across
# visits; within a visit the batch is always unique).
V <- tibble::tibble(
  visit_id  = triplets,
  patient   = meta$patient_ID[match(s_bal, meta$specimen)],
  timepoint = as.integer(sub(".*_T", "", triplets)),
  batch     = meta$batch[match(s_bal, meta$specimen)],
  load_bal  = meta$bacterial_load[match(s_bal, meta$specimen)],
  load_ts   = meta$bacterial_load[match(s_ts, meta$specimen)]
)
# Batch is attached to each specimen, not to the visit: in one triplet
# (P226_T4) the nasal swab was sequenced in batch R572 and BAL and tracheal
# aspirate in R575. The manuscript's "every within-visit comparison is within
# batch" therefore holds for 263 of 264 triplets, and the BAL-nasal pair of
# that visit is the exception.
spec_batch <- stats::setNames(meta$batch, meta$specimen)
stopifnot(all(spec_batch[s_ts] == V$batch))
V$mixed_batch <- spec_batch[s_nasal] != V$batch
message("Triplets whose specimens span two batches: ",
        paste(V$visit_id[V$mixed_batch], collapse = ", "))
nV <- nrow(V)
patients <- sort(unique(V$patient))
pidx <- match(V$patient, patients)                # visit -> patient index
n_vis_pt <- tabulate(pidx, length(patients))
message("Triplets: ", nV, "; patients: ", length(patients))

# First complete triplet per patient (item 8).
first_visit <- V |>
  dplyr::group_by(patient) |>
  dplyr::slice_min(timepoint, n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::pull(visit_id)

# Genus-level Bray-Curtis over the 792 triplet specimens.
all_spec <- c(s_bal, s_ts, s_nasal)
D_bc <- as.matrix(vegan::vegdist(mat_genus[all_spec, ], method = "bray"))

# Kit contaminant share (KIT_CONTAMINANTS from 00_setup.R, as in 02_concordance.R).
contam <- rowSums(mat_genus[, intersect(KIT_CONTAMINANTS, colnames(mat_genus)), drop = FALSE])
V$contam_max <- pmax(contam[s_bal], contam[s_ts], contam[s_nasal])

# =========================================================================
# 1. weighted-statistic toolkit
# =========================================================================
#' Weighted quantile (type-1 style: smallest x whose cumulative weight
#' reaches p). With integer weights it equals the quantile of the replicated
#' data, which is what a bootstrap copy is.
wquant <- function(x, w, p = 0.5) {
  keep <- w > 0
  x <- x[keep]; w <- w[keep]
  o <- order(x); x <- x[o]; cw <- cumsum(w[o]) / sum(w)
  vapply(p, function(pp) {
    # Average the two middle values when the cumulative weight hits p exactly,
    # so the unweighted case reproduces stats::median().
    i <- which(cw >= pp - 1e-12)[1]
    if (abs(cw[i] - pp) < 1e-12 && i < length(x)) (x[i] + x[i + 1]) / 2 else x[i]
  }, numeric(1))
}
wmean <- function(x, w) sum(x * w) / sum(w)

#' Weighted Spearman: weighted mid-ranks, then weighted Pearson.
wrank <- function(x, w) {
  o <- order(x); xs <- x[o]; ws <- w[o]
  cw <- cumsum(ws)
  # mid-rank within ties
  grp <- cumsum(c(TRUE, diff(xs) != 0))
  lo <- tapply(cw - ws, grp, min); hi <- tapply(cw, grp, max)
  r <- ((lo + hi) / 2)[grp]
  out <- numeric(length(x)); out[o] <- r; out
}
wspearman <- function(x, y, w) {
  keep <- w > 0; x <- x[keep]; y <- y[keep]; w <- w[keep]
  rx <- wrank(x, w); ry <- wrank(y, w)
  mx <- wmean(rx, w); my <- wmean(ry, w)
  sum(w * (rx - mx) * (ry - my)) /
    sqrt(sum(w * (rx - mx)^2) * sum(w * (ry - my)^2))
}

#' Cohen's kappa from weighted categorical labels.
wkappa <- function(a, b, w) {
  lv <- union(unique(a), unique(b))
  tab <- stats::xtabs(w ~ factor(a, lv) + factor(b, lv))
  n <- sum(tab); po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  c(agreement = po, kappa = (po - pe) / (1 - pe))
}

# ---- bootstrap weights -------------------------------------------------
# W_pt: B x patients, counts of each patient in each resample.
set.seed(SEED_BOOT)
W_pt <- t(stats::rmultinom(B, size = length(patients),
                           prob = rep(1, length(patients))))
W_vis_all <- W_pt[, pidx, drop = FALSE]           # B x visits
w_equal   <- 1 / n_vis_pt[pidx]                    # equal weight per patient

#' Percentile CI from a bootstrap vector.
pci <- function(x, level = 0.95) {
  a <- (1 - level) / 2
  stats::quantile(x, c(a, 1 - a), na.rm = TRUE, names = FALSE)
}
#' Two-sided bootstrap P for H0: theta = 0 (proportion of resamples on the
#' far side of zero, doubled). Reported only where a P is useful for the
#' multiplicity families; the CI is the primary output.
pboot <- function(x) {
  x <- x[is.finite(x)]
  min(1, 2 * min(mean(x <= 0), mean(x >= 0)))
}

#' Run a weighted statistic on the point weights, the bootstrap weights and
#' (optionally) the equal-patient weights. `fn(w)` takes a visit-weight
#' vector over `idx` and returns a named numeric vector.
boot_stat <- function(fn, idx = seq_len(nV), equal = TRUE) {
  est <- fn(rep(1, length(idx)))
  bt  <- t(apply(W_vis_all[, idx, drop = FALSE], 1, fn))
  if (length(est) == 1) bt <- t(bt)
  if (is.null(dim(bt))) bt <- matrix(bt, ncol = length(est))
  colnames(bt) <- names(est)
  out <- tibble::tibble(
    statistic = names(est),
    estimate  = unname(est),
    ci_low    = apply(bt, 2, function(z) pci(z)[1]),
    ci_high   = apply(bt, 2, function(z) pci(z)[2]),
    p_boot    = apply(bt, 2, pboot)
  )
  if (equal) {
    we <- w_equal[idx]
    out$estimate_equal_weight <- unname(fn(we / mean(we)))
  }
  attr(out, "boot") <- bt
  out
}

# =========================================================================
# 2. reference distributions and AUC (items 1-2)
# =========================================================================
#' Index of all ordered between-patient visit pairs (i = BAL visit, j =
#' other-compartment visit), with flags for same batch and same time point.
grid <- expand.grid(i = seq_len(nV), j = seq_len(nV))
grid <- grid[pidx[grid$i] != pidx[grid$j], ]
grid$same_tp <- V$timepoint[grid$i] == V$timepoint[grid$j]
REFS_DEF <- c(all = "All between-patient pairs",
              batch = "Same sequencing batch",
              batch_tp = "Same batch and same time point")
#' Rows of `grid` admitted by a reference, for the specimens being paired.
#' Batch is read from the two specimens actually compared.
ref_rows_for <- function(ref, a_spec, b_spec) {
  sb <- spec_batch[a_spec[grid$i]] == spec_batch[b_spec[grid$j]]
  switch(ref, all = rep(TRUE, nrow(grid)), batch = sb, batch_tp = sb & grid$same_tp)
}

#' Precompute, for one comparison and one reference, everything the AUC and
#' the weighted between-patient median need, so that each bootstrap replicate
#' is a cumsum and a lookup.
prep_ref <- function(Dm, a_spec, b_spec, rows, within_idx = seq_len(nV)) {
  g <- grid[rows, ]
  g <- g[g$i %in% within_idx & g$j %in% within_idx, ]
  vals <- Dm[cbind(a_spec[g$i], b_spec[g$j])]
  o <- order(vals)
  within <- Dm[cbind(a_spec, b_spec)][within_idx]
  list(i = g$i[o], j = g$j[o], vals = vals[o],
       within = within, within_idx = within_idx,
       lo = findInterval(within, vals[o], left.open = TRUE),   # # pool < v
       hi = findInterval(within, vals[o]))                     # # pool <= v
}

#' AUC = P(within < between) + 0.5 P(tie), and the median of the between
#' pool, under visit weights w (length nV; zero outside the subset).
ref_stats <- function(P, w) {
  pw <- w[P$i] * w[P$j]
  C <- c(0, cumsum(pw)); tot <- C[length(C)]
  ww <- w[P$within_idx]
  greater <- tot - C[P$hi + 1]
  ties <- C[P$hi + 1] - C[P$lo + 1]
  auc <- sum(ww * (greater + 0.5 * ties)) / (sum(ww) * tot)
  # weighted median; when the cumulative weight hits one half exactly, the
  # next value is averaged in, as stats::median() does for an even count
  k <- which(C[-1] >= tot / 2 - 1e-9)[1]
  med_between <- if (abs(C[k + 1] - tot / 2) < 1e-9 && k < length(P$vals))
    (P$vals[k] + P$vals[k + 1]) / 2 else P$vals[k]
  c(auc = auc, med_between = med_between,
    med_within = wquant(P$within, ww), n_pairs = sum(pw > 0))
}

COMPS <- list(
  bal_ts    = list(a = s_bal, b = s_ts,    label = "BAL vs tracheal aspirate"),
  bal_nasal = list(a = s_bal, b = s_nasal, label = "BAL vs nasal swab")
)

#' The full reference analysis for a subset of visits and a distance matrix.
#' Returns one row per comparison x reference, with cluster-bootstrap CIs.
reference_analysis <- function(Dm, within_idx = seq_len(nV), refs = names(REFS_DEF),
                               boot = TRUE) {
  purrr::map_dfr(names(COMPS), function(cn) {
    cc <- COMPS[[cn]]
    purrr::map_dfr(refs, function(rn) {
      P <- prep_ref(Dm, cc$a, cc$b, ref_rows_for(rn, cc$a, cc$b), within_idx)
      fn <- function(wsub) {
        w <- numeric(nV); w[within_idx] <- wsub
        s <- ref_stats(P, w)
        c(med_within = s[["med_within"]], med_between = s[["med_between"]],
          diff = s[["med_between"]] - s[["med_within"]], auc = s[["auc"]])
      }
      est <- fn(rep(1, length(within_idx)))
      row <- tibble::tibble(
        comparison = cc$label, reference = REFS_DEF[[rn]],
        n_triplets = length(within_idx),
        n_patients = length(unique(pidx[within_idx])),
        n_between_pairs = length(P$vals),
        median_within = est[["med_within"]], median_between = est[["med_between"]],
        median_difference = est[["diff"]], auc = est[["auc"]]
      )
      if (boot) {
        bt <- t(apply(W_vis_all[, within_idx, drop = FALSE], 1, fn))
        row$median_within_ci  <- list(pci(bt[, "med_within"]))
        row$median_between_ci <- list(pci(bt[, "med_between"]))
        row$median_difference_ci <- list(pci(bt[, "diff"]))
        row$auc_ci <- list(pci(bt[, "auc"]))
        we <- w_equal[within_idx]; e2 <- fn(we / mean(we))
        row$auc_equal_weight <- e2[["auc"]]
        row$median_difference_equal_weight <- e2[["diff"]]
      }
      row
    })
  })
}

#' Flatten list-columns of CIs into _low/_high columns.
flatten_ci <- function(df) {
  for (nm in grep("_ci$", names(df), value = TRUE)) {
    base <- sub("_ci$", "", nm)
    df[[paste0(base, "_low")]]  <- vapply(df[[nm]], `[`, numeric(1), 1)
    df[[paste0(base, "_high")]] <- vapply(df[[nm]], `[`, numeric(1), 2)
    df[[nm]] <- NULL
  }
  df
}

message("Reference distributions (item 2) ...")
REF_MAIN <- reference_analysis(D_bc) |> flatten_ci()

# ---- permutation tests respecting batch and the longitudinal structure ----
# Statistic: median within-visit dissimilarity. Under H0 (no patient-specific
# association between compartments) the other-compartment profile can be
# exchanged between patients, provided the exchange respects:
#   (a) batch, so that the null does not mix batches the observed pairs never
#       mix; and
#   (b) the longitudinal coupling of a patient's visits.
# Scheme A (primary): whole patients are permuted within strata defined by
#   batch and the set of time points sampled, so patient k's BAL series is
#   paired with patient pi(k)'s complete series of the other compartment,
#   time point by time point. Patients alone in their stratum stay fixed and
#   contribute their observed value under every permutation (conservative).
# Scheme B: visits permuted within batch x time point.
# Scheme C: first triplet per patient, permuted within batch (independent
#   units; exchangeability holds without further assumptions).
pattern <- V |>
  dplyr::summarise(pattern = paste(sort(timepoint), collapse = ""),
                   batch_pt = dplyr::first(batch), .by = patient)
V$stratum_A <- paste(V$batch, pattern$pattern[match(V$patient, pattern$patient)])
strat_A_pt <- paste(pattern$batch_pt, pattern$pattern)
names(strat_A_pt) <- pattern$patient
# patients that straddle batches are put in a stratum of their own
straddle <- V |> dplyr::summarise(nb = dplyr::n_distinct(batch), .by = patient) |>
  dplyr::filter(nb > 1) |> dplyr::pull(patient)
strat_A_pt[as.character(straddle)] <- paste0("straddle_", straddle)

perm_test <- function(Dm, a, b, scheme, nperm = NPERM) {
  obs_vals <- Dm[cbind(a, b)]
  if (scheme == "C") {
    idx <- match(first_visit, V$visit_id)
    obs <- stats::median(obs_vals[idx])
    strata <- V$batch[idx]
    null <- replicate(nperm, {
      j <- idx
      for (s in unique(strata)) { k <- which(strata == s); j[k] <- idx[k][sample.int(length(k))] }
      stats::median(Dm[cbind(a[idx], b[j])])
    })
    n_inf <- length(idx)
  } else if (scheme == "B") {
    obs <- stats::median(obs_vals)
    strata <- paste(V$batch, V$timepoint)
    null <- replicate(nperm, {
      j <- seq_len(nV)
      for (s in unique(strata)) { k <- which(strata == s); j[k] <- k[sample.int(length(k))] }
      stats::median(Dm[cbind(a, b[j])])
    })
    n_inf <- nV
  } else {   # scheme A
    obs <- stats::median(obs_vals)
    pts <- names(strat_A_pt); st <- unname(strat_A_pt)
    vis_by_pt <- split(seq_len(nV), V$patient)
    null <- replicate(nperm, {
      map <- stats::setNames(pts, pts)
      for (s in unique(st)) { k <- pts[st == s]; if (length(k) > 1) map[k] <- k[sample.int(length(k))] }
      j <- integer(nV)
      for (p in pts) {
        vi <- vis_by_pt[[p]]; vj <- vis_by_pt[[map[[p]]]]
        j[vi] <- vj[match(V$timepoint[vi], V$timepoint[vj])]
      }
      stats::median(Dm[cbind(a, b[j])])
    })
    n_inf <- sum(V$patient %in% as.numeric(pts[st %in% st[duplicated(st)]]))
  }
  tibble::tibble(observed_median = obs, null_median = stats::median(null),
                 p_one_sided = (sum(null <= obs) + 1) / (nperm + 1),
                 n_triplets_informative = n_inf)
}

message("Permutation tests (item 2) ...")
SCHEMES <- c(A = "Patients permuted within batch x sampling pattern",
             B = "Visits permuted within batch x time point",
             C = "First triplet per patient, permuted within batch")
set.seed(SEED_PERM)
PERM <- purrr::map_dfr(names(COMPS), function(cn) {
  purrr::map_dfr(names(SCHEMES), function(sch) {
    dplyr::bind_cols(tibble::tibble(comparison = COMPS[[cn]]$label,
                                    scheme = SCHEMES[[sch]]),
                     perm_test(D_bc, COMPS[[cn]]$a, COMPS[[cn]]$b, sch))
  })
})
print(PERM)

# =========================================================================
# 3. paired difference dBC = BC(BAL,nasal) - BC(BAL,TA)  (item 3)
# =========================================================================
W <- tibble::tibble(
  visit_id  = V$visit_id, patient = V$patient, timepoint = V$timepoint,
  batch = V$batch,
  bal_ts    = D_bc[cbind(s_bal, s_ts)],
  bal_nasal = D_bc[cbind(s_bal, s_nasal)],
  ts_nasal  = D_bc[cbind(s_ts, s_nasal)]
) |>
  dplyr::mutate(delta = bal_nasal - bal_ts)

delta_fn <- function(w, d = W$delta) c(
  mean = wmean(d, w), median = wquant(d, w),
  q25 = wquant(d, w, 0.25), q75 = wquant(d, w, 0.75),
  prop_ts_closer = wmean(d > 0, w), prop_nasal_closer = wmean(d < 0, w),
  prop_tie = wmean(d == 0, w))
DELTA <- boot_stat(delta_fn)
DELTA_BOOT <- attr(DELTA, "boot")

# Mixed model: random intercept for patient.
m_delta <- lme4::lmer(delta ~ 1 + (1 | patient), data = W, REML = TRUE)
vc <- as.data.frame(lme4::VarCorr(m_delta))
prof_ci <- suppressMessages(stats::confint(m_delta, parm = "(Intercept)",
                                           method = "profile"))
#' Rebuild a resampled long data set: every drawn copy of a patient gets its
#' own id, so the random intercept sees copies as separate clusters.
resample_rows <- function(cnt, row_pt) {
  ids <- rep(seq_along(cnt), cnt)
  rows_by_pt <- split(seq_along(row_pt), factor(row_pt, levels = seq_along(cnt)))
  rows <- rows_by_pt[ids]
  list(rows = unlist(rows, use.names = FALSE),
       pid = rep(seq_along(ids), lengths(rows)))
}
lmm_boot <- apply(W_pt, 1, function(cnt) {
  r <- resample_rows(cnt, pidx)
  f <- suppressMessages(suppressWarnings(lme4::lmer(
    d ~ 1 + (1 | pid), data = data.frame(d = W$delta[r$rows], pid = r$pid), REML = TRUE)))
  lme4::fixef(f)[[1]]
})
DELTA_LMM <- tibble::tibble(
  model = "delta ~ 1 + (1 | patient), REML",
  n_triplets = nrow(W), n_patients = length(patients),
  intercept = lme4::fixef(m_delta)[[1]],
  ci_profile_low = prof_ci[1], ci_profile_high = prof_ci[2],
  ci_boot_low = pci(lmm_boot)[1], ci_boot_high = pci(lmm_boot)[2],
  sd_between_patient = vc$sdcor[vc$grp == "patient"],
  sd_within_patient = vc$sdcor[vc$grp == "Residual"],
  icc = vc$vcov[vc$grp == "patient"] / sum(vc$vcov),
  singular = lme4::isSingular(m_delta),
  converged = is.null(m_delta@optinfo$conv$lme4$messages)
)
print(DELTA_LMM)

# TOST, illustrative only: the margin is not pre-specified and not justified
# independently of the data, so it is reported for transparency and is NOT
# used to claim equivalence. Equivalence at alpha 0.05 <=> the 90% cluster
# bootstrap CI of the mean lies inside (-margin, +margin).
TOST <- purrr::map_dfr(c(0.025, 0.05, 0.10), function(mg) {
  ci90 <- pci(DELTA_BOOT[, "mean"], 0.90)
  tibble::tibble(margin = mg, mean_delta = DELTA$estimate[DELTA$statistic == "mean"],
                 ci90_low = ci90[1], ci90_high = ci90[2],
                 inside_margin = ci90[1] > -mg & ci90[2] < mg,
                 p_lower = mean(DELTA_BOOT[, "mean"] <= -mg),
                 p_upper = mean(DELTA_BOOT[, "mean"] >= mg))
})
print(TOST)

# =========================================================================
# 4. alpha diversity, dominant genus, within-visit BC: cluster CIs (item 1)
# =========================================================================
alpha_v <- function(spec) tibble::tibble(
  shannon = vegan::diversity(mat_genus[spec, ], "shannon"),
  richness = rowSums(mat_genus[spec, ] > 0),
  dominance = apply(mat_genus[spec, ], 1, max))
A_bal <- alpha_v(s_bal); A_ts <- alpha_v(s_ts); A_na <- alpha_v(s_nasal)

ALPHA <- purrr::map_dfr(c("shannon", "richness", "dominance"), function(m) {
  fn <- function(w) c(
    median_nasal = wquant(A_na[[m]], w), median_ts = wquant(A_ts[[m]], w),
    median_bal = wquant(A_bal[[m]], w),
    median_diff_bal_minus_ts = wquant(A_bal[[m]] - A_ts[[m]], w),
    median_diff_bal_minus_nasal = wquant(A_bal[[m]] - A_na[[m]], w))
  dplyr::bind_cols(tibble::tibble(metric = m), boot_stat(fn))
})

dom_name <- function(spec) colnames(mat_genus)[max.col(mat_genus[spec, ], "first")]
DOM <- list(bal = dom_name(s_bal), ts = dom_name(s_ts), nasal = dom_name(s_nasal))
DOMK <- boot_stat(function(w) {
  k1 <- wkappa(DOM$bal, DOM$ts, w); k2 <- wkappa(DOM$bal, DOM$nasal, w)
  c(agreement_ts = k1[["agreement"]], kappa_ts = k1[["kappa"]],
    agreement_nasal = k2[["agreement"]], kappa_nasal = k2[["kappa"]],
    kappa_ts_minus_nasal = k1[["kappa"]] - k2[["kappa"]])
})

WITHIN <- boot_stat(function(w) c(
  bal_ts = wquant(W$bal_ts, w), bal_nasal = wquant(W$bal_nasal, w),
  ts_nasal = wquant(W$ts_nasal, w)))

# =========================================================================
# 5. PERMANOVA and variance partition (item 4)
# =========================================================================
message("PERMANOVA (item 4) ...")
TM <- tibble::tibble(
  specimen = all_spec,
  visit_id = rep(V$visit_id, 3),
  patient  = factor(rep(V$patient, 3)),
  tissue_type = factor(rep(c("bal", "ts", "nasal"), each = nV),
                       levels = c("nasal", "ts", "bal"))
)
d_all <- stats::as.dist(D_bc[all_spec, all_spec])

permanova_set <- function(d, tm, label) {
  set.seed(SEED_PERM)
  pv <- vegan::adonis2(d ~ tissue_type, data = tm,
                       permutations = permute::how(blocks = factor(tm$visit_id),
                                                   nperm = NPERM_PM))
  set.seed(SEED_PERM)
  pp <- vegan::adonis2(d ~ tissue_type, data = tm,
                       permutations = permute::how(blocks = tm$patient,
                                                   nperm = NPERM_PM))
  bd <- vegan::betadisper(d, tm$tissue_type)
  set.seed(SEED_PERM)
  bdv <- vegan::permutest(bd, permutations = permute::how(blocks = factor(tm$visit_id),
                                                          nperm = NPERM_PM))
  tibble::tibble(
    analysis = label,
    n_specimens = nrow(tm), n_triplets = dplyr::n_distinct(tm$visit_id),
    n_patients = dplyr::n_distinct(tm$patient),
    r2_compartment = pv$R2[1], F_compartment = pv$F[1],
    p_blocked_visit = pv$`Pr(>F)`[1], p_blocked_patient = pp$`Pr(>F)`[1],
    dispersion_F = bdv$tab$F[1], p_dispersion_blocked_visit = bdv$tab$`Pr(>F)`[1],
    mean_dist_centroid_nasal = tapply(bd$distances, tm$tissue_type, mean)[["nasal"]],
    mean_dist_centroid_ts = tapply(bd$distances, tm$tissue_type, mean)[["ts"]],
    mean_dist_centroid_bal = tapply(bd$distances, tm$tissue_type, mean)[["bal"]]
  )
}

PERMANOVA <- permanova_set(d_all, TM, "All 264 triplets")

# Hierarchical partition. Sequential (type I) sums of squares in the order
# patient -> visit within patient -> compartment. The design is balanced
# within visit (each visit carries exactly one specimen of each compartment),
# so compartment is orthogonal to patient and visit and its SS does not
# depend on the order of entry; the patient / visit split does, and is
# reported in this order because visits are nested in patients. The residual
# is the visit x compartment interaction: compartment-specific deviation
# within a visit, i.e. the discordance itself.
PART <- vegan::adonis2(d_all ~ patient + factor(visit_id) + tissue_type,
                       data = TM, permutations = 0, by = "terms")
PARTITION <- tibble::tibble(
  component = c("Patient", "Visit within patient (time)", "Compartment",
                "Residual (visit x compartment)", "Total"),
  df = PART$Df, sum_of_squares = PART$SumOfSqs, r2 = PART$R2
)
# Check orthogonality: compartment SS entered first must be the same.
PART_REV <- vegan::adonis2(d_all ~ tissue_type + patient + factor(visit_id),
                           data = TM, permutations = 0, by = "terms")
stopifnot(abs(PART_REV$SumOfSqs[1] - PART$SumOfSqs[3]) < 1e-8)
print(PARTITION)

# =========================================================================
# 6. bacterial load, repeated-measures Bland-Altman (item 6)
# =========================================================================
message("Bacterial load (item 6) ...")
# All visits with BAL and tracheal aspirate both quantified, as in
# 02_concordance.R (not only the complete triplets), so the sample is the
# same 227 pairs. These include patients without a complete triplet, so the
# load analysis has its own patient resampling (same seed, B replicates).
LV <- meta |>
  dplyr::filter(tissue_type %in% c("bal", "ts")) |>
  dplyr::select(visit_id, patient = patient_ID, tissue_type, bacterial_load) |>
  tidyr::pivot_wider(names_from = tissue_type, values_from = bacterial_load) |>
  dplyr::rename(load_bal = bal, load_ts = ts) |>
  dplyr::filter(!is.na(load_bal), !is.na(load_ts)) |>
  dplyr::mutate(idx = match(visit_id, V$visit_id))
n_zero <- sum(LV$load_bal == 0 | LV$load_ts == 0)
LVp <- dplyr::filter(LV, load_bal > 0, load_ts > 0) |>
  dplyr::mutate(d = log10(load_ts) - log10(load_bal),
                m = (log10(load_ts) + log10(load_bal)) / 2)
load_patients <- sort(unique(LVp$patient))
lp <- match(LVp$patient, load_patients)
set.seed(SEED_BOOT + 2L)
W_load <- t(stats::rmultinom(B, size = length(load_patients),
                             prob = rep(1, length(load_patients))))
ba_fit <- function(dd, pid) {
  f <- suppressMessages(suppressWarnings(
    lme4::lmer(d ~ 1 + (1 | pid), data = data.frame(d = dd, pid = pid), REML = TRUE)))
  v <- as.data.frame(lme4::VarCorr(f))
  sb2 <- v$vcov[v$grp == "pid"]; sw2 <- v$vcov[v$grp == "Residual"]
  bias <- lme4::fixef(f)[[1]]; sd_tot <- sqrt(sb2 + sw2)
  c(bias = bias, sd_between = sqrt(sb2), sd_within = sqrt(sw2), sd_total = sd_tot,
    loa_low = bias - 1.96 * sd_tot, loa_high = bias + 1.96 * sd_tot)
}
BA_est <- ba_fit(LVp$d, LVp$patient)
ba_boot <- t(apply(W_load, 1, function(cnt) {
  r <- resample_rows(cnt, lp)
  ba_fit(LVp$d[r$rows], r$pid)
}))
m_ba <- lme4::lmer(d ~ 1 + (1 | patient), data = LVp, REML = TRUE)
m_prop <- lme4::lmer(d ~ I(m - mean(m)) + (1 | patient), data = LVp, REML = FALSE)
m_prop0 <- lme4::lmer(d ~ 1 + (1 | patient), data = LVp, REML = FALSE)
lrt_prop <- stats::anova(m_prop0, m_prop)
LVp$abs_res <- abs(stats::residuals(m_ba))
m_het <- lme4::lmer(abs_res ~ m + (1 | patient), data = LVp, REML = FALSE,
                    control = lme4::lmerControl(optimizer = "bobyqa"))
m_het0 <- lme4::lmer(abs_res ~ 1 + (1 | patient), data = LVp, REML = FALSE,
                     control = lme4::lmerControl(optimizer = "bobyqa"))
lrt_het <- stats::anova(m_het0, m_het)
sw_res <- stats::shapiro.test(stats::residuals(m_ba))
sw_re <- stats::shapiro.test(lme4::ranef(m_ba)$patient[, 1])

# Convergence is judged on optimiser messages other than the boundary
# (singular) note, which is reported separately.
conv_ok <- function(f) {
  msg <- f@optinfo$conv$lme4$messages
  is.null(msg) || all(grepl("singular", msg))
}
BLAND_ALTMAN <- tibble::tibble(
  method = "Mixed-model Bland-Altman, random intercept for patient (REML)",
  n_pairs = nrow(LVp), n_patients = dplyr::n_distinct(LVp$patient),
  n_excluded_zero = n_zero,
  bias = BA_est[["bias"]], bias_low = pci(ba_boot[, "bias"])[1],
  bias_high = pci(ba_boot[, "bias"])[2],
  fold_bias = 10^BA_est[["bias"]],
  sd_between = BA_est[["sd_between"]], sd_within = BA_est[["sd_within"]],
  sd_total = BA_est[["sd_total"]],
  loa_low = BA_est[["loa_low"]], loa_low_ci_low = pci(ba_boot[, "loa_low"])[1],
  loa_low_ci_high = pci(ba_boot[, "loa_low"])[2],
  loa_high = BA_est[["loa_high"]], loa_high_ci_low = pci(ba_boot[, "loa_high"])[1],
  loa_high_ci_high = pci(ba_boot[, "loa_high"])[2],
  proportional_bias_slope = lme4::fixef(m_prop)[[2]],
  proportional_bias_p = lrt_prop$`Pr(>Chisq)`[2],
  heteroscedasticity_slope = lme4::fixef(m_het)[[2]],
  heteroscedasticity_p = lrt_het$`Pr(>Chisq)`[2],
  shapiro_residual_p = sw_res$p.value, shapiro_random_effect_p = sw_re$p.value,
  conventional_bias = mean(LVp$d),
  conventional_loa_low = mean(LVp$d) - 1.96 * stats::sd(LVp$d),
  conventional_loa_high = mean(LVp$d) + 1.96 * stats::sd(LVp$d),
  converged_main = conv_ok(m_ba), converged_proportional = conv_ok(m_prop),
  converged_heteroscedasticity = conv_ok(m_het),
  singular_main = lme4::isSingular(m_ba),
  singular_heteroscedasticity = lme4::isSingular(m_het)
)
print(t(BLAND_ALTMAN))

# Rank statistics with cluster CIs, on the same pairs and resamples.
rank_fn <- function(w) c(
  median_ratio_ts_over_bal = wquant(LVp$load_ts / LVp$load_bal, w),
  spearman_rho = wspearman(log10(LVp$load_bal), log10(LVp$load_ts), w))
lr_est <- rank_fn(rep(1, nrow(LVp)))
lr_bt <- t(apply(W_load[, lp, drop = FALSE], 1, rank_fn))
LOAD_RANK <- tibble::tibble(statistic = names(lr_est), estimate = unname(lr_est),
                            ci_low = apply(lr_bt, 2, function(z) pci(z)[1]),
                            ci_high = apply(lr_bt, 2, function(z) pci(z)[2]),
                            estimate_equal_weight = unname(rank_fn(1 / tabulate(lp)[lp])))

# Zero-value sensitivity. The dataset documents no limit of detection for the
# 16S assay, so the two zeros are set to half the smallest positive BAL value,
# a conventional stand-in; reported as a range check, not as an estimate.
LV0 <- LV |>
  dplyr::mutate(load_bal = ifelse(load_bal == 0, min(load_bal[load_bal > 0]) / 2, load_bal),
                load_ts  = ifelse(load_ts == 0, min(load_ts[load_ts > 0]) / 2, load_ts),
                d = log10(load_ts) - log10(load_bal))
BA_ZERO <- ba_fit(LV0$d, LV0$patient)

# =========================================================================
# 7. detection of potentially pathogenic genera (items 7, 9)
# =========================================================================
message("Detection of potentially pathogenic genera (items 7, 9) ...")
# The genus set is fixed at the genera analysed in the primary analysis
# (positive in >= 5 BAL triplets at 1%), so thresholds can be compared.
GENERA <- c("Acinetobacter", "Enterococcus", "Haemophilus", "Moraxella",
            "Pseudomonas", "Staphylococcus", "Streptococcus")
THRESHOLDS <- c(0.5, 1, 2, 5)

det_metrics <- function(ref, tst, w) {
  tp <- sum(w * (ref & tst)); fn <- sum(w * (ref & !tst))
  fp <- sum(w * (!ref & tst)); tn <- sum(w * (!ref & !tst))
  n <- tp + fn + fp + tn
  se <- if (tp + fn > 0) tp / (tp + fn) else NA
  sp <- if (tn + fp > 0) tn / (tn + fp) else NA
  po <- (tp + tn) / n
  pe <- ((tp + fn) * (tp + fp) + (tn + fp) * (tn + fn)) / n^2
  c(sensitivity = se, specificity = sp,
    ppv = if (tp + fp > 0) tp / (tp + fp) else NA,
    npv = if (tn + fn > 0) tn / (tn + fn) else NA,
    balanced_accuracy = (se + sp) / 2,
    kappa = if (pe < 1) (po - pe) / (1 - pe) else NA)
}

DETECTION <- purrr::map_dfr(THRESHOLDS, function(th) {
  purrr::map_dfr(GENERA, function(g) {
    ref <- mat_genus[s_bal, g] >= th
    ts  <- mat_genus[s_ts, g] >= th
    na  <- mat_genus[s_nasal, g] >= th
    fn <- function(w) {
      a <- det_metrics(ref, ts, w); b <- det_metrics(ref, na, w)
      c(stats::setNames(a, paste0(names(a), "_ts")),
        stats::setNames(b, paste0(names(b), "_nasal")),
        stats::setNames(a - b, paste0(names(a), "_diff")))
    }
    bs <- boot_stat(fn, equal = FALSE)
    bs$threshold_pct <- th; bs$genus <- g
    bs$n_bal_positive <- sum(ref)
    bs$n_patients_bal_positive <- length(unique(V$patient[ref]))
    bs$positivity_bal <- mean(ref); bs$positivity_ts <- mean(ts)
    bs$positivity_nasal <- mean(na)
    bs
  })
}) |>
  dplyr::mutate(
    specimen = dplyr::case_when(grepl("_ts$", statistic) ~ "Tracheal aspirate",
                                grepl("_nasal$", statistic) ~ "Nasal swab",
                                TRUE ~ "Difference (TA - nasal)"),
    metric = sub("_(ts|nasal|diff)$", "", statistic),
    sparse = n_bal_positive < 5 | is.na(estimate)
  ) |>
  dplyr::select(threshold_pct, genus, n_bal_positive, n_patients_bal_positive,
                positivity_bal, positivity_ts, positivity_nasal, specimen, metric,
                estimate, ci_low, ci_high, p_boot, sparse)

# Multiplicity: the paired TA-minus-nasal differences at the primary 1%
# threshold form one family (7 genera x 3 metrics); Benjamini-Hochberg.
DETECTION <- DETECTION |>
  dplyr::mutate(family = ifelse(specimen == "Difference (TA - nasal)" &
                                  threshold_pct == 1 &
                                  metric %in% c("sensitivity", "specificity",
                                                "balanced_accuracy"),
                                "F4", NA_character_))
f4 <- which(DETECTION$family %in% "F4")
DETECTION$p_bh <- NA_real_
DETECTION$p_bh[f4] <- stats::p.adjust(DETECTION$p_boot[f4], "BH")

# =========================================================================
# 8. subset analyses (items 8, 10): first triplet, contamination, low biomass
# =========================================================================
message("Subset sensitivity analyses (items 8, 10) ...")
subset_core <- function(idx, label) {
  ref <- reference_analysis(D_bc, within_idx = idx, refs = "batch") |> flatten_ci()
  dl <- boot_stat(function(w) c(
    mean_delta = wmean(W$delta[idx], w), median_delta = wquant(W$delta[idx], w),
    prop_ts_closer = wmean(W$delta[idx] > 0, w)), idx = idx, equal = FALSE)
  tibble::tibble(
    analysis = label, n_triplets = length(idx),
    n_patients = length(unique(V$patient[idx])),
    bc_bal_ts_median = stats::median(W$bal_ts[idx]),
    bc_bal_nasal_median = stats::median(W$bal_nasal[idx]),
    bc_ts_nasal_median = stats::median(W$ts_nasal[idx]),
    auc_ts = ref$auc[1], auc_ts_low = ref$auc_low[1], auc_ts_high = ref$auc_high[1],
    auc_nasal = ref$auc[2], auc_nasal_low = ref$auc_low[2], auc_nasal_high = ref$auc_high[2],
    median_between_ts = ref$median_between[1],
    mean_delta = dl$estimate[1], mean_delta_low = dl$ci_low[1], mean_delta_high = dl$ci_high[1],
    median_delta = dl$estimate[2],
    prop_ts_closer = dl$estimate[3]
  )
}

idx_all <- seq_len(nV)
idx_first <- match(first_visit, V$visit_id)
load_q1 <- stats::quantile(V$load_bal[V$load_bal > 0], 0.25, na.rm = TRUE)
SUBSETS <- dplyr::bind_rows(
  subset_core(idx_all, "All triplets (primary)"),
  subset_core(idx_first, "First triplet per patient"),
  subset_core(which(V$contam_max <= 25), "Excluding triplets with any specimen >25% contaminant genera"),
  subset_core(which(V$contam_max <= 10), "Excluding triplets with any specimen >10% contaminant genera"),
  subset_core(which(V$contam_max <= 5),  "Excluding triplets with any specimen >5% contaminant genera"),
  subset_core(which(!is.na(V$load_bal) & V$load_bal > load_q1),
              sprintf("Excluding BAL in the lowest load quartile (<= %s copies/uL) or unquantified",
                      format(round(load_q1), big.mark = ",")))
)
print(SUBSETS)

# First triplet: the remaining secondary analyses.
fi <- idx_first
f_alpha <- purrr::map_dfr(c("shannon", "richness", "dominance"), function(m) {
  mm <- cbind(A_na[[m]][fi], A_ts[[m]][fi], A_bal[[m]][fi])
  tibble::tibble(metric = m, friedman_p = stats::friedman.test(mm)$p.value,
                 median_nasal = stats::median(mm[, 1]), median_ts = stats::median(mm[, 2]),
                 median_bal = stats::median(mm[, 3]))
})
tm_f <- TM[TM$visit_id %in% V$visit_id[fi], ]
pm_first <- permanova_set(stats::as.dist(D_bc[tm_f$specimen, tm_f$specimen]), tm_f,
                          "First triplet per patient")
k_f_ts <- wkappa(DOM$bal[fi], DOM$ts[fi], rep(1, length(fi)))
k_f_na <- wkappa(DOM$bal[fi], DOM$nasal[fi], rep(1, length(fi)))
lf <- LVp[LVp$visit_id %in% V$visit_id[fi], ]
det_first <- purrr::map_dfr(GENERA, function(g) {
  ref <- mat_genus[s_bal[fi], g] >= 1
  dplyr::bind_rows(
    c(genus = g, specimen = "Tracheal aspirate", n_bal_positive = sum(ref),
      det_metrics(ref, mat_genus[s_ts[fi], g] >= 1, rep(1, length(fi)))),
    c(genus = g, specimen = "Nasal swab", n_bal_positive = sum(ref),
      det_metrics(ref, mat_genus[s_nasal[fi], g] >= 1, rep(1, length(fi)))))
}) |> dplyr::mutate(dplyr::across(-c(genus, specimen), as.numeric))
FIRST <- list(
  alpha = f_alpha, permanova = pm_first,
  dominant = tibble::tibble(comparison = c("BAL vs tracheal aspirate", "BAL vs nasal swab"),
                            n = length(fi),
                            agreement = c(k_f_ts[["agreement"]], k_f_na[["agreement"]]),
                            kappa = c(k_f_ts[["kappa"]], k_f_na[["kappa"]])),
  load = tibble::tibble(n_pairs = nrow(lf),
                        median_ratio = stats::median(lf$load_ts / lf$load_bal),
                        spearman_rho = stats::cor(log10(lf$load_bal), log10(lf$load_ts),
                                                  method = "spearman"),
                        bias = mean(lf$d), sd = stats::sd(lf$d)),
  detection = det_first
)

# =========================================================================
# 9. compositional sensitivity (item 11)
# =========================================================================
message("Compositional sensitivity (item 11) ...")
P <- mat_genus[all_spec, ] / 100
P <- P[, colSums(P) > 0]
min_nz <- min(P[P > 0])
clr_dist <- function(M) {
  L <- log(M); clr <- L - rowMeans(L)
  as.matrix(stats::dist(clr))
}
replace_simple <- function(delta) { M <- P; M[M == 0] <- delta; M / rowSums(M) }
#' Multiplicative replacement (Martin-Fernandez et al. 2003): zeros become
#' delta, non-zeros are shrunk by (1 - sum of deltas) so their ratios are
#' preserved exactly. No detection limit is distributed, so delta is 0.65 x
#' the smallest non-zero proportion in the table, the usual choice; a
#' per-specimen limit is not usable here because specimens with hundreds of
#' absent genera would receive a total imputed mass above 1.
replace_mult <- function(delta = 0.65 * min_nz) {
  t(apply(P, 1, function(x) {
    z <- x == 0; x[z] <- delta; x[!z] <- x[!z] * (1 - sum(z) * delta); x
  }))
}
AIT <- list(
  "Pseudocount half the smallest non-zero proportion (original)" = clr_dist(replace_simple(min_nz / 2)),
  "Pseudocount equal to the smallest non-zero proportion" = clr_dist(replace_simple(min_nz)),
  "Pseudocount 1e-5 (0.001%)" = clr_dist(replace_simple(1e-5)),
  "Pseudocount 1e-4 (0.01%)" = clr_dist(replace_simple(1e-4)),
  "Multiplicative replacement, delta 0.65 x smallest non-zero proportion" = clr_dist(replace_mult()),
  "Robust Aitchison (rCLR on non-zero parts)" =
    as.matrix(vegan::vegdist(mat_genus[all_spec, ], method = "robust.aitchison"))
)
COMPOSITIONAL <- purrr::imap_dfr(AIT, function(Dm, lbl) {
  dimnames(Dm) <- list(all_spec, all_spec)
  ref <- reference_analysis(Dm, refs = "batch") |> flatten_ci()
  wt <- Dm[cbind(s_bal, s_ts)]; wn <- Dm[cbind(s_bal, s_nasal)]
  dl <- boot_stat(function(w) c(mean_delta = wmean(wn - wt, w),
                                prop_ts_closer = wmean(wn > wt, w)), equal = FALSE)
  set.seed(SEED_PERM)
  pv <- vegan::adonis2(stats::as.dist(Dm) ~ tissue_type, data = TM,
                       permutations = permute::how(blocks = factor(TM$visit_id),
                                                   nperm = NPERM_PM))
  tibble::tibble(
    zero_handling = lbl,
    median_within_ts = ref$median_within[1], median_between_ts = ref$median_between[1],
    auc_ts = ref$auc[1], auc_ts_low = ref$auc_low[1], auc_ts_high = ref$auc_high[1],
    auc_nasal = ref$auc[2], auc_nasal_low = ref$auc_low[2], auc_nasal_high = ref$auc_high[2],
    mean_delta = dl$estimate[1], mean_delta_low = dl$ci_low[1], mean_delta_high = dl$ci_high[1],
    prop_ts_closer = dl$estimate[2],
    permanova_r2 = pv$R2[1], permanova_p_blocked_visit = pv$`Pr(>F)`[1]
  )
})
print(COMPOSITIONAL)

# =========================================================================
# 10. multiplicity families for the secondary endpoints (item 15)
# =========================================================================
# F2 (secondary, Holm): alpha-diversity Friedman tests (3), PERMANOVA blocked
# within visit (1), dominant-genus kappa TA - nasal (1), bacterial load
# signed-rank test (1).
alpha_fried <- purrr::map_dbl(c("shannon", "richness", "dominance"), function(m)
  stats::friedman.test(cbind(A_na[[m]], A_ts[[m]], A_bal[[m]]))$p.value)
p_load <- stats::wilcox.test(LVp$load_bal, LVp$load_ts, paired = TRUE, exact = FALSE)$p.value
F2 <- tibble::tibble(
  family = "F2 secondary endpoints",
  test = c("Friedman, Shannon", "Friedman, observed genera", "Friedman, dominance",
           "PERMANOVA compartment, blocked within visit",
           "Dominant-genus kappa, TA minus nasal (cluster bootstrap)",
           "Bacterial load BAL vs TA, Wilcoxon signed-rank"),
  p = c(alpha_fried, PERMANOVA$p_blocked_visit,
        DOMK$p_boot[DOMK$statistic == "kappa_ts_minus_nasal"], p_load)
) |> dplyr::mutate(p_holm = stats::p.adjust(p, "holm"))
print(F2)

# =========================================================================
# 11. write out
# =========================================================================
message("Writing revision tables:")
REF_MAIN_OUT <- REF_MAIN |> dplyr::relocate(comparison, reference)
save_rev(REF_MAIN_OUT, "R01_reference_distributions")
save_rev(PERM, "R02_permutation_tests")
save_rev(DELTA |> dplyr::mutate(variable = "dBC = BC(BAL,nasal) - BC(BAL,TA)", .before = 1),
         "R03_delta_summary")
save_rev(DELTA_LMM, "R04_delta_mixed_model")
save_rev(TOST, "R05_delta_tost_illustrative")
save_rev(ALPHA, "R06_alpha_cluster_ci")
save_rev(DOMK, "R07_dominant_genus_cluster_ci")
save_rev(WITHIN, "R08_within_visit_bc_cluster_ci")
save_rev(dplyr::bind_rows(PERMANOVA, pm_first), "R09_permanova")
save_rev(PARTITION, "R10_variance_partition")
save_rev(BLAND_ALTMAN, "R11_bland_altman_mixed")
save_rev(LOAD_RANK, "R12_load_rank_cluster_ci")
save_rev(tibble::tibble(analysis = c("Zeros excluded (primary)", "Zeros set to half the minimum positive"),
                        n_pairs = c(nrow(LVp), nrow(LV0)),
                        bias = c(BA_est[["bias"]], BA_ZERO[["bias"]]),
                        loa_low = c(BA_est[["loa_low"]], BA_ZERO[["loa_low"]]),
                        loa_high = c(BA_est[["loa_high"]], BA_ZERO[["loa_high"]])),
         "R13_load_zero_sensitivity")
save_rev(DETECTION, "R14_detection_thresholds")
save_rev(SUBSETS, "R15_subset_sensitivity")
save_rev(FIRST$alpha, "R16a_first_triplet_alpha")
save_rev(FIRST$dominant, "R16b_first_triplet_dominant")
save_rev(FIRST$load, "R16c_first_triplet_load")
save_rev(FIRST$detection, "R16d_first_triplet_detection")
save_rev(COMPOSITIONAL, "R17_compositional_sensitivity")
save_rev(F2, "R18_multiplicity_secondary")

saveRDS(list(V = V, W = W, LVp = LVp, REF_MAIN = REF_MAIN, DELTA = DELTA,
             DELTA_BOOT = DELTA_BOOT, DELTA_LMM = DELTA_LMM, PERM = PERM,
             PERMANOVA = PERMANOVA, PARTITION = PARTITION,
             BLAND_ALTMAN = BLAND_ALTMAN, LOAD_RANK = LOAD_RANK,
             DETECTION = DETECTION, SUBSETS = SUBSETS, FIRST = FIRST,
             COMPOSITIONAL = COMPOSITIONAL, DOMK = DOMK, ALPHA = ALPHA,
             WITHIN = WITHIN, F2 = F2, TOST = TOST, first_visit = first_visit,
             s_bal = s_bal, s_ts = s_ts, s_nasal = s_nasal, D_bc = D_bc,
             grid = grid, load_q1 = load_q1),
        file.path(REV, "revision_objects.rds"))

# Reproducibility record (item 16).
writeLines(c(
  paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("Seeds: bootstrap", SEED_BOOT, "; permutations", SEED_PERM),
  paste("Bootstrap replicates:", B, "; permutations (median):", NPERM,
        "; permutations (PERMANOVA/PERMDISP):", NPERM_PM),
  paste("Mixed models converged (dBC; BA main, proportional, heteroscedasticity):", DELTA_LMM$converged, BLAND_ALTMAN$converged_main, BLAND_ALTMAN$converged_proportional, BLAND_ALTMAN$converged_heteroscedasticity),
  paste("Mixed model dBC singular fit:", DELTA_LMM$singular),
  paste("Elapsed:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min"),
  "", utils::capture.output(utils::sessionInfo())),
  file.path(REV, "session_info_07.txt"))
message("\n07_revision complete in ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min.")
