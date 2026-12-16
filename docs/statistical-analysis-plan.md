# Study 1 — Statistical Analysis Plan

**Date:** 2026-12-14. Second version; it supersedes an earlier plan of 2026-12-13 whose analyses
are implemented in `R/02_concordance.R` and `R/05_sensitivity.R` and are
reported as complementary analyses.

**Status: written after the results of the earlier analyses had been seen.** Nothing below was
specified before the data were examined, except where marked **[v1]**, and the manuscript
describes every analysis as post hoc. This document is deposited unaltered so that the sequence
is on the record; it is not a preregistration and must not be cited as one.

---

## 1. Why a version 2

Version 1 treated the 264 complete triplets as independent units in several places, although they
come from 127 patients (1 to 5 triplets each). It also compared within-visit dissimilarity against a
between-patient pool that mixed three sequencing batches, reported a post hoc power calculation, and
did not quantify the head-to-head comparison of tracheal aspirate and nasal swab beyond a test of
the proportion of visits. Version 2 changes the unit of inference to the patient, controls batch in
the reference distribution, and adds sensitivity and exploratory analyses.

## 2. Unit of inference and the cluster bootstrap

- All 264 triplets are kept in the primary analysis; the **patient** is the independent unit.
- **Patient-level cluster bootstrap**, B = 5000, seed 20261213: patients are drawn with replacement
  and each drawn patient brings all of their triplets. Implemented as visit weights equal to the
  number of draws of the patient, so every statistic is computed as a weighted statistic and all
  analyses share the same 5000 resamples. 95% CIs are percentiles.
- In between-patient reference distributions a pair (i, j) carries weight w_i × w_j and
  same-patient pairs are never formed, so two copies of one patient are never treated as two
  patients.
- Applied to: alpha diversity, within-visit Bray-Curtis, between-patient medians, AUC, ΔBC, Cohen
  kappa, Spearman rho, median load ratio, sensitivity, specificity, PPV, NPV, balanced accuracy.
- **Equal-weight sensitivity analysis:** each patient weighted 1/(number of triplets), so that
  patients ventilated longer do not dominate.
- Bacterial load uses all 227 BAL–TA pairs (as in v1), which include patients without a complete
  triplet; it has its own patient resampling (B = 5000, seed 20261215).

## 3. Endpoint hierarchy

| Level | Endpoint | Analysis |
|---|---|---|
| **Primary** | Concordance BAL–tracheal aspirate | Within-visit Bray-Curtis against the **same-batch** between-patient reference: median difference and AUC (ties 0.5), cluster CIs; permutation test, scheme A |
| **Key secondary** | TA versus nasal swab | ΔBC = BC(BAL, nasal) − BC(BAL, TA): mean, median, IQR, proportions (TA closer, nasal closer, ties) with cluster CIs; linear mixed model ΔBC ~ 1 + (1 \| patient) |
| Secondary (family F2, Holm) | Alpha diversity (3 Friedman tests) **[v1]**; PERMANOVA compartment blocked within visit; dominant-genus kappa TA − nasal; bacterial load BAL vs TA | see §5–7 |
| Secondary (family F4, BH) | Detection of potentially pathogenic genera: paired TA − nasal differences in sensitivity, specificity, balanced accuracy, 1% threshold, 7 genera | §8 |
| Sensitivity (no P-value adjustment; consistency is the criterion) | Reference distributions all-pairs and same batch + time point; first triplet per patient; equal-weight; contamination 25/10/5%; low-load BAL quartile; abundance thresholds 0.5/2/5%; Aitchison zero handling; relabelled visits **[v1]**; Aitchison distance **[v1]** | §9 |
| Exploratory (family F5, BH) | BAL load and dissimilarity; time course; peri-VAP visits | §10 |

No multiplicity adjustment is applied to the primary endpoint (one test). Within each family the
adjustment named is applied and both raw and adjusted P are reported. Effect sizes with cluster CIs
are the main output throughout; P values are secondary.

## 4. Reference distributions and permutation tests (primary)

Three references, each the set of ordered pairs (BAL of visit i, index specimen of visit j) with
i and j from different patients:

1. **All pairs** (v1 reference, 68,968 per comparison) — sensitivity.
2. **Same sequencing batch** — **primary**. Batch is read from the two specimens compared. One
   triplet (P226_T4) has its nasal swab in a different batch from its BAL and TA; this is
   reported, and the v1 statement that every within-visit comparison is within batch is corrected
   to 263 of 264.
3. **Same batch and same time point** — sensitivity.

For each: median within, median between, their difference, and AUC = P(within < between) + 0.5 ×
P(tie), all with cluster CIs.

Permutation tests of the within-visit median (9999 permutations, seed 20261214, one-sided):

- **A (primary):** whole patients permuted within strata of batch × set of sampled time points, so
  that a patient's BAL series is paired with another patient's complete index series, time point by
  time point. Respects batch and the longitudinal coupling of visits. Patients alone in a stratum
  stay fixed (conservative).
- **B:** visits permuted within batch × time point.
- **C:** first triplet per patient, permuted within batch (independent units).

The v1 test (resampling single distances from the pooled reference) is retained only in the v1
tables.

## 5. Head-to-head TA versus nasal swab

As in §3. **No equivalence claim.** A TOST at margins ±0.025, ±0.05, ±0.10 is computed from the 90%
cluster CI and reported as illustrative only, because no margin was justified before the data were
seen. The conclusion is limited to "no demonstrated superiority of the tracheal aspirate".

## 6. PERMANOVA and variance partition

- **Primary:** compartment, permutations restricted within **visit** (triplet), 999 permutations.
- v1 model with permutations restricted within patient reported for comparison **[v1]**.
- First triplet per patient as a check on residual longitudinal dependence.
- **Hierarchical partition** by sequential (type I) sums of squares in the order patient → visit
  within patient → compartment, residual = visit × compartment. Because each visit holds exactly one
  specimen per compartment, compartment is orthogonal to patient and visit and its SS is
  order-invariant (checked in code); the patient/visit split depends on order and is reported in
  the nesting order.
- PERMDISP with permutations blocked within visit.

## 7. Bacterial load

- d = log10(TA) − log10(BAL) per visit; **mixed-model Bland-Altman**: d ~ 1 + (1 | patient), REML.
  Bias = intercept; LoA = bias ± 1.96 √(σ²_between + σ²_within); cluster CIs for bias and LoA.
- Proportional bias: d ~ centred mean + (1 | patient), likelihood-ratio test.
- Heteroscedasticity: |residual| ~ mean + (1 | patient), likelihood-ratio test.
- Distributional checks: Shapiro-Wilk on residuals and random effects.
- Interpretation: 16S copies per µL in BAL are diluted by the lavage; the ratio is not an estimate
  of in vivo biomass difference.
- Two BAL zeros: excluded (no detection limit is distributed); sensitivity with zeros set to half
  the smallest positive value.

## 8. Detection of potentially pathogenic genera

- Framed as **BAL-referenced detection of potentially pathogenic bacterial genera**; BAL is the
  microbiological reference, not a diagnostic gold standard for VAP.
- Genus set fixed at the 7 genera of v1 (≥5 BAL-positive triplets at 1%).
- Sensitivity, specificity, PPV, NPV, balanced accuracy, Cohen kappa, with cluster CIs; paired TA −
  nasal differences with cluster CIs.
- Thresholds 0.5, 1 (primary), 2, 5% relative abundance; number of BAL positives and of
  contributing patients reported; estimates with <5 BAL positives flagged.

## 9. Sensitivity analyses

- First complete triplet per patient (n = 127): alpha diversity, Bray-Curtis, same-batch AUC,
  PERMANOVA, dominant genus, load, detection.
- Contamination: exclude triplets where any specimen has >25%, >10%, >5% of reads from the 18
  recognised kit-contaminant genera present.
- Low biomass: exclude triplets whose BAL falls in the lowest load quartile or is unquantified.
- Aitchison distance under six zero treatments: half-minimum pseudocount **[v1]**, minimum,
  1e-5, 1e-4, multiplicative replacement (δ = 0.65 × smallest non-zero proportion), robust
  Aitchison (rCLR).

## 10. Exploratory analyses

- **Load:** BC(BAL, TA) and BC(BAL, nasal) ~ log10 BAL load + (1 | patient); natural spline (3 df)
  against linear by LRT; ordered beta mixed model (outcome in [0, 1] with exact 1s); joint model
  with type × load interaction.
- **Time:** BC ~ type × time point (1, 2, 3, 4+) + (1 | patient) + (1 | visit). Sampling day from
  recorded dates checked against the protocol schedule (days 0, 3, 5, 7). Informative dropout: first
  triplet compared between patients with one versus later triplets; time model repeated in patients
  sampled at T1 and T2.
- **VAP:** visit-level status from sampling date relative to VAP diagnosis date — no VAP, pre-VAP,
  peri-VAP (±2 days; sensitivity ±1, ±3), post-VAP. BC ~ type × status + time point + random
  intercepts; adjusted for SOFA at the visit and antibiotics in the first 24 h. Dominant-genus
  agreement by binomial GLMM; load difference by LMM. Patient-level "ever VAP" is not used.
  Later antibiotic exposure fields (day 5, day 7) are all or almost all zero and are not usable.

## 11. Removed from version 1

- **Post hoc power analysis** (manuscript and Supplementary Methods). The sample size was fixed by
  the dataset; precision is conveyed by cluster-bootstrap CIs.
- Wilson CIs for detection metrics (replaced by cluster bootstrap CIs).
- Conventional Bland-Altman as the primary agreement analysis (kept as a comparison column).

## 12. Reproducibility

`R/07_revision.R` (items 1–11) and `R/08_revision_exploratory.R` (items 12–14); outputs in
`output/tables/revision/`, with `session_info_07.txt` and `session_info_08.txt` recording seeds,
replicate counts, convergence and singular fits, R and package versions. Original files in
`data-raw/` are never modified.
