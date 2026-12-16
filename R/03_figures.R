# 03_figures.R -----------------------------------------------------------
# Study 1 (H1) figures: concordance between respiratory compartments.
#
# Publication-ready output. Conventions:
#   - no title inside the image: the legend is typeset in the manuscript;
#     Panel tags A, B, C in bold;
#   - 8-9 pt text, journal column widths (90 / 140 / 190 mm), 600 dpi;
#   - one fixed colour per compartment across the paper (PAL_COMPARTMENT),
#     always paired with a distinct point shape, so nothing rests on colour;
#   - the raw observations are shown wherever they fit (points under the
#     summaries), summaries are drawn on top;
#   - no dual axes, recessive grid, direct labels instead of legends where
#     there is room.
#
# Revised (SAP v2, 2026-12-14): Figure 2 reports the visit-blocked PERMANOVA
# and the hierarchical partition, Figure 3 uses the same-batch reference and
# gains panel D (paired difference), Figure 4 the repeated-measures
# Bland-Altman, Figure 5 cluster-bootstrap CIs. Figures S2-S3 are new.
# Numbering follows the order of citation in the manuscript: the ordination
# (Figure 2) is cited before the dissimilarity figure (Figure 3).
#
# Run after 02_concordance.R, 07_revision.R and 08_revision_exploratory.R.

source("R/00_setup.R")

theme_set(theme_journal())

# ggplot_build() below (ellipse limits for Figure 2) opens a graphics device;
# in a non-interactive run that would leave an empty Rplots.pdf in the
# project root. A null device avoids it; save_figure() uses its own device.
if (!interactive()) grDevices::pdf(NULL)

RES <- readRDS(file.path(PATHS$tables, "concordance_results.rds"))
OBJ <- readRDS(file.path(PATHS$tables, "concordance_objects.rds"))
REVO <- readRDS(file.path(PATHS$tables, "revision", "revision_objects.rds"))
EXPO <- readRDS(file.path(PATHS$tables, "revision", "exploratory_objects.rds"))
fmt_ci <- function(est, lo, hi, d = 3) sprintf(paste0("%.", d, "f (%.", d, "f–%.", d, "f)"), est, lo, hi)

COMP_AXIS  <- c(nasal = "Nasal\nswab", ts = "Tracheal\naspirate", bal = "BAL")
COMP_LEG   <- c(nasal = "Nasal swab", ts = "Tracheal aspirate", bal = "BAL")
COMP_SHAPE <- c(nasal = 21, ts = 24, bal = 22)     # fillable: ring + fill
COMP_SHAPE_SOLID <- c(nasal = 16, ts = 17, bal = 15)

# Lighter tint of a hex colour, for fills that sit under points.
tint <- function(hex, amount = 0.75) {
  m <- grDevices::col2rgb(hex) / 255
  grDevices::rgb(t(m + (1 - m) * amount))
}
PAL_TINT <- vapply(PAL_COMPARTMENT, tint, character(1))

# Shared panel-tag theme for every patchwork.
tags <- function(levels = "A")
  patchwork::plot_annotation(tag_levels = levels, theme = theme_journal())

# =========================================================================
# Figure 1 - Alpha diversity by compartment
# Job: compare three paired groups on three metrics.
# Form: violin (shape of the distribution) + every triplet as a point +
# narrow box (median, IQR). One panel per metric, own y axis.
# =========================================================================
alpha_trip <- OBJ$alpha |>
  dplyr::filter(visit_id %in% OBJ$triplets) |>
  dplyr::mutate(tissue_type = factor(tissue_type, levels = names(COMPARTMENTS)))

alpha_panel <- function(var, ylab) {
  df <- alpha_trip |> dplyr::mutate(value = .data[[var]])
  set.seed(SEED)
  ggplot(df, aes(tissue_type, value)) +
    geom_violin(aes(fill = tissue_type), colour = NA, width = 0.9,
                scale = "width", alpha = 0.55) +
    geom_jitter(aes(colour = tissue_type), width = 0.13, height = 0,
                size = 0.5, alpha = 0.5, stroke = 0) +
    geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white",
                 colour = INK[["primary"]], linewidth = 0.35,
                 median.linewidth = 0.8) +
    scale_fill_manual(values = PAL_COMPARTMENT, guide = "none") +
    scale_colour_manual(values = PAL_COMPARTMENT, guide = "none") +
    scale_x_discrete(labels = COMP_AXIS) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.05))) +
    labs(x = NULL, y = ylab)
}

fp <- stats::setNames(RES$alpha_tests$friedman_p, RES$alpha_tests$metric)
fig1 <- patchwork::wrap_plots(
  alpha_panel("shannon",   "Shannon index"),
  alpha_panel("richness",  "Observed genera"),
  alpha_panel("dominance", "Most abundant genus (%)"),
  nrow = 1) + tags()

save_figure(fig1, "fig1_alpha_diversity",
            width = FIG_WIDTH[["double"]], height = 2.8)

# =========================================================================
# Figure 2 - Principal coordinates analysis
# Job: show how far the compartments overlap in community space.
# Form: scatter with 68% ellipses and centroids, plus marginal densities on
# both axes so the overlap can be read without the cloud.
# =========================================================================
pco <- stats::cmdscale(OBJ$d_trip, k = 2, eig = TRUE)
var_expl <- round(100 * pco$eig[1:2] / sum(pco$eig[pco$eig > 0]), 1)

pco_df <- tibble::tibble(
  PCo1 = pco$points[, 1],
  PCo2 = pco$points[, 2],
  tissue_type = factor(OBJ$trip_meta$tissue_type, levels = names(COMPARTMENTS))
)
cent <- pco_df |>
  dplyr::summarise(PCo1 = mean(PCo1), PCo2 = mean(PCo2), .by = tissue_type)

pmv <- REVO$PERMANOVA
part <- REVO$PARTITION
r2_comp <- 100 * pmv$r2_compartment
p_comp  <- pmv$p_blocked_visit
r2_pt   <- 100 * part$r2[part$component == "Patient"]
r2_vis  <- 100 * part$r2[grepl("^Visit", part$component)]
r2_res  <- 100 * part$r2[grepl("^Residual", part$component)]
p_disp  <- pmv$p_dispersion_blocked_visit

# Limits wide enough for both the points and the ellipses.
ell <- ggplot_build(ggplot(pco_df, aes(PCo1, PCo2, colour = tissue_type)) +
                      stat_ellipse(level = 0.68, type = "norm"))$data[[1]]
xl <- range(c(pco_df$PCo1, ell$x)) + c(-0.03, 0.03)
yl <- range(c(pco_df$PCo2, ell$y)) + c(-0.03, 0.03)

p2_main <- ggplot(pco_df, aes(PCo1, PCo2)) +
  geom_point(aes(colour = tissue_type, shape = tissue_type),
             size = 0.9, alpha = 0.45, stroke = 0, show.legend = FALSE) +
  stat_ellipse(aes(colour = tissue_type), level = 0.68, linewidth = 0.7,
               type = "norm") +
  geom_point(data = cent, aes(fill = tissue_type),
             shape = c(nasal = 21, ts = 24, bal = 22)[as.character(cent$tissue_type)],
             size = 3.4, colour = "white", stroke = 0.9) +
  scale_colour_manual(values = PAL_COMPARTMENT, labels = COMP_LEG, name = NULL) +
  scale_fill_manual(values = PAL_COMPARTMENT, labels = COMP_LEG, name = NULL) +
  scale_shape_manual(values = COMP_SHAPE_SOLID, labels = COMP_LEG, name = NULL) +
  guides(colour = "none", fill = "none", shape = "none") +
  coord_cartesian(xlim = xl, ylim = yl, expand = FALSE) +
  labs(x = paste0("PCo1 (", var_expl[1], "%)"),
       y = paste0("PCo2 (", var_expl[2], "%)")) +
  theme(panel.grid.major.x = element_line(colour = INK[["grid"]],
                                          linewidth = 0.3),
        panel.border = element_rect(colour = INK[["grid"]], fill = NA,
                                    linewidth = 0.4))

marg_theme <- theme_void(base_family = FONT_PNG) +
  theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))

p2_top <- ggplot(pco_df, aes(PCo1, colour = tissue_type, fill = tissue_type)) +
  geom_density(alpha = 0.12, linewidth = 0.5) +
  scale_colour_manual(values = PAL_COMPARTMENT) +
  scale_fill_manual(values = PAL_COMPARTMENT) +
  coord_cartesian(xlim = xl, expand = FALSE) + marg_theme

p2_right <- ggplot(pco_df, aes(PCo2, colour = tissue_type, fill = tissue_type)) +
  geom_density(alpha = 0.12, linewidth = 0.5) +
  scale_colour_manual(values = PAL_COMPARTMENT) +
  scale_fill_manual(values = PAL_COMPARTMENT) +
  coord_flip(xlim = yl, expand = FALSE) + marg_theme

# Legend as its own small panel in the empty top-right corner.
leg_df <- tibble::tibble(tissue_type = factor(names(COMPARTMENTS),
                                              levels = names(COMPARTMENTS)),
                         y = 3:1)
p2_leg <- ggplot(leg_df, aes(0, y)) +
  geom_point(aes(fill = tissue_type, shape = tissue_type), size = 2.6,
             colour = "white", stroke = 0.6) +
  geom_text(aes(x = 0.35, label = COMP_LEG[as.character(tissue_type)]),
            hjust = 0, size = 2.5, colour = INK[["primary"]]) +
  scale_fill_manual(values = PAL_COMPARTMENT) +
  scale_shape_manual(values = c(nasal = 21, ts = 24, bal = 22)) +
  coord_cartesian(xlim = c(-0.3, 4.2), ylim = c(0.4, 3.6), clip = "off") + marg_theme

fig2 <- p2_top + p2_leg + p2_main + p2_right +
  patchwork::plot_layout(ncol = 2, widths = c(5, 1.25), heights = c(1, 5))

save_figure(fig2, "fig2_pcoa",
            width = FIG_WIDTH[["onehalf"]], height = 4.6)

# =========================================================================
# Figure 3 - Same patient versus different patients, and TA versus nasal
# The headline figure.
# A, B: overlaid densities of within-visit and between-patient dissimilarity,
#       medians marked and labelled.
# C:    every visit as a point, BAL-to-TA against BAL-to-nasal dissimilarity.
#       If the tracheal aspirate were the better proxy, points would sit
#       below the diagonal; they straddle it.
# =========================================================================
dens_panel <- function(within, pool, title) {
  df <- dplyr::bind_rows(
    tibble::tibble(type = "inter", bc = pool),
    tibble::tibble(type = "intra", bc = within)
  )
  med <- df |> dplyr::summarise(m = stats::median(bc), .by = type)
  ymax <- 4.6
  ggplot(df, aes(bc, fill = type, colour = type)) +
    geom_density(alpha = 0.28, linewidth = 0.55, adjust = 1.1,
                 bounds = c(0, 1)) +
    geom_segment(data = med, aes(x = m, xend = m, y = 0, yend = ymax * 0.86),
                 linetype = "22", linewidth = 0.4, show.legend = FALSE) +
    annotate("text", x = 0.02, y = ymax, hjust = 0, vjust = 1, size = 2.7,
             fontface = "bold", colour = INK[["primary"]], label = title) +
    scale_fill_manual(values = PAL_PAIRING, guide = "none") +
    scale_colour_manual(values = PAL_PAIRING, guide = "none") +
    scale_x_continuous(breaks = seq(0, 1, 0.25), expand = expansion(0)) +
    scale_y_continuous(expand = expansion(0)) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, ymax)) +
    labs(x = "Bray-Curtis dissimilarity", y = "Density")
}

# Same-batch between-patient pools (primary reference, SAP v2 section 4).
otu_b <- arrow::read_parquet(file.path(PATHS$data, "micronav_otu.parquet"),
                             col_select = c("specimen", "batch"))
sb <- stats::setNames(otu_b$batch, otu_b$specimen)
g <- REVO$grid
same_pool <- function(b_spec) {
  k <- sb[REVO$s_bal[g$i]] == sb[b_spec[g$j]]
  REVO$D_bc[cbind(REVO$s_bal[g$i[k]], b_spec[g$j[k]])]
}
pool_ts_b <- same_pool(REVO$s_ts); pool_na_b <- same_pool(REVO$s_nasal)
ref <- REVO$REF_MAIN |> dplyr::filter(reference == "Same sequencing batch")
perm <- REVO$PERM |> dplyr::filter(grepl("^Patients", scheme))
auc_lab <- function(k) sprintf("%.3f (%.3f–%.3f)", ref$auc[k], ref$auc_low[k], ref$auc_high[k])
p3a <- dens_panel(REVO$W$bal_ts, pool_ts_b, "BAL vs tracheal aspirate")
p3b <- dens_panel(REVO$W$bal_nasal, pool_na_b, "BAL vs nasal swab")

# Direct labels for the two distributions, once, in panel A.
p3a <- p3a +
  annotate("text", x = 0.30, y = 1.05, label = "Same patient,\nsame visit",
           colour = PAL_PAIRING[["intra"]], fontface = "bold", size = 2.5,
           hjust = 1, lineheight = 0.95) +
  annotate("text", x = 0.585, y = 1.95, label = "Different patients,\nsame batch",
           colour = PAL_PAIRING[["inter"]], fontface = "bold", size = 2.5,
           hjust = 1, lineheight = 0.95) +
  theme(axis.title.x = element_blank())

dl <- REVO$DELTA
dget <- function(st, col = "estimate") dl[[col]][dl$statistic == st]
closer <- list(ts = dget("prop_ts_closer"), nasal = dget("prop_nasal_closer"))
wb <- REVO$W |>
  dplyr::mutate(side = ifelse(bal_ts < bal_nasal, "ts", "nasal"))
p3c <- ggplot(wb, aes(bal_nasal, bal_ts)) +
  annotate("polygon", x = c(0, 1, 1), y = c(0, 0, 1),
           fill = PAL_TINT[["ts"]], alpha = 0.45) +
  annotate("polygon", x = c(0, 0, 1), y = c(0, 1, 1),
           fill = PAL_TINT[["nasal"]], alpha = 0.45) +
  geom_abline(slope = 1, intercept = 0, linetype = "22",
              colour = INK[["secondary"]], linewidth = 0.4) +
  geom_point(aes(colour = side, shape = side), size = 1.1, alpha = 0.75,
             stroke = 0.25) +
  scale_colour_manual(values = PAL_COMPARTMENT, guide = "none") +
  scale_shape_manual(values = COMP_SHAPE_SOLID, guide = "none") +
  annotate("label", x = 0.97, y = 0.03, hjust = 1, vjust = 0, size = 2.5,
           colour = INK[["primary"]], lineheight = 1,
           fill = "white", border.colour = NA, label.r = unit(0, "pt"),
           label = "Tracheal aspirate closer") +
  annotate("label", x = 0.03, y = 0.97, hjust = 0, vjust = 1, size = 2.5,
           colour = INK[["primary"]], lineheight = 1,
           fill = "white", border.colour = NA, label.r = unit(0, "pt"),
           label = "Nasal swab closer") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  scale_x_continuous(breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  labs(x = "Dissimilarity, BAL vs nasal swab",
       y = "Dissimilarity, BAL vs tracheal aspirate") +
  theme(panel.grid.major.x = element_line(colour = INK[["grid"]],
                                          linewidth = 0.3))

# Panel D: distribution of the paired difference with the cluster-bootstrap
# CI of its mean and the mixed-model estimate.
lmm <- REVO$DELTA_LMM
p3d <- ggplot(REVO$W, aes(delta)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf,
           fill = PAL_TINT[["ts"]], alpha = 0.35) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf,
           fill = PAL_TINT[["nasal"]], alpha = 0.35) +
  geom_histogram(binwidth = 0.05, boundary = 0, fill = "white",
                 colour = INK[["secondary"]], linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = INK[["secondary"]], linewidth = 0.35) +
  annotate("rect", xmin = dget("mean", "ci_low"), xmax = dget("mean", "ci_high"),
           ymin = -Inf, ymax = Inf, fill = PAL_PAIRING[["intra"]], alpha = 0.25) +
  geom_vline(xintercept = dget("mean"), colour = PAL_PAIRING[["intra"]],
             linewidth = 0.7) +
  annotate("text", x = 0.97, y = Inf, hjust = 1, vjust = 1.5, size = 2.4,
           colour = INK[["secondary"]], label = "Tracheal aspirate\ncloser to BAL") +
  annotate("text", x = -0.97, y = Inf, hjust = 0, vjust = 1.5, size = 2.4,
           colour = INK[["secondary"]], label = "Nasal swab\ncloser to BAL") +
  scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5),
                     expand = expansion(0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "ΔBC = BC(BAL, nasal) − BC(BAL, tracheal aspirate)",
       y = "Visits (n)")

fig3 <- ((p3a / p3b) | (p3c / p3d)) +
  patchwork::plot_layout(widths = c(1.15, 1)) + tags()

save_figure(fig3, "fig3_dissimilarity",
            width = FIG_WIDTH[["double"]], height = 6.6)

# =========================================================================
# Figure 4 - Agreement of bacterial load, BAL versus tracheal aspirate
# A: paired scatter against the line of identity (log10 axes).
# B: Bland-Altman, limits of agreement shaded and labelled.
# Two BAL samples reporting zero copies/ul were excluded in 02_concordance.R.
# =========================================================================
lw <- OBJ$load_wide |>
  dplyr::mutate(
    mean_log = (log10(bal) + log10(ts)) / 2,
    diff_log = log10(ts) - log10(bal)
  )
ba <- REVO$BLAND_ALTMAN
stopifnot(nrow(lw) == ba$n_pairs)
bias <- ba$bias
loa  <- c(ba$loa_low, ba$loa_high)
lims <- 10^c(floor(log10(min(c(lw$bal, lw$ts)))),
             ceiling(log10(max(c(lw$bal, lw$ts)))))

p4a <- ggplot(lw, aes(bal, ts)) +
  annotate("polygon", x = c(lims[1], lims[2], lims[1]),
           y = c(lims[1], lims[2], lims[2]),
           fill = PAL_TINT[["ts"]], alpha = 0.35) +
  geom_abline(slope = 1, intercept = 0, linetype = "22",
              colour = INK[["secondary"]], linewidth = 0.4) +
  geom_point(shape = 21, fill = PAL_COMPARTMENT[["ts"]], colour = "white",
             size = 1.6, alpha = 0.8, stroke = 0.25) +
  scale_x_log10(labels = scales::label_log(), limits = lims,
                breaks = 10^seq(0, 10, 2), expand = expansion(0)) +
  scale_y_log10(labels = scales::label_log(), limits = lims,
                breaks = 10^seq(0, 10, 2), expand = expansion(0)) +
  coord_equal() +
  annotate("text", x = lims[1] * 2, y = lims[2] / 2, hjust = 0, vjust = 1,
           size = 2.5, colour = INK[["primary"]], lineheight = 1.1,
           label = "Higher in tracheal aspirate") +
  annotate("text", x = lims[2] / 2, y = lims[2] / 2.6, hjust = 1, vjust = 1,
           angle = 45, size = 2.3, colour = INK[["secondary"]],
           label = "line of identity") +
  labs(x = "BAL load (16S copies/µL)",
       y = "Tracheal aspirate load (16S copies/µL)") +
  theme(panel.grid.major.x = element_line(colour = INK[["grid"]],
                                          linewidth = 0.3))

xr <- range(lw$mean_log) + c(-0.3, 0.3)
p4b <- ggplot(lw, aes(mean_log, diff_log)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = loa[1], ymax = loa[2],
           fill = INK[["grid"]], alpha = 0.35) +
  # cluster-bootstrap 95% CIs of the bias and of each limit
  annotate("rect", xmin = -Inf, xmax = Inf,
           ymin = c(ba$loa_low_ci_low, ba$loa_high_ci_low, ba$bias_low),
           ymax = c(ba$loa_low_ci_high, ba$loa_high_ci_high, ba$bias_high),
           fill = c(INK[["secondary"]], INK[["secondary"]], PAL_PAIRING[["inter"]]),
           alpha = 0.15) +
  geom_hline(yintercept = 0, colour = INK[["secondary"]], linewidth = 0.3) +
  geom_hline(yintercept = loa, linetype = "22",
             colour = INK[["secondary"]], linewidth = 0.4) +
  geom_hline(yintercept = bias, colour = PAL_PAIRING[["inter"]],
             linewidth = 0.7) +
  geom_point(shape = 21, fill = PAL_COMPARTMENT[["ts"]], colour = "white",
             size = 1.6, alpha = 0.8, stroke = 0.25) +
  scale_x_continuous(limits = xr, expand = expansion(0)) +
  labs(x = "Mean of log10 loads",
       y = "log10 tracheal aspirate − log10 BAL")

fig4 <- patchwork::wrap_plots(p4a, p4b, ncol = 2, widths = c(1, 1.15)) + tags()

# Statistics are reported in the figure legends, not inside the panels.
# Write them out so that the legends can be checked against this run.
legend_values <- c(
  "Figure 1 (nominal Friedman P)",
  sprintf("  Shannon index: %s", fmt_p(fp[["shannon"]])),
  sprintf("  Observed genera: %s", fmt_p(fp[["richness"]])),
  sprintf("  Most abundant genus: %s", fmt_p(fp[["dominance"]])),
  "Figure 2 (variance explained, sequential sums of squares)",
  sprintf("  Patient %.1f%%; visit within patient %.1f%%; compartment %.2f%% (P = %s); residual %.1f%%; dispersion P = %.2f",
          r2_pt, r2_vis, r2_comp, fmt_p(p_comp), r2_res, p_disp),
  sprintf("  PCo1 %.1f%%; PCo2 %.1f%%", var_expl[1], var_expl[2]),
  "Figure 3",
  sprintf("  A: medians within %.3f, between %.3f; AUC %s; P %s",
          stats::median(REVO$W$bal_ts), stats::median(pool_ts_b), auc_lab(1), fmt_p(perm$p_one_sided[1])),
  sprintf("  B: medians within %.3f, between %.3f; AUC %s; P %s",
          stats::median(REVO$W$bal_nasal), stats::median(pool_na_b), auc_lab(2), fmt_p(perm$p_one_sided[2])),
  sprintf("  C: tracheal aspirate closer %.1f%%; nasal swab closer %.1f%%",
          100 * closer$ts, 100 * closer$nasal),
  sprintf("  D: mean dBC %.3f (95%% CI %.3f to %.3f); mixed model %.3f (%.3f to %.3f)",
          dget("mean"), dget("mean", "ci_low"), dget("mean", "ci_high"),
          lmm$intercept, lmm$ci_boot_low, lmm$ci_boot_high),
  "Figure 4",
  sprintf("  A: Spearman rho %s; n = %s pairs", RES$load$rho_spearman, RES$load$n_pairs),
  sprintf("  B: bias %.2f log10 (%.1f-fold; 95%% CI %.2f to %.2f); limits of agreement %.2f to %.2f",
          bias, 10^bias, ba$bias_low, ba$bias_high, loa[1], loa[2])
)
writeLines(legend_values, file.path(PATHS$figures, "figure_legend_values.txt"))
save_figure(fig4, "fig4_bacterial_load",
            width = FIG_WIDTH[["double"]], height = 3.5)

# =========================================================================
# Figure 5 - Accuracy in detecting BAL pathogen genera
# Forest-style: point estimate with patient-level cluster-bootstrap 95% CI
# (from 07_revision.R) for each index specimen, genus on y with its number of
# BAL-positive triplets. The 2x2 counts are rebuilt here from the genus table,
# exactly as in 02_concordance.R, and checked against the saved estimates.
# =========================================================================
genus_tbl <- arrow::read_parquet(file.path(PATHS$data, "micronav_genus.parquet"))
spec_of <- function(comp) {
  m <- OBJ$trip_meta[OBJ$trip_meta$tissue_type == comp, ]
  stats::setNames(m$specimen, m$visit_id)[OBJ$triplets]
}
s_bal <- spec_of("bal"); s_ts <- spec_of("ts"); s_nasal <- spec_of("nasal")
ab <- function(spec, g) {
  x <- genus_tbl[genus_tbl$genus == g, c("specimen", "abundance")]
  v <- x$abundance[match(spec, x$specimen)]
  ifelse(is.na(v), 0, v) >= PRESENCE_THRESHOLD
}

acc_ci <- purrr::map_dfr(unique(RES$pathogen_accuracy$genus), function(g) {
  ref <- ab(s_bal, g)
  purrr::map_dfr(list(`Tracheal aspirate` = s_ts, `Nasal swab` = s_nasal),
                 .id = "sample", function(s) {
    tst <- ab(s, g)
    tp <- sum(ref & tst); fn <- sum(ref & !tst)
    tn <- sum(!ref & !tst); fp <- sum(!ref & tst)
    tibble::tibble(
      genus = g, n_pos_bal = tp + fn,
      metric = c("Sensitivity", "Specificity"),
      value = c(tp / (tp + fn), tn / (tn + fp)))
  })
})
# Patient-level cluster-bootstrap CIs from 07_revision.R (1% threshold).
cl <- REVO$DETECTION |>
  dplyr::filter(threshold_pct == 1, metric %in% c("sensitivity", "specificity"),
                specimen != "Difference (TA - nasal)") |>
  dplyr::transmute(genus, sample = specimen,
                   metric = ifelse(metric == "sensitivity", "Sensitivity", "Specificity"),
                   value_cl = estimate, lo = ci_low, hi = ci_high)
acc_ci <- dplyr::left_join(acc_ci, cl, by = c("genus", "sample", "metric"))
stopifnot(!anyNA(acc_ci$lo), all(abs(acc_ci$value - acc_ci$value_cl) < 1e-9))

acc_ci <- acc_ci |>
  dplyr::mutate(
    sample = factor(sample, levels = c("Tracheal aspirate", "Nasal swab")),
    glab = forcats::fct_reorder(genus, n_pos_bal)
  )
n_pos <- dplyr::distinct(acc_ci, genus, n_pos_bal)
n_pos <- stats::setNames(n_pos$n_pos_bal, n_pos$genus)

fig5 <- ggplot(acc_ci, aes(value, glab, colour = sample, shape = sample)) +
  annotate("rect", xmin = -Inf, xmax = 0.5, ymin = -Inf, ymax = Inf,
           fill = "#f6f6f6") +
  geom_vline(xintercept = 0.5, linetype = "22",
             colour = INK[["secondary"]], linewidth = 0.35) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.55,
                 position = position_dodge(width = 0.6)) +
  geom_point(size = 2.1, position = position_dodge(width = 0.6),
             fill = "white", stroke = 0.9) +
  facet_wrap(~ metric) +
  scale_colour_manual(
    values = c("Nasal swab" = unname(PAL_COMPARTMENT["nasal"]),
               "Tracheal aspirate" = unname(PAL_COMPARTMENT["ts"])),
    breaks = c("Tracheal aspirate", "Nasal swab"), name = NULL) +
  scale_shape_manual(values = c("Nasal swab" = 16, "Tracheal aspirate" = 17),
                     breaks = c("Tracheal aspirate", "Nasal swab"), name = NULL) +
  # Number of BAL-positive triplets on the right-hand axis.
  scale_y_discrete(sec.axis = dup_axis(
    labels = unname(n_pos[levels(acc_ci$glab)]),
    name = "BAL-positive (n)")) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = scales::label_percent(), expand = expansion(0.01)) +
  labs(x = "Estimate against BAL (95% CI, patient-level cluster bootstrap)", y = NULL) +
  theme(panel.spacing.x = unit(14, "pt"),
        axis.text.y.left = element_text(face = "italic", colour = INK[["primary"]]),
        axis.title.y.right = element_text(colour = INK[["secondary"]], size = 7.5,
                                          angle = 90, margin = margin(l = 4)),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = INK[["grid"]],
                                          linewidth = 0.3),
        legend.position = "top", legend.justification = "left")

save_figure(fig5, "fig5_pathogen_accuracy",
            width = FIG_WIDTH[["double"]], height = 3.6)

# =========================================================================
# Figure S1 - Share of reads from recognised kit / extraction contaminants
# Pre-empts the low-biomass objection. All 875 specimens.
# =========================================================================
cont <- tibble::tibble(
  specimen = names(OBJ$contam_share),
  share = unname(OBJ$contam_share)
) |>
  dplyr::left_join(OBJ$alpha[, c("specimen", "tissue_type")], by = "specimen") |>
  dplyr::mutate(tissue_type = factor(tissue_type, levels = names(COMPARTMENTS)))

set.seed(SEED)
figS1 <- ggplot(cont, aes(tissue_type, share)) +
  geom_hline(yintercept = 25, linetype = "22", colour = PAL_PAIRING[["inter"]],
             linewidth = 0.4) +
  geom_jitter(aes(colour = tissue_type), width = 0.18, height = 0,
              size = 0.7, alpha = 0.5, stroke = 0) +
  geom_boxplot(width = 0.22, outlier.shape = NA, fill = NA,
               colour = INK[["primary"]], linewidth = 0.35) +
  annotate("text", x = 3.45, y = 25, hjust = 1, vjust = -0.5, size = 2.4,
           colour = PAL_PAIRING[["inter"]], label = "25%") +
  scale_colour_manual(values = PAL_COMPARTMENT, guide = "none") +
  scale_x_discrete(labels = COMP_AXIS) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.5, base = 10),
                     breaks = c(0, 1, 5, 25, 100), limits = c(0, 100)) +
  labs(x = NULL, y = "Reads from kit contaminant genera (%)")

save_figure(figS1, "figS1_kit_contaminants",
            width = FIG_WIDTH[["single"]], height = 3.0)

# =========================================================================
# Figure S2 - Within-visit dissimilarity against BAL bacterial load
# Exploratory (item 12). Points per triplet, LOESS-free: the fitted natural
# spline from the mixed model would hide the U shape less than a smoother,
# so the per-quartile medians are drawn instead, which is what the text cites.
# =========================================================================
l12 <- EXPO$L12 |>
  tidyr::pivot_longer(c(bal_ts, bal_nasal), names_to = "pair", values_to = "bc") |>
  dplyr::mutate(pair = factor(ifelse(pair == "bal_ts", "BAL vs tracheal aspirate",
                                     "BAL vs nasal swab"),
                              levels = c("BAL vs tracheal aspirate", "BAL vs nasal swab")))
qmed <- l12 |>
  dplyr::summarise(x = 10^stats::median(log_load), bc = stats::median(bc),
                   .by = c(pair, load_quartile))
figS2 <- ggplot(l12, aes(load_bal, bc)) +
  geom_point(aes(colour = pair, shape = pair), size = 0.9, alpha = 0.55, stroke = 0) +
  geom_line(data = qmed, aes(x, bc), colour = INK[["primary"]], linewidth = 0.5) +
  geom_point(data = qmed, aes(x, bc), shape = 23, size = 2.2, fill = "white",
             colour = INK[["primary"]], stroke = 0.6) +
  facet_wrap(~ pair) +
  scale_colour_manual(values = c("BAL vs tracheal aspirate" = unname(PAL_COMPARTMENT["ts"]),
                                 "BAL vs nasal swab" = unname(PAL_COMPARTMENT["nasal"])),
                      guide = "none") +
  scale_shape_manual(values = c(17, 16), guide = "none") +
  scale_x_log10(labels = scales::label_log()) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "BAL bacterial load (16S copies/µL)", y = "Bray-Curtis dissimilarity")
save_figure(figS2, "figS2_load_dissimilarity", width = FIG_WIDTH[["double"]], height = 3.0)

# =========================================================================
# Figure S3 - Dissimilarity to BAL by time point
# Exploratory (item 13). Model-predicted means with 95% CI over the raw
# within-visit values; numbers of triplets under the axis.
# =========================================================================
tp_pred <- EXPO$TIME$predicted |>
  dplyr::mutate(type = factor(type, levels = c("Tracheal aspirate", "Nasal swab")))
tp_raw <- EXPO$W13 |>
  tidyr::pivot_longer(c(bal_ts, bal_nasal), names_to = "type", values_to = "bc") |>
  dplyr::mutate(type = factor(ifelse(type == "bal_ts", "Tracheal aspirate", "Nasal swab"),
                              levels = c("Tracheal aspirate", "Nasal swab")))
ntp <- EXPO$TIME$n
tp_lab <- stats::setNames(paste0("T", ntp$tp, "\nn = ", ntp$n_triplets), ntp$tp)
dodge <- position_dodge(width = 0.5)
set.seed(SEED)
figS3 <- ggplot(tp_raw, aes(tp, bc, colour = type, shape = type)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.5),
             size = 0.7, alpha = 0.35, stroke = 0) +
  geom_errorbar(data = tp_pred, aes(y = estimate, ymin = ci_low, ymax = ci_high),
                width = 0, linewidth = 0.6, position = dodge) +
  geom_point(data = tp_pred, aes(y = estimate), size = 2.2, position = dodge,
             fill = "white", stroke = 0.9) +
  scale_colour_manual(values = c("Tracheal aspirate" = unname(PAL_COMPARTMENT["ts"]),
                                 "Nasal swab" = unname(PAL_COMPARTMENT["nasal"])), name = NULL) +
  scale_shape_manual(values = c("Tracheal aspirate" = 17, "Nasal swab" = 16), name = NULL) +
  scale_x_discrete(labels = tp_lab) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Time point", y = "Bray-Curtis dissimilarity to BAL") +
  theme(legend.position = "top", legend.justification = "left")
save_figure(figS3, "figS3_time_course", width = FIG_WIDTH[["onehalf"]], height = 3.2)

message("\nFigures written to ", PATHS$figures, ":")
print(list.files(PATHS$figures))
