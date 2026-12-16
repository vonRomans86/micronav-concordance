# 00_setup.R -------------------------------------------------------------
# Paths, packages, graphical theme and shared helpers.
# Run with the working directory at the root of this repository
# (RStudio does this automatically when you open MicroNAV.Rproj).

# --- working directory and data root -------------------------------------
if (!file.exists("R/00_setup.R")) {
  stop("Wrong working directory: the repository root is expected, the one that ",
       "contains R/00_setup.R. Current: ", getwd())
}
# The restricted data never enter the repository. data-raw/ (the PhysioNet
# archive), data/ and output/ live in the data root: the repository itself
# when data-raw/ is placed here, otherwise the project folder two levels up
# (the authors' layout, where this repository is <project>/manuscript_1/github).
ROOT <- if (dir.exists("data-raw")) "." else if (dir.exists("../../data-raw")) "../.." else
  stop("data-raw/ not found: place the MicroNAV 1.1.1 zip from PhysioNet in data-raw/ ",
       "at the repository root.")
# Only the PhysioNet archive is kept in data-raw/; extract it on first use.
# The files are checked against SHA256SUMS.txt by 01_build_data.R.
RAW_DIR <- file.path(ROOT, "data-raw")
if (!dir.exists(file.path(RAW_DIR, "micronav"))) {
  zip <- list.files(RAW_DIR, pattern = "ventilator-associated-pneumonia-1\\.1\\.1\\.zip$",
                    full.names = TRUE)
  if (length(zip) != 1) stop("data-raw/ must contain the MicroNAV 1.1.1 zip from PhysioNet")
  tmp <- tempfile("micronav_")
  utils::unzip(zip, exdir = tmp)
  src <- list.files(tmp, full.names = TRUE, recursive = TRUE)
  dir.create(file.path(RAW_DIR, "micronav"))
  file.copy(src, file.path(RAW_DIR, "micronav"), copy.date = TRUE)
  unlink(tmp, recursive = TRUE)
  message("Extracted ", length(src), " files from ", basename(zip), " into data-raw/micronav/")
}

# --- paths ---------------------------------------------------------------
PATHS <- list(
  raw     = file.path(ROOT, "data-raw/micronav"),
  data    = file.path(ROOT, "data"),
  figures = file.path(ROOT, "output/figures"),
  tables  = file.path(ROOT, "output/tables")
)
invisible(lapply(PATHS[c("data", "figures", "tables")],
                 dir.create, showWarnings = FALSE, recursive = TRUE))

# --- packages ------------------------------------------------------------
# Needed by every script.
pkg_core <- c("readr", "dplyr", "tidyr", "stringr", "purrr", "tibble",
              "ggplot2", "arrow", "forcats", "scales", "patchwork", "ragg")
# Needed by the ecological analyses (02, 05, 07).
pkg_eco  <- c("vegan", "permute")

check_pkgs <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing packages: ", paste(missing, collapse = ", "),
         "\nInstall them with: install.packages(c(",
         paste0('"', missing, '"', collapse = ", "), "))")
  }
  invisible(TRUE)
}

check_pkgs(pkg_core)
suppressPackageStartupMessages(
  invisible(lapply(pkg_core, library, character.only = TRUE))
)

# --- reproducibility -----------------------------------------------------
SEED <- 20261213
set.seed(SEED)

# --- study constants -----------------------------------------------------
# Compartments, in anatomical order: proximal to distal.
COMPARTMENTS <- c(nasal = "Nasal swab", ts = "Tracheal aspirate", bal = "BAL")

# Genera of clinical interest in ventilator-associated pneumonia.
PATHOGEN_GENERA <- c(
  "Staphylococcus", "Pseudomonas", "Acinetobacter", "Klebsiella",
  "Escherichia/Shigella", "Enterobacter", "Serratia", "Stenotrophomonas",
  "Streptococcus", "Haemophilus", "Moraxella", "Enterococcus"
)

# Relative abundance (%) above which a genus counts as present.
PRESENCE_THRESHOLD <- 1

# Genera recognised in the literature as kit and extraction contaminants
# (Salter et al., BMC Biol 2014;12:87). Used by 02, 03 (via 02) and 07.
KIT_CONTAMINANTS <- c(
  "Ralstonia", "Burkholderia", "Bradyrhizobium", "Methylobacterium",
  "Sphingomonas", "Deinococcus", "Pelomonas", "Herbaspirillum",
  "Afipia", "Acidovorax", "Variovorax", "Cupriavidus", "Stenotrophomonas",
  "Novosphingobium", "Caulobacter", "Rhodococcus", "Microbacterium",
  "Brevundimonas", "Chryseobacterium", "Delftia", "Massilia",
  "Phyllobacterium", "Rhizobium", "Thermus", "Planctomyces"
)

# --- colours -------------------------------------------------------------
# Compartment is formally an ordinal variable (anatomical depth), but a
# single-hue ramp made the three groups hard to tell apart in the dense
# scatter plots. Distinguishability wins: these are slots 1-3 of the
# categorical theme, the only three that clear the all-pairs gates, which is
# the right pairlist for scatter and small multiples.
# Validated (light, --pairs all): worst CVD dE 12.6 (deutan), worst
# normal-vision dE 23.0, lightness band and chroma floor both clear.
# BAL, the reference standard, takes the highest-contrast hue.
# The trade-off: the ramp is no longer monotone in lightness, so a greyscale
# print leans on the distinct point shapes, which every figure carries.
PAL_COMPARTMENT <- c(nasal = "#00b894", ts = "#f47230", bal = "#257de0")

# Categorical pair for "within patient" versus "between patients" in Figure 3.
# Violet and red, deliberately outside the compartment palette so the two
# encodings can never be confused across figures.
# Validated: CVD dE 26.0 (protan), normal-vision dE 33.3, both clear 3:1.
PAL_PAIRING <- c(intra = "#6a4ce2", inter = "#ec4647")

# Text inks: values and labels never wear the series colour.
INK <- c(primary = "#191919", secondary = "#666666", grid = "#e3e3e3")

# --- fonts ---------------------------------------------------------------
# Arial, as required for the manuscripts. Only ragg resolves system fonts by
# name on this machine; the base graphics devices fail with "invalid font type".
FONT_PNG <- "Arial"

#' Replace the font family of a ggplot or a patchwork object.
set_font <- function(plot, family) {
  th <- theme(text = element_text(family = family))
  if (inherits(plot, "patchwork")) plot & th else plot + th
}

#' Text drawn by layers (geom_text, annotate, geom_label) does not follow the
#' theme: the family has to be set in the geom defaults. This is why the scripts
#' never write family= inside a layer.
set_geom_font <- function(family) {
  suppressMessages({
    update_geom_defaults("text", list(family = family))
    update_geom_defaults("label", list(family = family))
  })
}

# --- graphical theme -----------------------------------------------------
# Arial 12 to match the manuscripts; recessive grid and axes.
theme_micronav <- function(base_size = 12, base_family = FONT_PNG) {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      text = element_text(colour = INK[["primary"]]),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = INK[["grid"]], linewidth = 0.3),
      panel.grid.major.x = element_blank(),
      axis.text = element_text(colour = INK[["secondary"]]),
      axis.title = element_text(colour = INK[["primary"]]),
      strip.text = element_text(face = "bold", hjust = 0,
                                colour = INK[["primary"]]),
      plot.title = element_text(face = "bold", size = rel(1.05)),
      plot.subtitle = element_text(colour = INK[["secondary"]]),
      plot.caption = element_text(colour = INK[["secondary"]], hjust = 0,
                                  size = rel(0.8)),
      legend.position = "bottom",
      legend.title = element_text(colour = INK[["secondary"]])
    )
}

#' Theme for print-ready figures: no title inside the image, because the
#' legend belongs in the manuscript. Body text 9 pt.
theme_journal <- function(base_size = 9, base_family = FONT_PNG) {
  theme_micronav(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.tag = element_text(face = "bold", size = rel(1.15)),
      plot.margin = margin(4, 6, 4, 4),
      legend.key.size = unit(9, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(4, "pt")
    )
}

theme_set(theme_micronav())
set_geom_font(FONT_PNG)

# Standard journal figure widths, in inches: 90, 140 and 190 mm.
FIG_WIDTH <- c(single = 3.54, onehalf = 5.51, double = 7.48)

# --- helpers -------------------------------------------------------------

#' Save a figure as JPEG.
#'
#' JPEG only, as requested. Worth knowing at submission time: JPEG is lossy and
#' most journals ask for TIFF, EPS or PDF for line art. Quality is set to 100
#' and resolution to 600 dpi to keep the loss negligible.
save_figure <- function(plot, name, width = 7, height = 5, dpi = 600) {
  set_geom_font(FONT_PNG)
  path <- file.path(PATHS$figures, paste0(name, ".jpg"))
  ggsave(path, plot = set_font(plot, FONT_PNG),
         width = width, height = height, dpi = dpi,
         device = ragg::agg_jpeg, quality = 100, bg = "white")
  invisible(path)
}

#' Save a results table as CSV.
save_table <- function(x, name) {
  path <- file.path(PATHS$tables, paste0(name, ".csv"))
  readr::write_csv(x, path)
  invisible(path)
}

#' Spell out a count from 0 to 20 in words (for numbers that open a sentence
#' in a footnote); larger counts stay as digits.
spell_n <- function(n, capital = TRUE) {
  w <- c("zero", "one", "two", "three", "four", "five", "six", "seven", "eight",
         "nine", "ten", "eleven", "twelve", "thirteen", "fourteen", "fifteen",
         "sixteen", "seventeen", "eighteen", "nineteen", "twenty")
  out <- if (n >= 0 && n <= 20 && n == round(n)) w[n + 1] else as.character(n)
  if (capital) paste0(toupper(substr(out, 1, 1)), substr(out, 2, nchar(out))) else out
}

#' Format a p-value for presentation.
fmt_p <- function(p, digits = 3) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = digits)))
}

message("Setup complete. Seed = ", SEED, ". Data root: ", normalizePath(ROOT))
