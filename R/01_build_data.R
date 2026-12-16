# 01_build_data.R --------------------------------------------------------
# Reads the original CSV files from data-raw/micronav/, cleans them and writes
# the analysis Parquet files to data/.
#
# Files in data-raw/ are immutable: this script never modifies them.
# Sources 00_setup.R.
#
# Output:
#   data/micronav_clinical.parquet      141 patients, REDCap clinical data
#   data/micronav_otu.parquet           875 specimens: metadata + 2096 OTUs (% relative)
#   data/micronav_taxonomy.parquet      2096 OTUs, phylum to genus
#   data/micronav_inflammatory.parquet  875 specimens, BAL/TA cytokines
#   data/micronav_dictionary.parquet    data dictionary, first 4 columns
#   data/micronav_genus.parquet         abundances aggregated by genus (long format)

source("R/00_setup.R")

# --- 1. integrity check --------------------------------------------------
# Checksums are in the format "<hash> <file>" with a single space; shasum
# expects two. Informative only: a mismatch warns but does not stop the run.
verify_checksums <- function() {
  sums_file <- file.path(PATHS$raw, "SHA256SUMS.txt")
  if (!file.exists(sums_file)) {
    warning("SHA256SUMS.txt missing: integrity not verified.")
    return(invisible(NULL))
  }
  expected <- readr::read_table(sums_file, col_names = c("hash", "file"),
                                show_col_types = FALSE)
  # Base R has no sha256: delegate to shasum, if available.
  res <- tryCatch({
    out <- system2("shasum", c("-a", "256", shQuote(file.path(PATHS$raw, expected$file))),
                   stdout = TRUE, stderr = FALSE)
    data.frame(
      file = expected$file,
      ok = tolower(sub(" .*", "", out)) == tolower(expected$hash)
    )
  }, error = function(e) NULL, warning = function(w) NULL)

  if (is.null(res)) {
    message("shasum not available: integrity not verified.")
  } else if (all(res$ok)) {
    message("Integrity verified: ", nrow(res), "/", nrow(res), " files match.")
  } else {
    warning("Checksum MISMATCH for: ",
            paste(res$file[!res$ok], collapse = ", "))
  }
  invisible(res)
}
verify_checksums()

# --- 2. data dictionary and taxonomy ------------------------------------
# The file has 4 named columns and 71 unnamed ones. In the rows describing
# OTUs the unnamed columns are NOT empty: they hold the taxonomic ranks.
# Actual order in those rows:
#   col 1 = OTU id, col 3 = phylum, col 4 = class, col 5 = order,
#   col 6 = family, col 7 = genus.
dict_raw <- readr::read_csv(
  file.path(PATHS$raw, "MicroNAV_Data_Dictionary.csv"),
  col_types = readr::cols(.default = readr::col_character()),
  name_repair = "unique_quiet"
)

taxonomy <- dict_raw |>
  dplyr::filter(stringr::str_detect(.data[[names(dict_raw)[1]]], "^Otu\\d+")) |>
  dplyr::transmute(
    otu    = .data[[names(dict_raw)[1]]],
    phylum = .data[[names(dict_raw)[3]]],
    class  = .data[[names(dict_raw)[4]]],
    order  = .data[[names(dict_raw)[5]]],
    family = .data[[names(dict_raw)[6]]],
    genus  = .data[[names(dict_raw)[7]]]
  ) |>
  # "*_unclassified" is kept as is: it is information, not a missing value.
  dplyr::mutate(dplyr::across(dplyr::everything(), stringr::str_squish))

stopifnot(nrow(taxonomy) > 2000, !anyDuplicated(taxonomy$otu))

# The dictionary proper: non-OTU rows only, first 4 columns.
dictionary <- dict_raw |>
  dplyr::filter(!stringr::str_detect(.data[[names(dict_raw)[1]]], "^Otu\\d+")) |>
  dplyr::select(1:4) |>
  rlang::set_names(c("variable", "type", "description", "comment"))

# --- 3. OTU table --------------------------------------------------------
otu_raw <- readr::read_csv(
  file.path(PATHS$raw, "MicroNAV_OTU.csv"),
  col_types = readr::cols(
    .default         = readr::col_double(),
    specimen         = readr::col_character(),
    Copies_ul_DNA    = readr::col_character(),   # decimal comma
    timepoint_character = readr::col_character(),
    tissue_type      = readr::col_character(),
    pneumonia        = readr::col_character(),
    timepoint_pneumonia = readr::col_character(),
    timepoint_pneumonia_sample = readr::col_character(),
    date_tracheostomy = readr::col_character(),
    intubation_date   = readr::col_character(),
    extubation_date   = readr::col_character()
  ),
  name_repair = "unique_quiet"
)

parse_us_date <- function(x) as.Date(x, format = "%m/%d/%y")

otu_cols <- grep("^Otu[0-9]+$", names(otu_raw), value = TRUE)

# The specimen identifier encodes batch, patient, time point and compartment:
# <BATCH>_<patient>_<timepoint>_<COMPARTMENT>.
# In 5 of 875 specimens the tissue_type column contradicts the identifier
# (listed in the supplementary material of the manuscript). The identifier is
# consistent in 870/875 specimens and across every other key, so it prevails.
otu <- otu_raw |>
  dplyr::mutate(
    batch        = stringr::str_extract(specimen, "^[A-Z0-9]+"),
    id_patient   = as.integer(stringr::str_match(specimen, "_([0-9]+)_[0-9]+_[A-Za-z]+$")[, 2]),
    id_timepoint = as.integer(stringr::str_match(specimen, "_([0-9]+)_[A-Za-z]+$")[, 2]),
    id_tissue    = tolower(stringr::str_extract(specimen, "[A-Za-z]+$")),
    tissue_type_file = tissue_type,
    # Where the identifier cannot be parsed, the value in the file is kept.
    tissue_type  = dplyr::coalesce(id_tissue, tissue_type_file),
    tissue_mismatch = !is.na(id_tissue) & id_tissue != tissue_type_file,
    timepoint_mismatch = !is.na(id_timepoint) & id_timepoint != timepoint,
    # "4549,0" -> 4549.0. Bacterial load in 16S copies per microliter.
    bacterial_load = suppressWarnings(
      as.numeric(stringr::str_replace(Copies_ul_DNA, ",", "."))
    ),
    dplyr::across(c(date_tracheostomy, intubation_date, extubation_date),
                  parse_us_date),
    tissue_type = factor(tissue_type, levels = names(COMPARTMENTS)),
    vap = pneumonia == "vap",
    is_baseline = timepoint_character == "baseline",
    # Visit key: identifies one triplet of compartments.
    visit_id = paste0("P", patient_ID, "_T", timepoint)
  ) |>
  dplyr::select(-id_patient, -id_tissue) |>
  dplyr::relocate(visit_id, batch, bacterial_load, vap, is_baseline,
                  tissue_type_file, tissue_mismatch, timepoint_mismatch,
                  .after = specimen)

message("Compartment reassigned from the identifier in ",
        sum(otu$tissue_mismatch), " specimens; time point discordant in ",
        sum(otu$timepoint_mismatch), ".")

# Sequencing batch is almost perfectly confounded with enrolment period: each
# batch covers a contiguous range of patient_ID. Irrelevant to within-visit
# comparisons (the three compartments of a visit share a batch in 263 of 264
# triplets), but it must be accounted for in every between-patient analysis.
print(otu |>
        dplyr::summarise(patients = dplyr::n_distinct(patient_ID),
                         specimens = dplyr::n(),
                         id_min = min(patient_ID), id_max = max(patient_ID),
                         .by = batch))

# Check: relative abundances must sum to 100 per specimen.
row_sums <- rowSums(as.matrix(otu[, otu_cols]))
if (any(abs(row_sums - 100) > 1e-4)) {
  warning("Row sums far from 100 in ",
          sum(abs(row_sums - 100) > 1e-4), " specimens.")
} else {
  message("Relative abundances consistent: every row sums to 100.")
}

# Check: each visit has at most one specimen per compartment.
dup <- otu |>
  dplyr::count(visit_id, tissue_type) |>
  dplyr::filter(n > 1)
if (nrow(dup)) {
  warning("Compartments still duplicated within a visit: ", nrow(dup))
  print(dup)
} else {
  message("No duplicated compartment: one visit = at most one triplet.")
}

# --- 4. inflammatory markers --------------------------------------------
# Two differences from the OTU file, not to be confused:
#   - timepoint is a word here ("one".."five"), not a number;
#   - the CSV has 72 columns and 167 trailing rows that are entirely empty,
#     produced by surplus commas and line breaks.
TP_WORDS <- c(one = 1L, two = 2L, three = 3L, four = 4L, five = 5L)

infl <- readr::read_csv(
  file.path(PATHS$raw, "MicroNAV_Inflammatory.csv"),
  col_types = readr::cols(
    .default     = readr::col_character(),
    patient_id   = readr::col_double(),
    tracheostomy = readr::col_double(),
    il_1b        = readr::col_double(),
    il_6         = readr::col_double(),
    tnf_alpha    = readr::col_double()
  ),
  name_repair = "unique_quiet"
) |>
  dplyr::filter(!is.na(specimen_name)) |>
  dplyr::select(dplyr::where(~ !all(is.na(.x)))) |>
  dplyr::mutate(
    timepoint = unname(TP_WORDS[stringr::str_squish(timepoint)]),
    colonized = stringr::str_squish(colonized),          # fixes "yes "
    # The data dictionary states that "empty" conflates "not detected" and
    # "not recorded": it cannot be used as a negative.
    aureus_presence_raw = aureus_presence,
    aureus_presence = dplyr::na_if(aureus_presence, "empty"),
    # Same compartment correction as in the OTU file.
    tissue_type_file = tissue_type,
    id_tissue = tolower(stringr::str_extract(specimen_name, "[A-Za-z]+$")),
    tissue_type = factor(dplyr::coalesce(id_tissue, tissue_type_file),
                         levels = names(COMPARTMENTS)),
    visit_id = paste0("P", patient_id, "_T", timepoint)
  ) |>
  dplyr::select(-id_tissue) |>
  dplyr::rename(patient_ID = patient_id) |>
  dplyr::relocate(visit_id, .after = specimen_name)

stopifnot(nrow(infl) == 875, !anyNA(infl$timepoint))

# --- 5. clinical data ---------------------------------------------------
clinical <- readr::read_csv(
  file.path(PATHS$raw, "MicroNAV_Dataset.csv"),
  col_types = readr::cols(.default = readr::col_guess()),
  name_repair = "unique_quiet",
  guess_max = 141
) |>
  dplyr::mutate(
    vap_development = as.integer(vap_development),
    sex = factor(gender, levels = c(0, 1), labels = c("F", "M"))
  )

# Note for downstream scripts: died_hosp and died_icu in the clinical file
# have 100 missing values, whereas hospital_mortality in the OTU file is
# complete. Table 1 (04_table1.R) therefore takes mortality from the OTU file.
n_missing_death <- sum(is.na(clinical$died_hosp))
message("Note: died_hosp has ", n_missing_death,
        " missing values of ", nrow(clinical),
        "; mortality is taken from hospital_mortality in the OTU file.")

# --- 6. aggregation by genus --------------------------------------------
# Sum of the relative abundances of the OTUs belonging to the same genus.
# Long format: one row per specimen x genus, non-zero values only.
genus <- otu |>
  dplyr::select(specimen, visit_id, patient_ID, timepoint, tissue_type, batch,
                timepoint_character, pneumonia, vap, is_baseline,
                bacterial_load, dplyr::all_of(otu_cols)) |>
  tidyr::pivot_longer(dplyr::all_of(otu_cols),
                      names_to = "otu", values_to = "abundance") |>
  dplyr::filter(abundance > 0) |>
  dplyr::left_join(taxonomy[, c("otu", "phylum", "genus")], by = "otu") |>
  dplyr::summarise(
    abundance = sum(abundance),
    n_otu = dplyr::n(),
    .by = c(specimen, visit_id, patient_ID, timepoint, tissue_type, batch,
            timepoint_character, pneumonia, vap, is_baseline,
            bacterial_load, phylum, genus)
  )

message("Distinct genera: ", dplyr::n_distinct(genus$genus))

# --- 7. write out -------------------------------------------------------
arrow::write_parquet(clinical,  file.path(PATHS$data, "micronav_clinical.parquet"))
arrow::write_parquet(otu,       file.path(PATHS$data, "micronav_otu.parquet"))
arrow::write_parquet(taxonomy,  file.path(PATHS$data, "micronav_taxonomy.parquet"))
arrow::write_parquet(infl,      file.path(PATHS$data, "micronav_inflammatory.parquet"))
arrow::write_parquet(dictionary, file.path(PATHS$data, "micronav_dictionary.parquet"))
arrow::write_parquet(genus,     file.path(PATHS$data, "micronav_genus.parquet"))

message("\nWritten to ", PATHS$data, ":")
print(data.frame(
  file = c("micronav_clinical", "micronav_otu", "micronav_taxonomy",
           "micronav_inflammatory", "micronav_dictionary", "micronav_genus"),
  rows = c(nrow(clinical), nrow(otu), nrow(taxonomy),
           nrow(infl), nrow(dictionary), nrow(genus)),
  columns = c(ncol(clinical), ncol(otu), ncol(taxonomy),
              ncol(infl), ncol(dictionary), ncol(genus))
))
