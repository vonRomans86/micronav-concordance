# MicroNAV: three-compartment concordance of the airway microbiome

Analysis code for a secondary analysis of the MicroNAV cohort (respiratory microbiome and
ventilator-associated pneumonia; 141 adults, intensive care unit in Chía, Colombia).

**Associated manuscript.** Romanelli A, Mascolo S (equal contribution). Under review; this
entry will be updated with the title and the DOI once the article is published. No findings are
reproduced here. All analyses are post hoc: the analysis plan
(`docs/statistical-analysis-plan.md`) was finalized after initial exploration of the dataset,
and the manuscript says so.

**The data are not here and cannot be shared by us.** MicroNAV version 1.1.1,
doi:10.13026/rtc6-cq72, is distributed by PhysioNet under the **PhysioNet Restricted Health Data
License 1.5.0**: to run this code, register with PhysioNet, complete the required training, sign
the PhysioNet Restricted Health Data Use Agreement 1.5.0, and place the downloaded archive in
`data-raw/` at the root of this repository. `R/00_setup.R` extracts it on the first run and
`R/01_build_data.R` verifies the SHA256 checksums.

**Licence.** Code: MIT (see `LICENSE`). It does not cover the data. Depositing this code is a
condition of clause 7 of the data licence.

**How to cite this code.** See `CITATION.cff`, which Zenodo reads when it archives a release.

Open `MicroNAV.Rproj` in RStudio: it sets the working directory to the repository root, which
every script assumes. `data-raw/`, `data/` and `output/` are created in the data root: the
repository root when `data-raw/` is placed there, otherwise two folders up (the authors' own
layout). None of them is committed.

## Layout

```
R/                  analysis scripts (run from the repository root)
  00_setup.R        paths, packages, graphical theme, helpers
  01_build_data.R   original CSV -> clean Parquet in data/
  02_concordance.R  concordance between compartments (point estimates)
  03_figures.R      figures 1-5 and S1-S3, in order of citation
  04_table1.R       Table 1
  05_sensitivity.R  complementary analyses (-> output/tables/sensitivity/)
  06_supplement.R   supplementary tables S2-S32 + manifest.json
  07_revision.R     main analyses: cluster bootstrap, batch-matched references,
                    paired difference, PERMANOVA by visit, mixed-model
                    Bland-Altman, detection, sensitivity analyses
  08_revision_exploratory.R  exploratory: load, time course, VAP
docs/
  statistical-analysis-plan.md  statistical analysis plan (post hoc)
build_supplement.js     builds the Supplementary Material (.docx)
ccs_supplement_map.json table numbering for one journal's submission format
make_dataset_xlsx.py    writes the Supplementary Dataset (.xlsx)
docx_to_markdown.py     plain-text rendering of a .docx
```

This repository holds code only. No results, no tables, no figures, no manuscript text and
no supplementary text are included; they are published with the article. Everything the scripts
produce is written to `output/`, which is not committed. `build_supplement.js` reads
the supplement text (`supplement_text.js`) and the STROBE checklist (`S1_strobe_checklist.tsv`)
from the folder named by `SUPPLEMENT_SOURCES` (default `../manuscript_sources/`).

## Run order

```r
source("R/01_build_data.R")   # rebuilds data/ from the original CSV files
source("R/02_concordance.R")
source("R/04_table1.R")       # Table 1, patient characteristics
source("R/05_sensitivity.R")  # Aitchison distance, label exclusion, participant flow
source("R/07_revision.R")     # main analyses (about 10 min: 5000 cluster bootstrap resamples)
source("R/08_revision_exploratory.R")  # exploratory analyses
source("R/03_figures.R")      # figures 1-5 and S1-S3, JPEG at 600 dpi
source("R/06_supplement.R")   # Supplementary Tables S2-S32 + manifest.json
```

The pipeline is deterministic: a rerun from `data-raw/` reproduces every result table exactly.

Then, with node, the `docx` package (9.16.2) and `uv`, build the supplement and the
Supplementary Dataset. The first argument is the data root (`.` if `data-raw/` is in the
repository, `../..` in the authors' layout):

```bash
NODE_PATH=<folder containing node_modules> node build_supplement.js <data root> supplement.docx ccs_supplement_map.json dataset.json
uv run --with openpyxl python make_dataset_xlsx.py dataset.json supplementary_dataset.xlsx
```

## Release and archiving

This repository is **private** while the associated manuscript is under double-anonymized
review, because `CITATION.cff` carries the authors' names, ORCIDs and affiliation. Making it
public before a decision would let a reviewer identify the authors, and publication cannot be
undone: forks, caches and mirrors survive a repository being made private again.

On acceptance, in this order:

1. Fill the remaining placeholders: the second author's affiliation in `CITATION.cff`, and the
   manuscript title and DOI in `CITATION.cff` and in the **Associated manuscript** note above.
2. Make the repository public (Settings -> General -> Danger Zone -> Change visibility).
3. Sign in to <https://zenodo.org> with GitHub, open **GitHub** in the account menu, and switch
   this repository on. Zenodo only lists public repositories, so step 2 has to come first.
4. Create a release on GitHub (`v1.0.0`, tag `v1.0.0`). Zenodo archives the tagged snapshot and
   mints a DOI, reading the metadata from `CITATION.cff`.
5. Add the Zenodo **concept DOI** (the one that always resolves to the newest version, not the
   version DOI) to the article's data-availability statement and to `CITATION.cff`, then commit
   that change.

Until then, the data-availability statement should say that the analysis code will be deposited
in a public archive with a DOI on publication, and can be supplied to the editor or reviewers on
request. Depositing the code is a condition of clause 7 of the PhysioNet data licence, which asks
for deposition, not for deposition before peer review.

## Packages

Core: `readr`, `dplyr`, `tidyr`, `stringr`, `purrr`, `tibble`, `ggplot2`, `arrow`, `forcats`,
`scales`, `patchwork`, `ragg`, `jsonlite`, `rlang`. Ecological analysis: `vegan` 2.7-8 and
`permute`. Mixed models: `lme4` 2.0-1, `glmmTMB` 1.1.14, `splines` (base R). Versions used are
recorded in `output/tables/revision/session_info_0[78].txt` (R 4.6.0).

```r
install.packages(c("readr", "dplyr", "tidyr", "stringr", "purrr", "tibble", "ggplot2",
                   "arrow", "forcats", "scales", "patchwork", "ragg", "jsonlite", "rlang",
                   "vegan", "permute", "lme4", "glmmTMB"))
```

## Notes

- Files in `data-raw/` are never modified. All cleaning happens in `R/01_build_data.R`; the
  labelling errors it corrects are listed in the supplementary material.
- Seed fixed at 20261213 in `R/00_setup.R`; 20261213 is also used for the cluster bootstrap,
  20261214 for permutations and 20261215 for the bacterial-load bootstrap. Seeds, replicate
  counts, convergence and package versions are written to `output/tables/revision/session_info_0[78].txt`.
- Shared constants (compartments, genera of interest, presence threshold, the 25 kit
  contaminant genera, seed, palette) live in `R/00_setup.R` only. Numbers quoted in
  supplementary footnotes are computed by `R/06_supplement.R`, never typed.
- Figures are written as JPEG at 600 dpi; to change the device, edit `save_figure()` in
  `R/00_setup.R`.
