# =============================================================================
# 01_process_seasonal_cover.R
#
# Processes all 4 seasonal seed-plot vegetation cover surveys (2018 early &
# late summer, 2021 early & late summer) into per-season, plot-level cover
# tables, using the shared process_seed_sheet() parser in
# process_seed_utils.R. One row per season below defines that season's
# file/sheet/quirks; process_seed_sheet() is then called once per row.
#
# Consolidates 4 formerly-separate scripts:
#   1 process_2018_early_summer.R, process_2018_late_summer.R,
#   process_2021_early_summer.R, process_2021_late_summer.R
# The 2018-early-summer script predated process_seed_utils.R and used two
# genuinely different mechanisms internally (see `genus_detection_mode` and
# `code_lookup_source` below) -- these are passed explicitly per season,
# never inferred, so this consolidation changes no season's output. Verified
# by diffing this script's output against the 4 original scripts' output
# (see git history / PR description for the verification results).
#
# Inputs:   vegetation/VegetationCover.2018.xlsx, vegetation/VegetationCover.2021.xlsx,
#           vegetation/matrix.of.planted.species_alt.csv, vegetation/traits/Plant_tra.xlsx
# Outputs:  vegetation/VegetationCover.2018.05.processed.csv, .2018.09.,
#           .2021.06., .2021.08.processed.csv
# Requires: tidyverse, readxl, here
# =============================================================================

library(tidyverse)
library(readxl)
library(here)

data_dir   <- here("vegetation")
script_dir <- here("r_scripts", "vegetation processing")
source(file.path(script_dir, "process_seed_utils.R"))

matrix_file  <- file.path(data_dir, "matrix.of.planted.species_alt.csv")
traits_file  <- file.path(data_dir, "traits", "Plant_tra.xlsx")
file_2018    <- file.path(data_dir, "VegetationCover.2018.xlsx")
file_2021    <- file.path(data_dir, "VegetationCover.2021.xlsx")

# One row per season. quadrant_ids is c("NW", "SW") for all 4 current
# seasons, so it's applied as a shared constant below rather than a column.
seasons <- tribble(
  ~season,             ~veg_file,  ~sheet_name,        ~has_notes_row, ~cc_key_file, ~genus_detection_mode, ~code_lookup_source,      ~output_file,
  "2018_early_summer", file_2018,  "SeedData2018.05",  FALSE,          NA_character_, "code_prefix",         "veg_file_code_sheet",    file.path(data_dir, "VegetationCover.2018.05.processed.csv"),
  "2018_late_summer",  file_2018,  "SeedData2018.09",  FALSE,          NA_character_, "na_detection",        "traits_file",            file.path(data_dir, "VegetationCover.2018.09.processed.csv"),
  "2021_early_summer", file_2021,  "SeedData2021.06",  TRUE,           file_2018,     "na_detection",        "traits_file",            file.path(data_dir, "VegetationCover.2021.06.processed.csv"),
  "2021_late_summer",  file_2021,  "SeedData2021.08",  TRUE,           file_2018,     "na_detection",        "traits_file",            file.path(data_dir, "VegetationCover.2021.08.processed.csv"),
)

for (i in seq_len(nrow(seasons))) {
  s <- seasons[i, ]
  message("\n=== Season: ", s$season, " ===")
  process_seed_sheet(
    veg_file              = s$veg_file,
    sheet_name            = s$sheet_name,
    quadrant_ids          = c("NW", "SW"),
    has_notes_row         = s$has_notes_row,
    output_file           = s$output_file,
    matrix_file           = matrix_file,
    traits_file           = traits_file,
    cc_key_file           = if (is.na(s$cc_key_file)) NULL else s$cc_key_file,
    genus_detection_mode  = s$genus_detection_mode,
    code_lookup_source    = s$code_lookup_source
  )
}
