# =============================================================================
# 03_process_veg_abundance_table.R
# -----------------------------------------------------------------------------
# Inputs:   vegetation/matrix.of.planted.species_alt.csv,
#           vegetation/VegetationCover.2018.max.processed.csv,
#           vegetation/VegetationCover.2021.max.processed.csv
#           (produced by 02_process_max_cover.R)
# Outputs:  Veg_abundance.csv (repo root)
# Requires: tidyverse, here
# -----------------------------------------------------------------------------
# Builds a single sample x species plant-cover abundance table across all
# three survey years (2016, 2018, 2021), in the same format as
# AMF_abundance.csv (sample column + one column per taxon), using the
# same sample nomenclature ("F<Plot ID>.<2-digit year>", e.g. "F10.16").
#
#   - 2016: no vegetation survey exists yet (plots were just seeded). Per
#     project assumption, each plot's 15 seeded species is assigned equal
#     relative cover (100/15 = 6.667%); every non-seeded species (incl.
#     BAPAUS, which was not part of the original 15-species mix) is 0.
#     Source: matrix.of.planted.species_alt.csv, type == "Seed" rows.
#   - 2018 / 2021: per-plot max of the spring and fall surveyed cover for
#     each species -- VegetationCover.<year>.max.processed.csv, already
#     produced by 02_process_max_cover.R.
#
# Columns: sample, then the 127 seeded-species columns plus BAPAUS (same
# column set/order as the season-level processed files).
# =============================================================================

library(tidyverse)
library(here)  # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

data_dir <- here("vegetation")

matrix_file      <- file.path(data_dir, "matrix.of.planted.species_alt.csv")
cover_2018_file  <- file.path(data_dir, "VegetationCover.2018.max.processed.csv")
cover_2021_file  <- file.path(data_dir, "VegetationCover.2021.max.processed.csv")
output_file      <- here("Veg_abundance.csv")  # repo root -- one of the manuscript's 4 deliverable tables


# =============================================================================
# STEP 1: Canonical species column order (from the 2018 max-cover file, which
# already carries Plot ID + 127 species + BAPAUS in the pipeline's standard
# order)
# =============================================================================
cover_2018 <- read_csv(cover_2018_file, show_col_types = FALSE)
cover_2021 <- read_csv(cover_2021_file, show_col_types = FALSE)

species_cols <- setdiff(names(cover_2018), "Plot ID")
stopifnot(setequal(species_cols, setdiff(names(cover_2021), "Plot ID")))


# =============================================================================
# STEP 2: 2016 -- uniform cover across each plot's 15 seeded species
# =============================================================================
matrix_raw <- read_csv(matrix_file, show_col_types = FALSE)
seed_species_cols <- setdiff(names(matrix_raw), c("plot", "type", "year", "Code"))
stopifnot(setequal(seed_species_cols, setdiff(species_cols, "BAPAUS")))

seed_2016 <- matrix_raw %>%
  filter(type == "Seed") %>%
  select(plot, all_of(seed_species_cols)) %>%
  dplyr::rename(`Plot ID` = plot)  # dplyr:: needed in case Biostrings/S4Vectors is loaded elsewhere in the session

n_seeded <- seed_2016 %>% select(all_of(seed_species_cols)) %>% rowSums()
stopifnot(all(n_seeded == 15))  # every seed plot has exactly 15 seeded species

seed_2016 <- seed_2016 %>%
  mutate(across(all_of(seed_species_cols), ~ if_else(.x == 1, 100 / 15, 0))) %>%
  mutate(BAPAUS = 0) %>%
  select(`Plot ID`, all_of(species_cols))


# =============================================================================
# STEP 3: Assemble sample IDs and stack all three years
# =============================================================================
to_sample_table <- function(df, year_suffix) {
  df %>%
    arrange(`Plot ID`) %>%
    mutate(sample = paste0("F", `Plot ID`, ".", year_suffix)) %>%
    select(sample, all_of(species_cols))
}

abundance <- bind_rows(
  to_sample_table(seed_2016, "16"),
  to_sample_table(cover_2018, "18"),
  to_sample_table(cover_2021, "21")
)

stopifnot(!anyNA(abundance), !any(duplicated(abundance$sample)))

write_csv(abundance, output_file)
message(
  "Done.\n",
  "  Samples written: ", nrow(abundance), "\n",
  "  Columns: ", ncol(abundance), "\n",
  "  Output: ", output_file
)
