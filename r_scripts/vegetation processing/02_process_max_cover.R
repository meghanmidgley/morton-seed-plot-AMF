# =============================================================================
# 02_process_max_cover.R
# -----------------------------------------------------------------------------
# Inputs:   vegetation/VegetationCover.2018.05/.09.processed.csv,
#           vegetation/VegetationCover.2021.06/.08.processed.csv
#           (produced by 01_process_seasonal_cover.R)
# Outputs:  vegetation/VegetationCover.2018.max.processed.csv,
#           vegetation/VegetationCover.2021.max.processed.csv
# Requires: tidyverse, here
# -----------------------------------------------------------------------------
# Purpose: For each year (2018, 2021), merge the spring (early-summer) and
#          fall (late-summer) processed vegetation files into a single
#          per-plot table, where each species' cover is whichever of the
#          two survey values is greater. "x" (seeded but not observed in
#          either quadrant) is treated as 0 for this comparison.
#
# Output columns: Plot ID, then the species/BAPAUS columns (max of spring
# and fall cover for that plot).
# =============================================================================


# ── Load packages ─────────────────────────────────────────────────────────────
library(tidyverse)
library(here)  # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory


# ── Define file paths ─────────────────────────────────────────────────────────
data_dir <- here("vegetation")


# =============================================================================
# Merge one year's spring + fall processed files into a per-plot max-cover table
# =============================================================================
merge_max_cover <- function(spring_file, fall_file, output_file) {

  spring <- read_csv(spring_file, show_col_types = FALSE)
  fall   <- read_csv(fall_file,   show_col_types = FALSE)

  species_cols <- setdiff(names(spring), "Plot ID")
  if (!setequal(species_cols, setdiff(names(fall), "Plot ID"))) {
    warning("Spring and fall species columns differ for ", basename(spring_file),
            " vs ", basename(fall_file), " — using their intersection.")
    species_cols <- intersect(species_cols, setdiff(names(fall), "Plot ID"))
  }

  plot_ids <- intersect(spring[["Plot ID"]], fall[["Plot ID"]])
  if (length(plot_ids) != nrow(spring) || length(plot_ids) != nrow(fall)) {
    warning("Plot ID mismatch between spring (", nrow(spring), " plots) and fall (",
            nrow(fall), " plots) — merged result has ", length(plot_ids), " plots.")
  }

  # ── Take the max cover per species, treating "x" as 0 ──────────────────────
  cover_max <- map_dfc(species_cols, function(sp) {
    spring_val <- if_else(spring[[sp]] == "x", 0, suppressWarnings(as.numeric(spring[[sp]])))
    fall_val   <- if_else(fall[[sp]]   == "x", 0, suppressWarnings(as.numeric(fall[[sp]])))
    tibble(!!sp := pmax(
      spring_val[match(plot_ids, spring[["Plot ID"]])],
      fall_val[match(plot_ids, fall[["Plot ID"]])]
    ))
  })

  output <- bind_cols(tibble(`Plot ID` = plot_ids), cover_max) %>%
    arrange(`Plot ID`)

  write_csv(output, output_file)
  message(
    "Done.\n",
    "  Plots written: ", nrow(output), "\n",
    "  Output columns: ", ncol(output), "\n",
    "  Output saved to: ", output_file
  )

  invisible(output)
}


# =============================================================================
# Run for 2018 and 2021
# =============================================================================
merge_max_cover(
  spring_file = file.path(data_dir, "VegetationCover.2018.05.processed.csv"),
  fall_file   = file.path(data_dir, "VegetationCover.2018.09.processed.csv"),
  output_file = file.path(data_dir, "VegetationCover.2018.max.processed.csv")
)

merge_max_cover(
  spring_file = file.path(data_dir, "VegetationCover.2021.06.processed.csv"),
  fall_file   = file.path(data_dir, "VegetationCover.2021.08.processed.csv"),
  output_file = file.path(data_dir, "VegetationCover.2021.max.processed.csv")
)
