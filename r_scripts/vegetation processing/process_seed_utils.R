# =============================================================================
# process_seed_utils.R
#
# Shared helper functions for all SeedData processing scripts (2018–2023).
# Source this file at the top of each individual season script; it does NOT
# load packages itself — the caller script is responsible for:
#   library(tidyverse); library(readxl)
#
# Entry point: process_seed_sheet()
# =============================================================================


# ── Constants shared across all years ─────────────────────────────────────────

# Four species where the scientific name in the Code sheet differs from the
# column name used in the seeding matrix.
SYNONYM_OVERRIDES <- c(
  KOEMAC = "Koeleria_pyramidata",
  OLIRIG = "Solidago_rigida",
  SYMNOV = "Symphyotrichum_novae.angliae",
  VERGIG = "Vernonia_altissima"
)


# =============================================================================
# LOOKUP BUILDERS
# =============================================================================

# Build the numeric (0–13) cover-class lookup table.
# Reads columns B–D of the "CC Key" tab from cc_key_file.
# Code 13 is overridden to avg 97.5 (range 95–100) as specified.
build_cc_key <- function(cc_key_file) {
  raw <- read_excel(cc_key_file, sheet = "CC Key", col_names = FALSE) %>%
    dplyr::slice(-1) %>%  # dplyr:: needed: if Biostrings/S4Vectors is loaded elsewhere in the
                           # session (e.g. an AMF processing script run earlier), it defines its
                           # own slice() generic for Rle objects that would otherwise shadow this
    select(2, 3, 4) %>%
    set_names(c("low_pct", "high_pct", "cc_code")) %>%
    mutate(
      low_pct  = as.numeric(low_pct),
      high_pct = as.numeric(high_pct),
      cc_code  = as.character(as.integer(cc_code))
    )
  raw %>%
    distinct(cc_code, .keep_all = TRUE) %>%
    mutate(avg_cover = (low_pct + high_pct) / 2) %>%
    mutate(
      low_pct   = if_else(cc_code == "13", 95,   low_pct),
      high_pct  = if_else(cc_code == "13", 100,  high_pct),
      avg_cover = if_else(cc_code == "13", 97.5, avg_cover)
    )
}

# Return a cc-to-average-cover converter function that closes over cc_key.
# The returned function converts a raw cell value (possibly with "F", "*",
# "XF" suffixes) to the midpoint % cover or "x" (seeded but absent).
make_cc_to_avg <- function(cc_key) {
  function(raw) {
    if (is.na(raw)) return(0)
    s <- str_trim(as.character(raw))
    if (s == "") return(0)
    # Starts with X (case-insensitive): seeded but absent from this quadrant
    if (str_detect(s, regex("^x", ignore_case = TRUE))) return("x")
    # Extract leading integer (strips "F", "*", spaces, etc.)
    code <- str_extract(s, "^\\d+")
    if (is.na(code)) return("x")    # unrecognised text → treat as "x"
    matched <- cc_key$avg_cover[cc_key$cc_code == code]
    if (length(matched) == 0) return("x")
    matched[1]
  }
}

# Build a lookup that maps 6-letter species codes → matrix column names.
# Reads from the "Plant_traits" tab of traits_file so that it works even
# when the veg_file does not have its own "Code" sheet (2020 onwards).
build_code_lookup <- function(traits_file) {
  read_excel(traits_file, sheet = "Plant_traits") %>%
    select(CODE, `Scientific Name`) %>%
    filter(!is.na(CODE)) %>%
    mutate(
      matrix_name = str_replace_all(`Scientific Name`, " ", "_"),
      matrix_name = case_when(
        CODE %in% names(SYNONYM_OVERRIDES) ~ SYNONYM_OVERRIDES[CODE],
        TRUE ~ matrix_name
      )
    )
}

# Same lookup, but built from the veg_file's OWN "Code" sheet instead of
# Plant_tra.xlsx's "Plant_traits" tab. Only the 2018-early-summer sheet uses
# this variant (its workbook carries its own Code sheet and predates the
# later years' convention of sourcing this lookup from Plant_tra.xlsx).
build_code_lookup_from_veg_sheet <- function(veg_file) {
  read_excel(veg_file, sheet = "Code") %>%
    select(`Scientific Name`, CODE) %>%
    filter(!is.na(CODE)) %>%
    mutate(
      matrix_name = str_replace_all(`Scientific Name`, " ", "_"),
      matrix_name = case_when(
        CODE %in% names(SYNONYM_OVERRIDES) ~ SYNONYM_OVERRIDES[CODE],
        TRUE ~ matrix_name
      )
    )
}

# Helper: translate a 6-letter code to its matrix column name.
code_to_matrix_name <- function(code6, code_lookup) {
  matched <- code_lookup$matrix_name[code_lookup$CODE == code6]
  if (length(matched) == 0) return(NA_character_)
  matched[1]
}

# Load the 127-species column order from the matrix file.
load_species_cols <- function(matrix_file) {
  raw <- read_csv(matrix_file, col_names = FALSE, show_col_types = FALSE)
  as.character(raw[1, 5:ncol(raw)])
}


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

# Average two quadrant cover values.
# If both are "x" → "x".  Otherwise treat "x" as 0 and return numeric average.
avg_quadrants <- function(v1, v2) {
  x1 <- identical(v1, "x"); x2 <- identical(v2, "x")
  if (x1 && x2) return("x")
  n1 <- if (x1) 0 else suppressWarnings(as.numeric(v1))
  n2 <- if (x2) 0 else suppressWarnings(as.numeric(v2))
  as.character((n1 + n2) / 2)
}

# Classify the content of the "Genus_Level" column (col 20) in a header row.
# Returns one of:
#   "none"   – empty / NA
#   "genus"  – genus-level identification (e.g. "CX sp", "SENsp", "SEN SP.",
#              "Senna sp.", "*Senna sp.")
#   "bapaus" – Baptisia australis (add as 128th species column)
#   "ignore" – a 16th seeded species from the 127-species list (user: ignore)
classify_col20 <- function(label) {
  if (is.na(label) || str_trim(label) == "") return("none")
  # Strip leading non-letter characters (e.g. the observer note marker "*")
  # before classifying
  clean <- str_to_upper(str_replace(str_trim(label), "^[^A-Z]+", ""))
  if (clean == "") return("none")
  if (clean == "BAPAUS") return("bapaus")
  # Genus labels contain "SP" or "SPP" (optionally followed by ".") anywhere
  # after the first letter — covers "CX SP", "SENSP", "SEN SP.", "SENNA SP.",
  # "SEN SPP.", etc.
  if (str_detect(clean, "\\s*SPP?\\.?\\s*$")) return("genus")
  return("ignore")
}


# =============================================================================
# PER-PLOT PARSER
# =============================================================================
# Extracts one tidy row for a single seed plot starting at header row i.
# Returns NULL for control plots (pair_code is NA).

parse_plot <- function(i, raw_data, cc_to_avg_fn, species_cols, code_lookup,
                        quadrant_ids, genus_detection_mode = "na_detection") {

  header_row <- raw_data[i, ]

  # ── Plot metadata ──────────────────────────────────────────────────────────
  plot_id      <- as.integer(header_row[[1]])
  species_code <- as.character(header_row[[3]])
  pd_fd_code   <- str_extract(species_code, "^[A-Z]{2}")
  planted_pd   <- substr(pd_fd_code, 1, 1)
  planted_fd   <- substr(pd_fd_code, 2, 2)
  pair_code    <- str_extract(species_code, "^[A-Z]{2}\\.[0-9]+")
  if (is.na(pair_code)) return(NULL)   # control plot

  # ── Find quadrant data rows ────────────────────────────────────────────────
  # Scan the rows immediately following the header, collecting NW / SW rows
  # identified by col 3. Stop once all expected quadrants are found or after
  # scanning 4 rows (enough for header + NW + SW + Notes).
  quad_rows <- list()
  for (offset in 1:4) {
    if ((i + offset) > nrow(raw_data)) break
    row_type <- as.character(raw_data[i + offset, 3])
    if (row_type %in% quadrant_ids) {
      quad_rows[[row_type]] <- raw_data[i + offset, ]
    }
    if (length(quad_rows) == length(quadrant_ids)) break  # all quadrants found
  }

  # ── Genus-level identification (col 20) ───────────────────────────────────
  genus_label_raw <- as.character(header_row[[20]])
  col20_type      <- classify_col20(genus_label_raw)

  # Which of the 15 species positions (1-indexed within cols 5-19) belong to
  # the genus group? Two detection methods are supported (genus_detection_mode):
  #   "na_detection" (default, used from 2019 onward) -- detect genus-group
  #     membership directly from the data rows: any position whose cover
  #     value is NA in EVERY surveyed quadrant is a genus-group member. This
  #     works because observers leave those cells blank and record only the
  #     pooled genus cover in col 20. Chosen because later years' genus
  #     labels may use full genus names (e.g. "Senna sp.") rather than a
  #     2-letter code prefix, so there's no reliable code prefix to match on.
  #   "code_prefix" (2018-early-summer only) -- extract the genus label's
  #     leading letters (e.g. "CX" from "CX sp") and match it against the
  #     6-letter species codes' own prefix (e.g. "CXGRAV" starts with "CX").
  #     This is how the original 2018-early-summer script (predating this
  #     shared utils file) identified genus-group members; kept as an
  #     explicit option, rather than silently switched to "na_detection", so
  #     2018-early-summer output stays byte-identical to its original script.
  species_codes_in_plot <- as.character(header_row[5:19])
  genus_positions <- if (col20_type == "genus") {
    if (genus_detection_mode == "code_prefix") {
      genus_prefix <- str_extract(str_to_upper(str_trim(genus_label_raw)), "^[A-Z]+")
      which(str_starts(str_to_upper(species_codes_in_plot), genus_prefix))
    } else {
      which(sapply(seq_len(15), function(j) {
        all(sapply(quadrant_ids, function(q) is.na(quad_rows[[q]][[j + 4]])))
      }))
    }
  } else integer(0)

  # ── Plot-level summary CC values (total, planted, weed) ───────────────────
  # Average across quadrants (or single value for 2020)
  avg_summary_col <- function(col_idx) {
    vals <- map_chr(quadrant_ids, function(q) {
      as.character(cc_to_avg_fn(quad_rows[[q]][[col_idx]]))
    })
    if (length(vals) == 1) return(vals[1])
    avg_quadrants(vals[1], vals[2])
  }
  total_cover      <- avg_summary_col(4)
  total_planted_cc <- avg_summary_col(21)
  total_weed_cc    <- avg_summary_col(22)

  # ── Per-species CC values ──────────────────────────────────────────────────
  # For each of the 15 species slots (cols 5–19):
  get_species_cover <- function(j) {
    col_idx <- j + 4   # cols 5-19 → positions 1-15 → col indices 5-19
    vals <- map_chr(quadrant_ids, function(q) {
      val <- quad_rows[[q]][[col_idx]]
      # NA in a genus-group position: cover comes from col 20, mark as NA here
      if (is.na(val) && j %in% genus_positions) return(NA_character_)
      if (is.na(val)) return("x")
      as.character(cc_to_avg_fn(val))
    })
    if (length(vals) == 1) {
      if (is.na(vals[1])) return(NA_character_); return(vals[1])
    }
    if (is.na(vals[1]) && is.na(vals[2])) return(NA_character_)
    avg_quadrants(
      if (is.na(vals[1])) "0" else vals[1],
      if (is.na(vals[2])) "0" else vals[2]
    )
  }
  cover_values <- map_chr(seq_len(15), get_species_cover)

  # ── Distribute genus-level cover ──────────────────────────────────────────
  if (col20_type == "genus" && length(genus_positions) > 0) {
    genus_vals <- map_chr(quadrant_ids, function(q) {
      as.character(cc_to_avg_fn(quad_rows[[q]][[20]]))
    })
    genus_avg <- if (length(genus_vals) == 1) genus_vals[1] else
      avg_quadrants(genus_vals[1], genus_vals[2])

    per_species <- if (identical(genus_avg, "x")) "x" else
      as.character(suppressWarnings(as.numeric(genus_avg)) / length(genus_positions))

    for (j in genus_positions) cover_values[j] <- per_species
  }

  # Remaining NAs (outside genus groups) → "x"
  cover_values[is.na(cover_values)] <- "x"

  # ── BAPAUS cover (col 20 when col20_type == "bapaus") ─────────────────────
  bapaus_cover <- if (col20_type == "bapaus") {
    bvals <- map_chr(quadrant_ids, function(q) {
      as.character(cc_to_avg_fn(quad_rows[[q]][[20]]))
    })
    if (length(bvals) == 1) bvals[1] else avg_quadrants(bvals[1], bvals[2])
  } else "0"

  # ── Build 128-species cover vector ────────────────────────────────────────
  all_species_cover <- set_names(
    rep("0", length(species_cols) + 1),
    c(species_cols, "BAPAUS")
  )
  matrix_names <- map_chr(species_codes_in_plot, ~ code_to_matrix_name(.x, code_lookup))
  for (j in seq_along(matrix_names)) {
    nm <- matrix_names[j]
    if (!is.na(nm) && nm %in% species_cols) {
      all_species_cover[[nm]] <- cover_values[j]
    }
  }
  all_species_cover[["BAPAUS"]] <- bapaus_cover

  # ── Assemble row ──────────────────────────────────────────────────────────
  bind_cols(
    tibble(
      plot_id          = plot_id,
      pair_code        = pair_code,
      planted_pd       = planted_pd,
      planted_fd       = planted_fd,
      total_cover      = total_cover,
      total_planted_cc = total_planted_cc,
      total_weed_cc    = total_weed_cc
    ),
    as_tibble_row(as.list(all_species_cover))
  )
}


# =============================================================================
# MAIN ENTRY POINT
# =============================================================================

process_seed_sheet <- function(
  veg_file,          # Path to the year's .xlsx file
  sheet_name,        # Name of the sheet to process
  quadrant_ids,      # e.g. c("NW","SW") or c("SW") for 2020
  has_notes_row,     # TRUE if each plot group has a 4th Notes row (2019+)
  output_file,       # Destination CSV path
  matrix_file,       # matrix.of.planted.species_alt.csv
  traits_file,       # Plant_tra.xlsx
  cc_key_file = NULL,                     # File with CC Key tab; defaults to veg_file itself
  genus_detection_mode = "na_detection",  # "na_detection" (default) or "code_prefix" (2018-early-summer only) -- see parse_plot()
  code_lookup_source = "traits_file"      # "traits_file" (default, Plant_tra.xlsx) or "veg_file_code_sheet" (2018-early-summer only)
) {

  if (is.null(cc_key_file)) cc_key_file <- veg_file

  message("Processing ", sheet_name, " from ", basename(veg_file), " ...")

  # ── Build lookups ──────────────────────────────────────────────────────────
  cc_key      <- build_cc_key(cc_key_file)
  cc_to_avg   <- make_cc_to_avg(cc_key)
  code_lookup <- if (code_lookup_source == "veg_file_code_sheet") {
    build_code_lookup_from_veg_sheet(veg_file)
  } else {
    build_code_lookup(traits_file)
  }
  species_cols <- load_species_cols(matrix_file)

  # ── Load raw survey data ───────────────────────────────────────────────────
  raw_data <- read_excel(veg_file, sheet = sheet_name, col_names = FALSE)

  # Identify rows where col 2 == "Seed" (these are plot header rows)
  seed_header_rows <- which(raw_data[[2]] == "Seed")

  # ── Parse each plot ────────────────────────────────────────────────────────
  seed_plot_data <- map_dfr(
    seed_header_rows,
    parse_plot,
    raw_data     = raw_data,
    cc_to_avg_fn = cc_to_avg,
    species_cols = species_cols,
    code_lookup  = code_lookup,
    quadrant_ids = quadrant_ids,
    genus_detection_mode = genus_detection_mode
  )

  # ── Assemble final output ─────────────────────────────────────────────────
  all_species_cols <- c(species_cols, "BAPAUS")

  output <- seed_plot_data %>%
    dplyr::rename(`Plot ID` = plot_id) %>%  # dplyr:: needed in case Biostrings/S4Vectors is loaded elsewhere in the session
    select(`Plot ID`, all_of(all_species_cols)) %>%
    arrange(`Plot ID`)

  # ── Spot-checks ────────────────────────────────────────────────────────────
  # Expected plot count
  n <- nrow(output)
  if (n != 72)
    warning("Expected 72 seed plots but found ", n, ".")
  else
    message("Check passed: 72 seed plots written.")

  # ── Write output ───────────────────────────────────────────────────────────
  write_csv(output, output_file)
  message(
    "Done.\n",
    "  Plots: ", nrow(output), "  |  Columns: ", ncol(output), "\n",
    "  Output: ", output_file
  )

  invisible(output)
}


# =============================================================================
# 2024+ FORMAT SUPPORT
# =============================================================================
# From 2024 onward the survey workbooks use a new SeedDS sheet layout:
#
#   Col  1   : Plot ID
#   Col  2   : "Seed" (header rows) or blank
#   Col  3   : Rep number (e.g. "LL.653844.rep1") or quadrant ("NW","SW","Notes")
#   Col  4   : "Total CC" in header / total CC value in quadrant rows
#   Cols 5-20: 6-letter species codes in header / CC values in quadrant rows
#   Col  21  : "CC 15" in header  / total planted CC in quadrant rows
#   Col  22  : "CC weed" in header / weed CC in quadrant rows
#
# Species are listed as 6-letter codes for ONLY the seeded species (≤ 16),
# including BAPAUS when present.  Non-seeded species get "0" in the output.

# Parse one seed plot from a 2024+ SeedDS sheet.
parse_plot_new <- function(i, raw_data, cc_to_avg_fn, species_cols, code_lookup,
                            quadrant_ids) {
  header_row <- raw_data[i, ]

  plot_id  <- suppressWarnings(as.integer(header_row[[1]]))
  rep_num  <- as.character(header_row[[3]])

  # Skip CONTROL plots
  if (is.na(rep_num) || str_to_upper(str_trim(rep_num)) == "CONTROL") return(NULL)
  pd_fd_code <- str_extract(rep_num, "^[A-Z]{2}")
  if (is.na(pd_fd_code)) return(NULL)

  planted_pd <- substr(pd_fd_code, 1, 1)
  planted_fd <- substr(pd_fd_code, 2, 2)

  # Species codes and matrix name mapping (cols 5-20)
  raw_codes    <- as.character(unlist(header_row[5:20]))
  matrix_names <- sapply(raw_codes, function(code) {
    if (is.na(code) || code == "") return(NA_character_)
    if (str_to_upper(str_trim(code)) == "BAPAUS") return("BAPAUS")
    code_to_matrix_name(code, code_lookup)
  })

  # Collect quadrant rows
  quad_rows <- list()
  for (offset in 1:4) {
    if ((i + offset) > nrow(raw_data)) break
    row_type <- as.character(raw_data[i + offset, 3])
    if (row_type %in% quadrant_ids) quad_rows[[row_type]] <- raw_data[i + offset, ]
    if (length(quad_rows) == length(quadrant_ids)) break
  }
  if (length(quad_rows) == 0) return(NULL)

  # Average a summary column (same logic as old parser)
  avg_col <- function(col_idx) {
    vals <- map_chr(quadrant_ids, function(q)
      as.character(cc_to_avg_fn(quad_rows[[q]][[col_idx]])))
    if (length(vals) == 1) vals[1] else avg_quadrants(vals[1], vals[2])
  }

  total_cover      <- avg_col(4)   # total CC for the quadrant(s)
  total_planted_cc <- avg_col(21)  # CC 15 (seeded species total)
  total_weed_cc    <- avg_col(22)  # weed CC

  # Per-species CC values (cols 5-20)
  cover_values <- map_chr(5:20, function(col_idx) {
    vals <- map_chr(quadrant_ids, function(q) {
      val <- quad_rows[[q]][[col_idx]]
      if (is.na(val)) return("x")
      as.character(cc_to_avg_fn(val))
    })
    if (length(vals) == 1) vals[1] else avg_quadrants(vals[1], vals[2])
  })

  # Build 128-species cover vector; non-seeded species default to "0"
  all_species_cover <- set_names(
    rep("0", length(species_cols) + 1),
    c(species_cols, "BAPAUS")
  )
  for (j in seq_along(matrix_names)) {
    nm <- matrix_names[j]
    if (!is.na(nm) && nm %in% names(all_species_cover))
      all_species_cover[[nm]] <- cover_values[j]
  }

  bind_cols(
    tibble(
      plot_id          = plot_id,
      pair_code        = rep_num,     # kept verbatim, e.g. "LL.653844.rep1"
      planted_pd       = planted_pd,
      planted_fd       = planted_fd,
      total_cover      = total_cover,
      total_planted_cc = total_planted_cc,
      total_weed_cc    = total_weed_cc
    ),
    as_tibble_row(as.list(all_species_cover))
  )
}

# Main entry point for 2024+ files.
# Mirrors process_seed_sheet() but reads SeedDS instead of the matrix file.
process_seed_sheet_new <- function(
  veg_file,          # Path to the year's .xlsx file
  sheet_name,        # Typically "SeedDS"
  quadrant_ids,      # c("NW","SW")
  output_file,       # Destination CSV path
  matrix_file,       # matrix.of.planted.species_alt.csv (for column ordering)
  traits_file        # Plant_tra.xlsx
) {
  message("Processing ", sheet_name, " from ", basename(veg_file), " ...")

  cc_key       <- build_cc_key(veg_file)           # CC Key tab in same file
  cc_to_avg    <- make_cc_to_avg(cc_key)
  code_lookup  <- build_code_lookup(traits_file)
  species_cols <- load_species_cols(matrix_file)

  raw_data <- read_excel(veg_file, sheet = sheet_name, col_names = FALSE)

  seed_header_rows <- which(as.character(raw_data[[2]]) == "Seed")

  seed_plot_data <- map_dfr(
    seed_header_rows,
    parse_plot_new,
    raw_data     = raw_data,
    cc_to_avg_fn = cc_to_avg,
    species_cols = species_cols,
    code_lookup  = code_lookup,
    quadrant_ids = quadrant_ids
  )

  all_species_cols <- c(species_cols, "BAPAUS")

  output <- seed_plot_data %>%
    dplyr::rename(`Plot ID` = plot_id) %>%  # dplyr:: needed in case Biostrings/S4Vectors is loaded elsewhere in the session
    select(`Plot ID`, all_of(all_species_cols)) %>%
    arrange(`Plot ID`)

  n <- nrow(output)
  if (!n %in% c(72L, 78L)) warning("Unexpected plot count: ", n, " (expected 72 or 78).")
  else message("Check passed: ", n, " seed plots written.")

  write_csv(output, output_file)
  message("Done.\n  Plots: ", nrow(output), "  |  Columns: ", ncol(output),
          "\n  Output: ", output_file)

  invisible(output)
}
