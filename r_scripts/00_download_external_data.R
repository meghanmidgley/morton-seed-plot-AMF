# =============================================================================
# 00_download_external_data.R -- Fetch the 3 external trait-reference datasets
#                                 this pipeline depends on but does not own
# -----------------------------------------------------------------------------
# Inputs:   none (fetches from the internet)
# Outputs:  AMF/traits/trait references/MycoDB_version4.csv,
#           AMF/traits/trait references/DataRecord_1_CalculatedTraitMetrics_18Jun2024.csv,
#           AMF/traits/trait references/Odriozola et al 2026 supplement.xlsx
# Requires: here
# -----------------------------------------------------------------------------
# Run this once before 04_match_TraitAM.R, 05_impute_life_history_strategy.R,
# and 06_extract_mycodb_growth_response.R. Each file is only downloaded if not
# already present, so re-running this script is always a safe no-op.
#
# IMPORTANT, discovered while writing this script: none of the 3 source sites
# can currently be fetched by a plain, unauthenticated R download.file() call.
# Dryad (MycoDB, TraitAM) and Wiley (Odriozola) both serve a JS bot-
# verification challenge page instead of the real file on a scripted request
# -- with an HTTP 200 status, so the failure isn't visible from the status
# code alone. This script still attempts each download and validates the
# result actually looks like data rather than an HTML challenge page; when it
# fails (as it currently will, every time, run non-interactively), it prints
# the exact manual-download steps instead of silently writing a bad file. If
# these hosts change their bot-protection setup in the future, the automatic
# path will simply start succeeding with no changes needed here.
# =============================================================================

library(here)

traits_ref_dir <- here("AMF", "traits", "trait references")
dir.create(traits_ref_dir, showWarnings = FALSE, recursive = TRUE)

# Downloads `url` to `dest`, verifies the result isn't an HTML error/bot-
# challenge page (sniffed via the first bytes, since a blocked request from
# these hosts returns HTTP 200 with an HTML body, not a 4xx/5xx status), and
# returns TRUE/FALSE. Never leaves a partial or bad file behind on failure.
try_download <- function(url, dest, min_bytes = 500) {
  tmp <- paste0(dest, ".part")
  ok <- tryCatch({
    suppressWarnings(download.file(url, destfile = tmp, mode = "wb", quiet = TRUE))
    TRUE
  }, error = function(e) FALSE)

  if (!ok || !file.exists(tmp) || file.info(tmp)$size < min_bytes) {
    if (file.exists(tmp)) file.remove(tmp)
    return(FALSE)
  }

  first_bytes <- readBin(tmp, "raw", n = 200)
  looks_like_html <- any(first_bytes == as.raw(0x3c))  # "<" -- start of "<!doctype html" / "<html"
  if (looks_like_html) {
    file.remove(tmp)
    return(FALSE)
  }

  file.rename(tmp, dest)
  TRUE
}

fetch_or_instruct <- function(label, url, dest, manual_instructions) {
  if (file.exists(dest)) {
    message(label, ": already present at ", dest, " -- skipping.")
    return(invisible(TRUE))
  }
  message(label, ": attempting download from ", url, " ...")
  if (try_download(url, dest)) {
    message("  Success: wrote ", dest)
    return(invisible(TRUE))
  }
  message("  Could not fetch automatically (source site blocked the scripted request).")
  message("  MANUAL STEP REQUIRED:")
  message(manual_instructions)
  invisible(FALSE)
}

# 1. MycoDB (Chaudhary et al. 2016, Scientific Data; Dryad doi:10.5061/dryad.723m1) ----
fetch_or_instruct(
  "MycoDB",
  "https://datadryad.org/downloads/file_stream/104511",
  file.path(traits_ref_dir, "MycoDB_version4.csv"),
  paste0(
    "    1. Open https://datadryad.org/dataset/doi:10.5061/dryad.723m1 in a browser\n",
    "    2. Download 'MycoDB_version4.csv'\n",
    "    3. Save it to: ", file.path(traits_ref_dir, "MycoDB_version4.csv")
  )
)

# 2. TraitAM (Chaudhary et al. 2025, Scientific Data; Dryad doi:10.5061/dryad.6hdr7sr8z) ----
# Saved under its real filename (NOT the project's old "TraitAM database.csv"
# name) -- 04_match_TraitAM.R reads this exact filename. Column schema
# (good.names, genus, family, order, vol_mean, shape_median, color_most,
# investment_mean, orn_height_mean) is identical to what 04_match_TraitAM.R
# already expects -- confirmed directly against the live file, so no column-
# mapping fix was needed despite this being a newer/updated release of the
# database than the project's original source.
fetch_or_instruct(
  "TraitAM",
  "https://datadryad.org/downloads/file_stream/3985003",
  file.path(traits_ref_dir, "DataRecord_1_CalculatedTraitMetrics_18Jun2024.csv"),
  paste0(
    "    1. Open https://datadryad.org/dataset/doi:10.5061/dryad.6hdr7sr8z in a browser\n",
    "    2. Download 'DataRecord_1_CalculatedTraitMetrics_18Jun2024.csv'\n",
    "    3. Save it to: ", file.path(traits_ref_dir, "DataRecord_1_CalculatedTraitMetrics_18Jun2024.csv")
  )
)

# 3. Odriozola et al. 2026 life-history-strategy supplement (New Phytologist,
#    doi:10.1111/nph.71338, open access) ----
fetch_or_instruct(
  "Odriozola et al. 2026 supplement",
  "https://onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1111%2Fnph.71338&file=nph71338-sup-0002-TablesS1-S4.xlsx",
  file.path(traits_ref_dir, "Odriozola et al 2026 supplement.xlsx"),
  paste0(
    "    1. Open https://nph.onlinelibrary.wiley.com/doi/10.1111/nph.71338 in a browser\n",
    "    2. Find the Supporting Information section and download\n",
    "       'nph71338-sup-0002-TablesS1-S4.xlsx' (Table S1 is what's used)\n",
    "    3. Save it to: ", file.path(traits_ref_dir, "Odriozola et al 2026 supplement.xlsx")
  )
)
