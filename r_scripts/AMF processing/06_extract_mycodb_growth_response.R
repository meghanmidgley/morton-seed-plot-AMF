# =============================================================================
# 06_extract_mycodb_growth_response.R -- Extract a genus-level plant-growth-
#                                         response trait from MycoDB
# -----------------------------------------------------------------------------
# Inputs:   AMF/traits/trait references/MycoDB_version4.csv (fetched by
#           r_scripts/00_download_external_data.R)
# Outputs:  AMF/traits/mycodb_growth_response_by_genus.csv
# Requires: tidyverse, here
# =============================================================================
#
# Extract a genus-level plant-growth-response trait from MycoDB (Hoeksema et
# al. meta-analysis database of AM inoculation experiments), as an
# independent, much better-powered complement to the Sale et al. 2021
# isolate-level growth response already in AMF traits.csv.
#
# Restricted to single-genus AM inoculation studies under "clean" designs
# comparable to a controlled inoculation trial (no added non-AM microbes, no
# P/N fertilization, single fungal taxon, sterilized background soil, and the
# nonNforb host functional group) so the effect size isn't confounded by
# fertilization, microbial background, or host growth form. This trades
# sample size for interpretability -- most genera drop from hundreds of rows
# to single digits once these filters are applied.
#
# Effect sizes are combined per genus by inverse-variance weighting (standard
# fixed-effect meta-analysis practice), using MycoDB's own per-study sampling
# variance (ESTVAR1) rather than a simple mean, so studies with more
# precisely estimated effects count for more.
#
# MycoDB's FungalGenus2018 uses current AMF nomenclature (Rhizophagus,
# Funneliformis, Septoglomus, Sclerocystis are all post-2010 splits out of
# the old genus "Glomus"). Our own taxonomy.final.csv predates that split and
# calls all of these taxa "Glomus" -- we cannot currently tell which specific
# modern genus most of our Glomus-labeled taxon_units belong to. So those
# categories are pooled back into "Glomus" here to match our resolution, the
# same logic already used for the Claroideoglomus/Entrophospora synonym in
# script 4, at the cost of averaging over genera that are phylogenetically
# distinct from each other.

library(tidyverse)
library(here)  # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

data_dir   <- here("AMF")
traits_dir <- file.path(data_dir, "traits")

# fetched by r_scripts/00_download_external_data.R; was previously read from an
# out-of-project path (C:/Users/mmidgley/Downloads/MycoDB_version4.csv), which
# broke portability entirely -- now reads the in-project downloaded copy
mycodb <- read_csv(file.path(traits_dir, "trait references", "MycoDB_version4.csv"), show_col_types = FALSE)

modern_glomus_splits <- c("glomus", "rhizophagus", "funneliformis", "septoglomus", "sclerocystis", "dominikia")
our_genera <- c("Acaulospora", "Ambispora", "Archaeospora", "Claroideoglomus", "Diversispora",
                "Gigaspora", "Glomus", "Paraglomus", "Scutellospora")

filtered <- mycodb %>%
  filter(
    AM_single_genus  == "YES",
    FUNGROUP         == "nonNforb",
    NONMYCOCONTROL   == "none",
    NONMYCOCONTROL2  == "mics_not_added",
    FERTP            == "Pno",
    FERTN            == "Nno",
    INOC.COMPLEXITY  == "Single",
    STERILIZED       == "STERyes",
    !is.na(EFFECTSIZE1), !is.na(ESTVAR1)
  ) %>%
  mutate(genus_pooled = if_else(tolower(FungalGenus2018) %in% modern_glomus_splits,
                                 "Glomus", str_to_title(FungalGenus2018)))

message(nrow(filtered), " studies pass all design filters (of ", nrow(mycodb), " total rows in MycoDB)")

mycodb_growth_response <- filtered %>%
  filter(genus_pooled %in% our_genera) %>%
  mutate(w = 1 / ESTVAR1) %>%
  summarise(
    mycodb_n_studies         = n(),
    mycodb_growth_response   = sum(w * EFFECTSIZE1) / sum(w),   # inverse-variance-weighted mean
    mycodb_growth_response_se = sqrt(1 / sum(w)),
    .by = genus_pooled
  ) %>%
  dplyr::rename(genus = genus_pooled) %>%
  arrange(desc(mycodb_n_studies))

missing_genera <- setdiff(our_genera, mycodb_growth_response$genus)
message("Our genera with no MycoDB data under these filters (left as NA, not imputed): ",
        paste(missing_genera, collapse = ", "))

print(mycodb_growth_response, n = Inf)

write_csv(mycodb_growth_response, file.path(traits_dir, "mycodb_growth_response_by_genus.csv"))
message("\nWrote ", file.path(traits_dir, "mycodb_growth_response_by_genus.csv"))
message("Merge into AMF traits.csv by genus (respecting your Entrophospora/Claroideoglomus convention -- ",
        "this table uses Claroideoglomus, matching MaarjAM/Odriozola naming, not the Entrophospora synonym).")
