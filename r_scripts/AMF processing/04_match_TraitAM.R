# =============================================================================
# 04_match_TraitAM.R -- Match AMF taxon_units to TraitAM spore trait data
# -----------------------------------------------------------------------------
# Inputs:   AMF/taxonomy.final.csv, AMF/phylogeny/maarjam_database_SSU_TYPE.fasta,
#           AMF/traits/trait references/TraitAM database.csv (fetched by
#           r_scripts/00_download_external_data.R), AMF_abundance.csv (repo root)
# Outputs:  AMF/traits/trait_coverage_report.csv
# Requires: tidyverse, Biostrings, here
# Notes:    Quantifies coverage (by taxon count AND by total read abundance)
#           before deciding how to handle taxa TraitAM doesn't cover.
# =============================================================================

library(tidyverse)
library(Biostrings)  # reads MaarjAM's reference sequence headers (authoritative genus/family per VTX)
library(here)         # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

data_dir   <- here("AMF")
traits_dir <- file.path(data_dir, "traits")
phylo_dir  <- file.path(data_dir, "phylogeny")

# 1. Rebuild our taxonomy + taxon_unit + species epithet (where one exists) ----

taxonomy <- read_csv(file.path(data_dir, "taxonomy.final.csv"), show_col_types = FALSE) %>%
  select(-1) %>%
  dplyr::rename(accession = names) %>%
  mutate(
    vtx           = str_extract(genus, "VTX\\d+"),
    is_generic_sp = str_detect(genus, "^[A-Za-z]+_sp\\.$"),
    taxon_unit = case_when(
      !is.na(vtx)    ~ vtx,
      !is_generic_sp ~ genus,
      TRUE           ~ accession
    ),
    taxon_unit = str_replace_all(taxon_unit, "\\s+", "_"),
    # only VTX-assigned sequences ever carry a real Latin species epithet in this dataset
    species_epithet = str_match(genus, "^[A-Za-z]+_([a-z]+)_VTX")[, 2],
    species_epithet = ifelse(species_epithet == "sp", NA, species_epithet)
  )

# one row per taxon_unit: its family, and its species epithet if ANY of its
# member accessions carries one (a VTX can have several accessions, and the
# named-species one isn't necessarily the first row -- naively taking the
# first row per taxon_unit would silently drop most real epithet matches)
#
# Before that collapse, resolve genus/family authoritatively for VTX-backed
# taxa via MaarjAM's own type-sequence header, rather than an arbitrary
# member accession's label -- 5 taxon_units have accessions that disagree on
# genus among themselves (2 of those also disagree on family), old vs.
# current nomenclature on different GenBank submission dates for the same VT.
# Resolving this FIRST means every accession under a given taxon_unit agrees,
# so the later per-taxon_unit `first()` calls below are safe rather than an
# arbitrary pick among disagreeing values. Non-VTX taxa (single accession
# each) keep their own accession's label, as before.
#
# Claroideoglomus is entirely absent from TraitAM's genus list. Its two named
# species in our data (lamellosum, luteum) both exist in TraitAM verbatim
# under genus Entrophospora (which even includes a species called
# "claroideum" -- confirming this is the source of the old genus name).
# This is a documented taxonomic synonymy, not an assumption: apply it (AFTER
# the MaarjAM resolution above) so Claroideoglomus taxa (25.4% of total
# reads) aren't needlessly excluded from TraitAM matching.
maarjam_seqs <- readDNAStringSet(file.path(phylo_dir, "maarjam_database_SSU_TYPE.fasta"))
maarjam_vtx_lookup <- tibble(
  vtx    = str_extract(names(maarjam_seqs), "VTX\\d+"),
  family_maarjam = str_match(names(maarjam_seqs), "\\| ([A-Za-z]+) ")[, 2],
  genus_maarjam  = str_match(names(maarjam_seqs), "\\| [A-Za-z]+ ([A-Za-z]+)")[, 2]
) %>% distinct(vtx, .keep_all = TRUE)

synonym_genus  <- c(Claroideoglomus = "Entrophospora")
synonym_family <- c(Claroideoglomeraceae = "Entrophosporaceae")

our_taxa <- taxonomy %>%
  left_join(maarjam_vtx_lookup, by = "vtx") %>%
  mutate(
    genus_clean = coalesce(genus_maarjam, str_extract(genus, "^[A-Za-z]+")),  # MaarjAM authoritative for VTX taxa
    family      = coalesce(family_maarjam, family),
    genus_clean = coalesce(synonym_genus[genus_clean], genus_clean),          # THEN apply the TraitAM-specific synonym
    family      = coalesce(synonym_family[family], family)
  ) %>%
  summarise(
    family = dplyr::first(family),        # `dplyr::` needed: Biostrings/S4Vectors (loaded above) also define `first`
    genus_clean = dplyr::first(genus_clean),
    species_epithet = dplyr::first(na.omit(species_epithet)),
    n_distinct_epithets = n_distinct(na.omit(species_epithet)),
    .by = taxon_unit
  )

ambiguous <- our_taxa %>% filter(n_distinct_epithets > 1)
if (nrow(ambiguous) > 0) {
  message(nrow(ambiguous), " taxon_unit(s) have accessions disagreeing on species epithet: ",
          paste(ambiguous$taxon_unit, collapse = ", "))
}

message(sum(!is.na(our_taxa$species_epithet)), " of ", nrow(our_taxa),
        " taxon_units carry a named species epithet")

# 2. Load TraitAM and prepare it for matching ----

# fetched by r_scripts/00_download_external_data.R (Chaudhary et al. 2025,
# Scientific Data, Dryad doi:10.5061/dryad.6hdr7sr8z) -- same column schema
# (good.names, genus, family, vol_mean, shape_median, color_most,
# investment_mean, orn_height_mean) as the project's original TraitAM source,
# confirmed directly against the live file
traitam <- read_csv(file.path(traits_dir, "trait references", "DataRecord_1_CalculatedTraitMetrics_18Jun2024.csv"), show_col_types = FALSE) %>%
  mutate(
    species_epithet = str_match(good.names, "^[A-Za-z]+_([a-z]+)")[, 2],
    species_key     = str_remove(good.names, "_morph[A-Za-z]$")  # group morphotypes of the same species together
  )

message(n_distinct(traitam$species_key), " distinct species in TraitAM (", nrow(traitam), " rows incl. morphotypes)")

# check: does our genus list even appear in TraitAM at all? AMF genus names
# have been heavily revised (e.g. "Glomus" split into Rhizophagus,
# Funneliformis, Septoglomus, Dominikia...), so this is a real question, not
# a formality
our_genera     <- taxonomy %>% distinct(genus_clean = str_extract(genus, "^[A-Za-z]+")) %>% pull(genus_clean)
genera_in_traitam <- our_genera %in% traitam$genus
message("Our genera absent from TraitAM by name (checked for known synonyms below): ",
        paste(our_genera[!genera_in_traitam], collapse = ", "))

# 3. Match by (species epithet + family), not by genus string ----
# Genus reassignment means our genus label and TraitAM's current genus label
# for the same species can legitimately differ -- family is a more stable
# anchor. Average trait values across morphotypes when a species has more than one.

traitam_by_species <- traitam %>%
  summarise(
    across(c(vol_mean, shape_median, color_most, investment_mean, orn_height_mean), ~ mean(.x, na.rm = TRUE)),
    .by = c(species_epithet, family)
  )

matched <- our_taxa %>%
  filter(!is.na(species_epithet)) %>%
  left_join(traitam_by_species, by = c("species_epithet", "family"))

message("\nOf the ", nrow(matched), " taxon_units with a named species epithet:")
message("  matched to TraitAM (epithet + family): ", sum(!is.na(matched$vol_mean)))
message("  epithet exists in TraitAM but under a DIFFERENT family (genus reassigned, no safe match): ",
        sum(is.na(matched$vol_mean) & matched$species_epithet %in% traitam$species_epithet))
message("  epithet not in TraitAM at all: ",
        sum(is.na(matched$vol_mean) & !matched$species_epithet %in% traitam$species_epithet))

print(matched %>% select(taxon_unit, family, species_epithet, vol_mean), n = 20)

# 4. Genus-level fallback trait values, for taxa with no species-level match ----

genus_means <- traitam %>%
  summarise(
    across(c(vol_mean, shape_median, color_most, investment_mean, orn_height_mean), ~ mean(.x, na.rm = TRUE)),
    .by = genus
  )

our_taxa_genus <- our_taxa %>%
  left_join(genus_means, by = c("genus_clean" = "genus"), suffix = c("", "_genusmean"))

message("\nTaxon_units with a genus-level trait fallback available: ", sum(!is.na(our_taxa_genus$vol_mean)),
        " / ", nrow(our_taxa_genus))
message("Taxon_units with NO trait data available at any resolution (genus absent from TraitAM): ",
        sum(is.na(our_taxa_genus$vol_mean)))

# 5. Coverage by READ ABUNDANCE, not just taxon count -- the number that actually matters ----

abund_vtu <- read_csv(here("AMF_abundance.csv"), show_col_types = FALSE)
total_reads_per_taxon <- abund_vtu %>%
  select(-sample) %>%
  summarise(across(everything(), sum)) %>%
  pivot_longer(everything(), names_to = "taxon_unit", values_to = "total_reads")

coverage <- total_reads_per_taxon %>%
  left_join(matched %>% select(taxon_unit, species_matched = vol_mean), by = "taxon_unit") %>%
  left_join(our_taxa_genus %>% select(taxon_unit, genus_matched = vol_mean), by = "taxon_unit") %>%
  mutate(resolution = case_when(
    !is.na(species_matched) ~ "species-level match",
    !is.na(genus_matched)   ~ "genus-level fallback only",
    TRUE                    ~ "no trait data available"
  ))

grand_total <- sum(coverage$total_reads)
coverage %>%
  summarise(reads = sum(total_reads), pct = 100 * sum(total_reads) / grand_total, .by = resolution) %>%
  arrange(desc(reads)) %>%
  print()

write_csv(coverage, file.path(traits_dir, "trait_coverage_report.csv"))
