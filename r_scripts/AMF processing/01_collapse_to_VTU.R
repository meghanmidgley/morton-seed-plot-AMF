# =============================================================================
# 01_collapse_to_VTU.R -- Collapse abundance.final.csv from reference-accession
#                          level to Virtual Taxon (VTU) level
# -----------------------------------------------------------------------------
# Inputs:   AMF/taxonomy.final.csv, AMF/abundance.final.csv
# Outputs:  AMF_abundance.csv (repo root)
# Requires: tidyverse, here
# =============================================================================
#
# WHAT THIS SCRIPT DOES, IN PLAIN TERMS:
# The raw sequencing data has one column per DNA "accession" (616 of them) --
# but many of those are really the same fungus, just represented by slightly
# different reference sequences. This script decides which accessions belong
# to the same real-world fungus, and adds up their read counts accordingly,
# so we end up with one column per actual taxonomic unit instead of one
# column per raw sequence.
#
# Resolution rules, applied per reference sequence in taxonomy.final.csv:
#   1. Has a formal VTX code (e.g. "VTX00064")            -> group by VTX code
#   2. No VTX code, but genus field carries an informative
#      literature label (e.g. "Glomus_Yoshimura13b Glo12") -> group by that label
#      (treated as its own de facto taxon, not merged into a genus-level bin)
#   3. No VTX code, generic "Genus_sp." with no further
#      information                                          -> kept as its own singleton
#      unit (the raw accession), never merged with other unresolved "Genus_sp."
#      sequences from the same genus, since BLAST/VT matching gave no basis for that merge

library(tidyverse)  # loads the data-wrangling toolkit (readr, dplyr, tidyr, stringr, etc.) used below
library(here)        # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

# folder where the source spreadsheets live; the final output goes to the repo root instead (see below)
data_dir <- here("AMF")

# Taxonomy: build the accession -> taxon_unit lookup ----

# taxonomy.final.csv has one row per DNA reference sequence ("accession"), with
# columns describing what it was identified as (kingdom/phylum/.../genus/species).
# This block reads it in and builds a new "taxon_unit" column: the label we'll
# actually use to group sequences together.
taxonomy <- read_csv(file.path(data_dir, "taxonomy.final.csv"), show_col_types = FALSE) %>%
  select(-1) %>%                      # drop redundant leading index column (it just duplicates the `names` column)
  rename(accession = names) %>%       # rename the confusingly-named `names` column to `accession` (that's what it actually holds)
  mutate(
    # Search the free-text `genus` field (e.g. "Glomus_sp._VTX00064") for the
    # pattern "VTX" followed by digits. If found, vtx = "VTX00064". If no VTX
    # code is present in the text, vtx becomes NA (missing).
    vtx           = str_extract(genus, "VTX\\d+"),
    # Check whether the ENTIRE genus field is just a genus name followed by
    # "_sp." and nothing else (e.g. "Glomus_sp." but NOT "Glomus_Yoshimura13b Glo12").
    # TRUE means "we know nothing beyond the genus for this sequence."
    is_generic_sp = str_detect(genus, "^[A-Za-z]+_sp\\.$"),
    # Decide the final grouping label for this row, checking conditions in
    # order (first match wins):
    taxon_unit = case_when(
      !is.na(vtx)    ~ vtx,      # has an official VTX code -> use it (this is the strongest, most trustworthy label)
      !is_generic_sp ~ genus,    # no VTX, but has a specific literature label -> use that label as its own group
      TRUE           ~ accession # no VTX and no useful label (just "Genus_sp.") -> fall back to the raw accession,
                                  #   so it stays its own separate group rather than getting merged with unrelated
                                  #   "Genus_sp." sequences that just happen to share the same uninformative text
    ),
    # Newick tree files (used later to store the phylogeny) can't contain raw
    # spaces in names -- replace any spaces with underscores now so this label
    # matches exactly what the tree-building script will end up using.
    taxon_unit = str_replace_all(taxon_unit, "\\s+", "_")
  )

# sanity check: how many sequences fall into each resolution tier, and how many
# final taxonomic units that produces
taxonomy %>%
  mutate(tier = case_when(
    !is.na(vtx)    ~ "VTX",
    !is_generic_sp ~ "informative label (no VTX)",
    TRUE           ~ "generic sp. (singleton)"
  )) %>%
  count(tier)  # prints a small table: how many of the 616 sequences landed in each of the 3 buckets

n_distinct(taxonomy$taxon_unit)  # prints how many DISTINCT final taxon_unit labels exist (should be 160)

# Abundance: pivot long, join taxon_unit, sum within sample x taxon_unit, pivot back wide ----

# abundance.final.csv is a "wide" spreadsheet: one row per sample, one column
# per accession, with a read count in each cell. Read it in and rename its
# unlabeled first column (the sample ID) to `sample`.
abundance <- read_csv(file.path(data_dir, "abundance.final.csv"), show_col_types = FALSE) %>%
  rename(sample = 1)

# "Un-widen" the spreadsheet: instead of one row per sample with 616 columns,
# make it one row per (sample, accession) PAIR, with the read count in a
# `reads` column. This long/tidy shape is what we need in order to merge in
# the taxon_unit labels and then re-total by group in the next step.
abundance_long <- abundance %>%
  pivot_longer(-sample, names_to = "accession", values_to = "reads")

# safety check: every accession column that appears in the abundance sheet
# must have a matching row in the taxonomy sheet -- if this fails, something
# is out of sync between the two source files and we should stop rather than
# silently drop data
stopifnot(all(unique(abundance_long$accession) %in% taxonomy$accession))

abundance_vtu <- abundance_long %>%
  # attach each row's taxon_unit label by matching on accession
  left_join(taxonomy %>% select(accession, taxon_unit), by = "accession") %>%
  # THE ACTUAL COLLAPSING STEP: for every (sample, taxon_unit) combination,
  # add up the read counts of every accession that mapped to that taxon_unit.
  # This is what turns "many similar sequences" into "one real taxon's total count."
  summarise(reads = sum(reads), .by = c(sample, taxon_unit)) %>%
  # "re-widen" back into a normal spreadsheet: one row per sample, one column
  # per taxon_unit, read counts in the cells (0 where a taxon wasn't detected
  # in that sample)
  pivot_wider(names_from = taxon_unit, values_from = reads, values_fill = 0) %>%
  # pivot_wider doesn't guarantee row order is preserved -- put samples back
  # in their original order from the source file
  arrange(match(sample, abundance$sample))

# sanity check: the grand total number of reads must be EXACTLY the same
# before and after collapsing -- if it isn't, reads were lost or duplicated
# somewhere in the join/summarise step above
stopifnot(sum(abundance_vtu %>% select(-sample)) == sum(abundance %>% select(-sample)))

ncol(abundance_vtu) - 1   # prints the number of taxonomic units in the final collapsed matrix (should be 160)

# save the final, collapsed sample x taxon_unit table for use in every downstream step and
# as one of the manuscript's 4 deliverable tables -- written to the repo root, not data_dir
write_csv(abundance_vtu, here("AMF_abundance.csv"))
