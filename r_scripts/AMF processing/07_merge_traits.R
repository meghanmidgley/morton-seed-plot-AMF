# =============================================================================
# 07_merge_traits.R -- Merge imputed life-history-strategy and MycoDB growth-
#                       response additions into the master trait table
# -----------------------------------------------------------------------------
# Inputs:   AMF/traits/AMF traits.csv (hand-curated),
#           AMF/traits/life_history_strategy_imputed.csv,
#           AMF/traits/mycodb_growth_response_by_genus.csv
# Outputs:  AMF/traits/AMF traits_final.csv
# Requires: tidyverse, here
# =============================================================================
#
# Merge two independently-derived additions into the master trait table:
#  1. The systematically-imputed life_history_strategy values (see
#     5_impute_life_history_strategy.R). Keeps the direct Odriozola value
#     wherever one exists; fills gaps with the imputed value only where the
#     original was NA. Adds a `life_history_strategy_source` column so every
#     value's provenance (direct / genus_mode / phylo_neighbor) stays visible
#     rather than being silently merged away.
#  2. The genus-level MycoDB plant-growth-response trait (see
#     6_extract_mycodb_growth_response.R), joined by genus. Only the
#     weighted-mean estimate itself (mycodb_growth_response) is merged in --
#     mycodb_n_studies and mycodb_growth_response_se are sample-size/precision
#     metadata about that estimate, not trait values, so they don't belong in
#     the trait table (they stay in mycodb_growth_response_by_genus.csv for
#     reference). MycoDB's table uses "Claroideoglomus" (current AMF
#     nomenclature); this trait table uses "Entrophospora" for that same
#     genus (see AMF traits.csv note on the Claroideoglomus/Entrophospora
#     convention), so the synonym is applied here, at the join, the same way
#     it's scoped everywhere else in this pipeline -- not baked into the
#     source file itself. ----

library(tidyverse)
library(here)  # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

data_dir   <- here("AMF")
traits_dir <- file.path(data_dir, "traits")

my_traits <- read_csv(file.path(traits_dir, "AMF traits.csv"), show_col_types = FALSE)
imputed   <- read_csv(file.path(traits_dir, "life_history_strategy_imputed.csv"), show_col_types = FALSE)
mycodb    <- read_csv(file.path(traits_dir, "mycodb_growth_response_by_genus.csv"), show_col_types = FALSE)

stopifnot(sum(is.na(my_traits$life_history_strategy)) == nrow(imputed))  # imputed file should cover exactly the current gaps

synonym_genus <- c(Claroideoglomus = "Entrophospora")
mycodb <- mycodb %>%
  mutate(genus = coalesce(synonym_genus[genus], genus)) %>%
  select(genus, mycodb_growth_response)

merged <- my_traits %>%
  left_join(imputed, by = "taxon_unit") %>%
  mutate(
    life_history_strategy_source = case_when(
      !is.na(life_history_strategy)          ~ "direct",
      !is.na(imputed_life_history_strategy)  ~ method,
      TRUE                                    ~ NA_character_
    ),
    life_history_strategy_detail = if_else(life_history_strategy_source == "direct", NA_character_, detail),
    life_history_strategy = coalesce(life_history_strategy, imputed_life_history_strategy)
  ) %>%
  select(-imputed_life_history_strategy, -method, -detail) %>%
  left_join(mycodb, by = "genus")

stopifnot(!anyNA(merged$life_history_strategy))  # every taxon should now have a value

message("life_history_strategy_source breakdown:")
print(merged %>% count(life_history_strategy_source))

message("\nmycodb_growth_response coverage: ", sum(!is.na(merged$mycodb_growth_response)), " / ", nrow(merged),
        " taxa (genera with no MycoDB match under the filters used: ",
        paste(setdiff(unique(merged$genus), mycodb$genus), collapse = ", "), ")")

write_csv(merged, file.path(traits_dir, "AMF traits_final.csv"))
message("\nWrote ", file.path(traits_dir, "AMF traits_final.csv"),
        " (kept 'AMF traits.csv' untouched since it's your hand-curated file)")
