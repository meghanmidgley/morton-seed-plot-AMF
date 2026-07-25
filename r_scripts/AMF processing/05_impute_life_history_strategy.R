# =============================================================================
# 05_impute_life_history_strategy.R -- Systematically impute missing
#                                       life_history_strategy values
# -----------------------------------------------------------------------------
# Inputs:   AMF/phylogeny/AMF_phylogeny.nwk, AMF/traits/AMF traits.csv,
#           AMF/phylogeny/maarjam_database_SSU_TYPE.fasta, AMF/taxonomy.final.csv,
#           AMF/traits/taxon_family_overrides_for_imputation.csv,
#           AMF/traits/trait references/Odriozola et al 2026 supplement.xlsx
#           (fetched by r_scripts/00_download_external_data.R)
# Outputs:  AMF/traits/life_history_strategy_imputed.csv
# Requires: tidyverse, readxl, Biostrings, ape, phangorn, here
# =============================================================================
#
# Systematically impute missing `life_history_strategy` values (Odriozola et
# al. 2026 AMF-RSI "trend" category), applying a two-tier rule decided from
# what we found: genus-level conservatism is real for most AMF genera, but
# NOT for Glomus (220 VT in Odriozola's data, only 30% modal consensus across
# 5 categories -- exactly what the paper itself reports as high within-family
# variability in Glomeraceae). So:
#
#   1. If the taxon has a direct Odriozola value already -- keep it, done.
#   2. Else, if its genus shows real consensus in Odriozola's full 301-VT
#      dataset (modal category >=65% of VT in that genus, with >=3 VT sampled)
#      -- impute the genus-modal trend.
#   3. Else (genus is absent, too small a sample, or unreliable like Glomus)
#      -- fall back to phylogenetic nearest-neighbor: walk up AMF_phylogeny.nwk
#      from the focal tip to the smallest enclosing clade that contains at
#      least one taxon with a direct Odriozola value, and use the modal trend
#      among those neighbors. Record the node's bootstrap support so the
#      confidence of each neighbor-based call is visible.
#   4. Else -- leave NA. An honest gap beats a forced, low-confidence guess.
#
# Known mislabeled non-VTX taxa (see taxon_family_overrides_for_imputation.csv,
# derived from >=92% bootstrap support for a different family than the
# source-metadata label) use their phylogenetically-supported genus, not the
# stated one, throughout this script.

library(tidyverse)
library(readxl)
library(Biostrings)
library(ape)
library(phangorn)
library(here)  # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

data_dir   <- here("AMF")
phylo_dir  <- file.path(data_dir, "phylogeny")
traits_dir <- file.path(data_dir, "traits")

# 1. Load the tree and current trait table ----

tree <- read.tree(file.path(phylo_dir, "AMF_phylogeny.nwk"))
support <- as.numeric(tree$node.label)  # indexed 1..Nnode, node number = index + Ntip(tree)

my_traits <- read_csv(file.path(traits_dir, "AMF traits.csv"), show_col_types = FALSE)
stopifnot(setequal(my_traits$taxon_unit, tree$tip.label))  # trait table and tree must cover the same taxa

# 2. Genus for imputation purposes: RAW MaarjAM-style genus from
#    taxonomy.final.csv (NOT my_traits$genus, which already has the
#    Entrophospora/Claroideoglomus synonym baked in from the earlier TraitAM
#    matching step -- Odriozola/MaarjAM's own headers use Claroideoglomus
#    natively, so looking up "Entrophospora" against them would silently
#    miss every Claroideoglomus-derived taxon). For VTX-backed taxa, this raw
#    genus is resolved authoritatively via MaarjAM's own type-sequence header
#    rather than an arbitrary member accession's label -- 5 taxon_units have
#    accessions that disagree on genus among themselves (old vs. current
#    nomenclature on different GenBank submission dates for the same VT).
#    The 3 known mislabel overrides are applied on top. ----

maarjam_seqs <- readDNAStringSet(file.path(phylo_dir, "maarjam_database_SSU_TYPE.fasta"))
maarjam_vtx_lookup <- tibble(
  VT            = str_extract(names(maarjam_seqs), "VTX\\d+"),
  genus_maarjam = str_match(names(maarjam_seqs), "\\| [A-Za-z]+ ([A-Za-z]+)")[, 2]
) %>% distinct(VT, .keep_all = TRUE)

taxonomy_raw_genus <- read_csv(file.path(data_dir, "taxonomy.final.csv"), show_col_types = FALSE) %>%
  select(-1) %>%
  dplyr::rename(accession = names) %>%
  mutate(
    vtx           = str_extract(genus, "VTX\\d+"),
    is_generic_sp = str_detect(genus, "^[A-Za-z]+_sp\\.$"),
    taxon_unit = case_when(!is.na(vtx) ~ vtx, !is_generic_sp ~ genus, TRUE ~ accession),
    taxon_unit = str_replace_all(taxon_unit, "\\s+", "_"),
    genus_raw  = str_extract(genus, "^[A-Za-z]+")
  ) %>%
  left_join(maarjam_vtx_lookup, by = c("vtx" = "VT")) %>%
  mutate(genus_raw = coalesce(genus_maarjam, genus_raw)) %>%  # safe now -- MaarjAM already resolved any VTX-level disagreement
  distinct(taxon_unit, genus_raw) %>%
  distinct(taxon_unit, .keep_all = TRUE)

overrides <- read_csv(file.path(traits_dir, "taxon_family_overrides_for_imputation.csv"), show_col_types = FALSE)

genus_for_imputation <- taxonomy_raw_genus %>%
  left_join(overrides %>% select(taxon_unit, imputation_genus), by = "taxon_unit") %>%
  mutate(genus_for_imputation = coalesce(imputation_genus, genus_raw)) %>%
  select(taxon_unit, genus_for_imputation)

# 3. Genus-level trend consensus, computed from Odriozola's FULL 301-VT
#    dataset (not just the subset overlapping our data) -- more data = a
#    better estimate of whether a genus is actually conserved. Reuses the
#    same maarjam_vtx_lookup built in step 2 (just renaming its genus column
#    to match what the join below expects). ----

vtx_genus_lookup <- maarjam_vtx_lookup %>% dplyr::rename(genus = genus_maarjam)

odriozola <- read_excel(file.path(traits_dir, "trait references", "Odriozola et al 2026 supplement.xlsx"),
                         sheet = "Table S1", skip = 1) %>%
  dplyr::rename(VT = 1) %>%
  left_join(vtx_genus_lookup, by = "VT")

genus_consensus <- odriozola %>%
  filter(!is.na(genus)) %>%
  summarise(n_vt = n(), modal_trend = names(sort(table(trend), decreasing = TRUE))[1],
            modal_frac = max(table(trend)) / n(), .by = genus) %>%
  mutate(genus_reliable = n_vt >= 3 & modal_frac >= 0.65)

message("Genus-level reliability (>=3 VT, >=65% consensus):")
print(genus_consensus %>% arrange(desc(n_vt)), n = 30)

# 4. Phylogenetic nearest-neighbor fallback for unreliable/uncovered genera ----
# Walk up ancestor nodes from the focal tip until the enclosing clade
# contains >=1 taxon with a direct Odriozola trend value already in our table.

has_direct <- my_traits %>% filter(!is.na(life_history_strategy)) %>% pull(taxon_unit)
direct_trend <- my_traits %>% filter(!is.na(life_history_strategy)) %>%
  select(taxon_unit, life_history_strategy) %>% deframe()

MIN_NEIGHBOR_SUPPORT <- 0.70  # same bar used earlier in this project for trusting a placement

nearest_neighbor_trend <- function(tip) {
  node <- which(tree$tip.label == tip)
  ancestors <- Ancestors(tree, node, type = "all")  # nearest parent first, root last
  for (anc in ancestors) {
    anc_support <- support[anc - Ntip(tree)]
    if (is.na(anc_support) || anc_support < MIN_NEIGHBOR_SUPPORT) next  # keep walking up past weakly-supported nodes
    clade_tips <- extract.clade(tree, anc)$tip.label
    informative <- intersect(setdiff(clade_tips, tip), has_direct)
    if (length(informative) > 0) {
      modal <- names(sort(table(direct_trend[informative]), decreasing = TRUE))[1]
      return(tibble(modal_trend = modal, node_support = anc_support, n_neighbors = length(informative)))
    }
  }
  tibble(modal_trend = NA_character_, node_support = NA_real_, n_neighbors = 0L)
}

# 5. Apply the 4-tier rule to every taxon missing a direct value ----

missing <- my_traits %>% filter(is.na(life_history_strategy)) %>% pull(taxon_unit)
message("\nTaxa needing imputation: ", length(missing), " / ", nrow(my_traits))

results <- map_dfr(missing, function(tx) {
  g <- genus_for_imputation$genus_for_imputation[genus_for_imputation$taxon_unit == tx]
  gc <- genus_consensus %>% filter(genus == g)

  if (nrow(gc) == 1 && gc$genus_reliable) {
    tibble(taxon_unit = tx, imputed_life_history_strategy = gc$modal_trend,
           method = "genus_mode", detail = paste0(g, ": ", round(100*gc$modal_frac), "% of ", gc$n_vt, " VT"))
  } else {
    nn <- nearest_neighbor_trend(tx)
    if (!is.na(nn$modal_trend)) {
      tibble(taxon_unit = tx, imputed_life_history_strategy = nn$modal_trend,
             method = "phylo_neighbor",
             detail = paste0("node support ", round(100*nn$node_support), "%, ", nn$n_neighbors, " neighbor(s); genus '", g, "' ",
                              if (nrow(gc) == 1) paste0("unreliable (", round(100*gc$modal_frac), "% of ", gc$n_vt, " VT)") else "not in Odriozola data"))
    } else {
      tibble(taxon_unit = tx, imputed_life_history_strategy = NA_character_,
             method = "none", detail = "no reliable genus estimate and no phylogenetic neighbor with data")
    }
  }
})

message("\nImputation outcome:")
print(results %>% count(method))

write_csv(results, file.path(traits_dir, "life_history_strategy_imputed.csv"))
message("\nWrote ", file.path(traits_dir, "life_history_strategy_imputed.csv"))
print(results, n = 50, width = Inf)
