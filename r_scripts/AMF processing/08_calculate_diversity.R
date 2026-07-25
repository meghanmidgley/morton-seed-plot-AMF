# =============================================================================
# 08_calculate_diversity.R -- Calculate species, phylogenetic, and functional
#                              diversity per sample
# -----------------------------------------------------------------------------
# Inputs:   AMF_abundance.csv (repo root), AMF/phylogeny/AMF_phylogeny.nwk,
#           AMF/traits/AMF traits_final.csv,
#           AMF/phylogeny/maarjam_database_SSU_TYPE.fasta, AMF/taxonomy.final.csv,
#           AMF/traits/taxon_family_overrides_for_imputation.csv
# Outputs:  AMF_diversity_metrics.csv (repo root),
#           AMF/diversity_indices/*.csv (species/phylogenetic/functional
#           diversity breakdowns + 4 sensitivity-analysis comparison files)
# Requires: tidyverse, picante, FD, ape, Biostrings, here
# =============================================================================
#
# Calculate species, phylogenetic, and functional diversity per sample.
#
#  - Species diversity: richness, Shannon's H', Simpson's (Gini-Simpson),
#    Pielou's evenness J', each computed at the taxon_unit, genus, and
#    family level.
#  - Phylogenetic diversity: standardized effect sizes (SES, Webb et al.
#    2008) of Faith's PD and mean nearest taxon distance (MNTD), via
#    picante's null-model framework -- these are the two metrics designed to
#    be independent of species richness, unlike raw PD/MNTD.
#  - Functional diversity: functional dispersion (FDis; Laliberte & Legendre
#    2010), via FD::dbFD() on a mixed continuous/categorical trait set with
#    Gower distance.
#
# Genus/family assignment for the genus- and family-level species-diversity
# rollup uses MaarjAM's own type-sequence header per VTX (authoritative,
# current AMF nomenclature -- e.g. "Claroideoglomus", not the
# Entrophospora synonym used only for TraitAM trait-matching), with the
# taxon_family_overrides_for_imputation.csv corrections applied on top for
# the 3 taxa with strong phylogenetic evidence of a stated-metadata error.
# Same resolution logic as 5_impute_life_history_strategy.R, so genus/family
# groupings stay consistent across the whole pipeline.

library(tidyverse)
library(picante)
library(FD)
library(ape)
library(Biostrings)
library(here)  # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

data_dir   <- here("AMF")
phylo_dir  <- file.path(data_dir, "phylogeny")
traits_dir <- file.path(data_dir, "traits")
div_dir    <- file.path(data_dir, "diversity_indices")
dir.create(div_dir, showWarnings = FALSE)

set.seed(42)

# 1. Load community matrix, tree, and final trait table ----

abund_vtu <- read_csv(here("AMF_abundance.csv"), show_col_types = FALSE)
comm_taxon <- abund_vtu %>% select(-sample) %>% as.data.frame()
rownames(comm_taxon) <- abund_vtu$sample

tree <- read.tree(file.path(phylo_dir, "AMF_phylogeny.nwk"))

my_traits <- read_csv(file.path(traits_dir, "AMF traits_final.csv"), show_col_types = FALSE)
stopifnot(setequal(my_traits$taxon_unit, colnames(comm_taxon)))

# 2. taxon_unit -> genus/family, MaarjAM-authoritative + known-mislabel overrides ----

maarjam_seqs <- readDNAStringSet(file.path(phylo_dir, "maarjam_database_SSU_TYPE.fasta"))
maarjam_vtx_lookup <- tibble(
  VT             = str_extract(names(maarjam_seqs), "VTX\\d+"),
  family_maarjam = str_match(names(maarjam_seqs), "\\| ([A-Za-z]+) ")[, 2],
  genus_maarjam  = str_match(names(maarjam_seqs), "\\| [A-Za-z]+ ([A-Za-z]+)")[, 2]
) %>% distinct(VT, .keep_all = TRUE)

taxonomy_raw <- read_csv(file.path(data_dir, "taxonomy.final.csv"), show_col_types = FALSE) %>%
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
  mutate(genus_raw = coalesce(genus_maarjam, genus_raw),
         family_raw = coalesce(family_maarjam, family)) %>%
  distinct(taxon_unit, genus_raw, family_raw)

overrides <- read_csv(file.path(traits_dir, "taxon_family_overrides_for_imputation.csv"), show_col_types = FALSE)

taxon_groups <- taxonomy_raw %>%
  left_join(overrides %>% select(taxon_unit, imputation_family, imputation_genus), by = "taxon_unit") %>%
  mutate(genus  = coalesce(imputation_genus, genus_raw),
         family = coalesce(imputation_family, family_raw)) %>%
  select(taxon_unit, genus, family)

message(n_distinct(taxon_groups$genus), " genera / ", n_distinct(taxon_groups$family),
        " families across ", nrow(taxon_groups), " taxon_units")

# 3. Collapse the taxon_unit-level community matrix to genus- and
#    family-level community matrices, for the genus/family species-diversity
#    metrics below ----

collapse_community <- function(comm, group_col) {
  taxon_to_group <- taxon_groups %>% select(taxon_unit, group = all_of(group_col)) %>% deframe()
  comm_t <- as.data.frame(t(comm))
  comm_t$group <- taxon_to_group[rownames(comm_t)]
  comm_t %>%
    group_by(group) %>%
    summarise(across(everything(), sum), .groups = "drop") %>%
    column_to_rownames("group") %>%
    t() %>% as.data.frame()
}

comm_genus  <- collapse_community(comm_taxon, "genus")
comm_family <- collapse_community(comm_taxon, "family")

# 4. Species diversity: richness, Shannon, Simpson (Gini-Simpson), Pielou's
#    evenness, at each of the 3 levels ----

species_diversity_metrics <- function(comm, level_name) {
  m <- as.matrix(comm)
  richness <- rowSums(m > 0)
  shannon  <- vegan::diversity(m, index = "shannon")
  simpson  <- vegan::diversity(m, index = "simpson")
  pielou   <- ifelse(richness > 1, shannon / log(richness), NA_real_)  # undefined for richness <= 1
  tibble(sample = rownames(m), level = level_name,
         richness = richness, shannon = shannon, simpson = simpson, pielou_evenness = pielou)
}

species_diversity <- bind_rows(
  species_diversity_metrics(comm_taxon,  "taxon_unit"),
  species_diversity_metrics(comm_genus,  "genus"),
  species_diversity_metrics(comm_family, "family")
)

write_csv(species_diversity, file.path(div_dir, "species_diversity_by_sample.csv"))
message("Wrote species_diversity_by_sample.csv")

# 5. Phylogenetic diversity: PD-SES and MNTD-SES (Webb et al. 2008), at the
#    taxon_unit level (the tree's actual tip resolution) ----
# Presence/absence, "richness" null model (holds observed richness constant
# while permuting species identity -- appropriate since we want PD/MNTD
# independent of richness, not conflated with it). runs = 199: reduced from
# the initial 999 after a run stalled indefinitely on this machine; 199 is
# still a standard, defensible number of null-model permutations.

comm_taxon_pa <- as.matrix(comm_taxon)
comm_taxon_pa[comm_taxon_pa > 0] <- 1
storage.mode(comm_taxon_pa) <- "integer"
phylo_dist <- cophenetic(tree)

message("Running ses.pd/ses.mntd (199 null-model permutations each)...")
pd_ses   <- ses.pd(comm_taxon_pa, tree, null.model = "richness", runs = 199, include.root = TRUE)
mntd_ses <- ses.mntd(comm_taxon_pa, phylo_dist, null.model = "richness", runs = 199, abundance.weighted = FALSE)

phylogenetic_diversity <- tibble(
  sample   = rownames(comm_taxon_pa),
  PD_obs   = pd_ses$pd.obs,   PD_SES   = pd_ses$pd.obs.z,   PD_SES_p   = pd_ses$pd.obs.p,
  MNTD_obs = mntd_ses$mntd.obs, MNTD_SES = mntd_ses$mntd.obs.z, MNTD_SES_p = mntd_ses$mntd.obs.p
)

write_csv(phylogenetic_diversity, file.path(div_dir, "phylogenetic_diversity_by_sample.csv"))
message("Wrote phylogenetic_diversity_by_sample.csv")

# 6. Functional diversity: FDis via FD::dbFD, Gower distance on a mixed
#    continuous/categorical trait set ----
# Numeric traits: TraitAM spore morphology (5, ~100% coverage) + literature
# colonization/growth-response traits (genus/family-level fallback or
# imputed for most taxa) + the new MycoDB genus-level plant-growth-response
# trait (6_extract_mycodb_growth_response.R; NA for Ambispora, Archaeospora,
# Paraglomus -- no data survives the strict single-genus/no-confound filters
# used there). Categorical: life-history strategy (direct Odriozola value or
# systematically imputed, see script 5) + Chagnon et al. 2013 traits.
# intersect() against the actual columns present, so this doesn't silently
# break if a trait column is renamed or dropped upstream.

numeric_trait_candidates <- c(
  "vol_mean", "shape_median", "color_most", "investment_mean", "orn_height_mean",
  "root_colonization_pct_sale", "mean_vesicles", "mean_arbuscules",
  "plant_shoot_growth_effect_pct", "colonization_rate_wk",
  "root_colonization_pct_hartreader", "soil_hyphal_length_mm_cm3",
  "mycodb_growth_response"
)
categorical_trait_candidates <- c("life_history_strategy", "sporulation_timing", "hyphal_fusion", "growth_rate")

numeric_traits      <- intersect(numeric_trait_candidates, names(my_traits))
categorical_traits  <- intersect(categorical_trait_candidates, names(my_traits))

traits_df <- my_traits %>%
  select(taxon_unit, all_of(numeric_traits), all_of(categorical_traits)) %>%
  mutate(across(all_of(categorical_traits), as.factor)) %>%
  column_to_rownames("taxon_unit")

comm_mat <- as.matrix(comm_taxon)  # abundance-weighted, not presence/absence, for FDis
traits_df <- traits_df[colnames(comm_mat), ]  # dbFD requires trait rows and community columns in identical order

message("Running FD::dbFD (Gower distance, ", length(numeric_traits), " numeric + ",
        length(categorical_traits), " categorical traits)...")
fd_result <- dbFD(x = traits_df, a = comm_mat, w.abun = TRUE, calc.FRic = FALSE, calc.FDiv = FALSE,
                   corr = "cailliez", messages = FALSE)

functional_diversity <- tibble(sample = rownames(comm_mat), FDis = fd_result$FDis)

write_csv(functional_diversity, file.path(div_dir, "functional_diversity_by_sample.csv"))
message("Wrote functional_diversity_by_sample.csv")

# 7. Master table: taxon_unit-level richness/shannon/simpson/evenness
#    (unsuffixed) + genus- and family-level counterparts (suffixed) +
#    PD_SES/MNTD_SES + FDis. Only the SES phylogenetic metrics are kept here
#    (not PD_obs/MNTD_obs), since those are the richness-independent metrics
#    meant for downstream models. ----

genus_wide <- species_diversity %>%
  filter(level == "genus") %>%
  select(sample, richness, shannon, simpson, pielou_evenness) %>%
  rename_with(~ paste0(.x, "_genus"), -sample)

family_wide <- species_diversity %>%
  filter(level == "family") %>%
  select(sample, richness, shannon, simpson, pielou_evenness) %>%
  rename_with(~ paste0(.x, "_family"), -sample)

diversity_master <- species_diversity %>%
  filter(level == "taxon_unit") %>%
  select(sample, richness, shannon, simpson, pielou_evenness) %>%
  left_join(genus_wide, by = "sample") %>%
  left_join(family_wide, by = "sample") %>%
  left_join(phylogenetic_diversity %>% select(sample, PD_SES, MNTD_SES), by = "sample") %>%
  left_join(functional_diversity, by = "sample")

stopifnot(ncol(diversity_master) == 16, nrow(diversity_master) == nrow(abund_vtu), !anyNA(diversity_master$sample))

# written to the repo root, not data_dir -- this is one of the manuscript's 4 deliverable tables
write_csv(diversity_master, here("AMF_diversity_metrics.csv"))
message("Wrote AMF_diversity_metrics.csv (", ncol(diversity_master), " columns, ",
        nrow(diversity_master), " samples)")

# 8. Sensitivity analyses ----
# Four checks, each tied to a specific documented uncertainty in this
# pipeline rather than generic box-ticking:
#   (a) null model choice for PD-SES/MNTD-SES (richness vs taxa.labels)
#   (b) robustness of PD-SES/MNTD-SES to the tree's weakly-supported nodes
#       (collapse bootstrap <50% nodes to polytomies, recompute)
#   (c) robustness of FDis to the literature-compiled/imputed traits, vs
#       using only the 100%-covered TraitAM spore traits
#   (d) robustness of FDis to the new MycoDB growth-response trait, vs the
#       trait set used before it was added

message("\n===== SENSITIVITY ANALYSES =====")

# (a) Null model comparison for PD-SES / MNTD-SES ----

message("\n(a) Null model comparison: 'richness' (primary) vs 'taxa.labels'...")
pd_ses_tl   <- ses.pd(comm_taxon_pa, tree, null.model = "taxa.labels", runs = 199, include.root = TRUE)
mntd_ses_tl <- ses.mntd(comm_taxon_pa, phylo_dist, null.model = "taxa.labels", runs = 199, abundance.weighted = FALSE)

null_model_comparison <- tibble(
  sample = rownames(comm_taxon_pa),
  PD_SES_richness = pd_ses$pd.obs.z, PD_SES_taxalabels = pd_ses_tl$pd.obs.z,
  MNTD_SES_richness = mntd_ses$mntd.obs.z, MNTD_SES_taxalabels = mntd_ses_tl$mntd.obs.z
)
pd_null_cor   <- cor(null_model_comparison$PD_SES_richness, null_model_comparison$PD_SES_taxalabels,
                      use = "complete.obs", method = "spearman")
mntd_null_cor <- cor(null_model_comparison$MNTD_SES_richness, null_model_comparison$MNTD_SES_taxalabels,
                      use = "complete.obs", method = "spearman")
message("  PD-SES   Spearman correlation (richness vs taxa.labels null): ", round(pd_null_cor, 3))
message("  MNTD-SES Spearman correlation (richness vs taxa.labels null): ", round(mntd_null_cor, 3))
write_csv(null_model_comparison, file.path(div_dir, "sensitivity_null_model_comparison.csv"))

# (b) Topological uncertainty: collapse <50% bootstrap nodes to polytomies ----
# di2multi() collapses edges at/below a length tolerance -- zero out the
# specific edges leading to weakly-supported nodes, then collapse just those,
# leaving well-supported branch lengths untouched.

message("\n(b) Collapsing weakly-supported (<50% bootstrap) nodes to polytomies...")
node_support <- as.numeric(tree$node.label)
low_support_nodes <- which(node_support < 0.5) + Ntip(tree)
message("  ", length(low_support_nodes), " / ", Nnode(tree), " internal nodes below 50% support")

tree_collapsed <- tree
edges_to_collapse <- which(tree_collapsed$edge[, 2] %in% low_support_nodes)
tree_collapsed$edge.length[edges_to_collapse] <- 0
tree_collapsed <- di2multi(tree_collapsed, tol = 1e-8)
message("  Tree collapsed from ", Nnode(tree), " to ", Nnode(tree_collapsed), " internal nodes")

phylo_dist_collapsed <- cophenetic(tree_collapsed)
# include.root = FALSE here (only here): di2multi() can leave the tree
# unrooted (is.rooted() == FALSE), which ses.pd(include.root = TRUE) rejects.
# Doesn't bias the comparison -- both sides could validly use FALSE.
pd_ses_collapsed   <- ses.pd(comm_taxon_pa, tree_collapsed, null.model = "richness", runs = 199, include.root = FALSE)
mntd_ses_collapsed <- ses.mntd(comm_taxon_pa, phylo_dist_collapsed, null.model = "richness", runs = 199, abundance.weighted = FALSE)

topology_comparison <- tibble(
  sample = rownames(comm_taxon_pa),
  PD_SES_full_tree = pd_ses$pd.obs.z, PD_SES_collapsed_tree = pd_ses_collapsed$pd.obs.z,
  MNTD_SES_full_tree = mntd_ses$mntd.obs.z, MNTD_SES_collapsed_tree = mntd_ses_collapsed$mntd.obs.z
)
pd_topo_cor   <- cor(topology_comparison$PD_SES_full_tree, topology_comparison$PD_SES_collapsed_tree,
                      use = "complete.obs", method = "spearman")
mntd_topo_cor <- cor(topology_comparison$MNTD_SES_full_tree, topology_comparison$MNTD_SES_collapsed_tree,
                      use = "complete.obs", method = "spearman")
message("  PD-SES   Spearman correlation (full vs support-collapsed tree): ", round(pd_topo_cor, 3))
message("  MNTD-SES Spearman correlation (full vs support-collapsed tree): ", round(mntd_topo_cor, 3))
write_csv(topology_comparison, file.path(div_dir, "sensitivity_topology_comparison.csv"))

# (c) FDis: full trait set (now including MycoDB) vs TraitAM-only core ----
# TraitAM's 5 spore traits are the only ones with 100% direct coverage; every
# other trait involves some genus/family-level fallback or imputation. This
# checks whether relying on that richer-but-imputed trait set changes FDis
# relative to the smaller set every taxon has directly.

message("\n(c) FDis sensitivity: full trait set vs TraitAM-only core traits...")
traits_core <- my_traits %>%
  select(taxon_unit, vol_mean, shape_median, color_most, investment_mean, orn_height_mean) %>%
  column_to_rownames("taxon_unit")
traits_core <- traits_core[colnames(comm_mat), ]

fd_core <- dbFD(x = traits_core, a = comm_mat, w.abun = TRUE, calc.FRic = FALSE, calc.FDiv = FALSE,
                corr = "cailliez", messages = FALSE)

fdis_comparison <- tibble(
  sample = rownames(comm_mat),
  FDis_full_traits = functional_diversity$FDis,
  FDis_core_traits_only = fd_core$FDis
)
fdis_cor <- cor(fdis_comparison$FDis_full_traits, fdis_comparison$FDis_core_traits_only,
                use = "complete.obs", method = "spearman")
message("  FDis Spearman correlation (full trait set vs TraitAM-only core): ", round(fdis_cor, 3))
write_csv(fdis_comparison, file.path(div_dir, "sensitivity_fdis_trait_comparison.csv"))

# (d) FDis: with vs without the new MycoDB growth-response trait ----

message("\n(d) FDis sensitivity: with vs without MycoDB growth-response trait...")
traits_no_mycodb <- traits_df %>% select(-mycodb_growth_response)

fd_no_mycodb <- dbFD(x = traits_no_mycodb, a = comm_mat, w.abun = TRUE, calc.FRic = FALSE, calc.FDiv = FALSE,
                      corr = "cailliez", messages = FALSE)

mycodb_trait_comparison <- tibble(
  sample = rownames(comm_mat),
  FDis_with_mycodb    = functional_diversity$FDis,
  FDis_without_mycodb = fd_no_mycodb$FDis
)
mycodb_trait_cor <- cor(mycodb_trait_comparison$FDis_with_mycodb, mycodb_trait_comparison$FDis_without_mycodb,
                         use = "complete.obs", method = "spearman")
message("  FDis Spearman correlation (with vs without MycoDB trait): ", round(mycodb_trait_cor, 3))
write_csv(mycodb_trait_comparison, file.path(div_dir, "sensitivity_mycodb_trait_comparison.csv"))

# Summary ----

sensitivity_summary <- tibble(
  check = c("PD-SES null model (richness vs taxa.labels)",
            "MNTD-SES null model (richness vs taxa.labels)",
            "PD-SES topology (full vs <50%-support-collapsed tree)",
            "MNTD-SES topology (full vs <50%-support-collapsed tree)",
            "FDis trait set (full vs TraitAM-only core)",
            "FDis trait set (with vs without MycoDB growth-response)"),
  spearman_r = c(pd_null_cor, mntd_null_cor, pd_topo_cor, mntd_topo_cor, fdis_cor, mycodb_trait_cor)
)
write_csv(sensitivity_summary, file.path(div_dir, "sensitivity_analysis_summary.csv"))
message("\nSensitivity analysis summary:")
print(sensitivity_summary)
