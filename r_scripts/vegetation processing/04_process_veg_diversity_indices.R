# =============================================================================
# 04_process_veg_diversity_indices.R
# -----------------------------------------------------------------------------
# Inputs:   Veg_abundance.csv (repo root, produced by 03_process_veg_abundance_table.R),
#           vegetation/phylogeny/tr.analysis.tre,
#           vegetation/traits/ImputedMiceTraits.2016-01-06.csv,
#           vegetation/traits/Plant_tra.xlsx
# Outputs:  Veg_diversity_metrics.csv (repo root)
# Requires: tidyverse, picante, FD, ape, readxl, here
# -----------------------------------------------------------------------------
# Calculates species, phylogenetic, and functional diversity per sample from
# the plant-cover abundance table (Veg_abundance.csv), mirroring
# the AMF pipeline's 08_calculate_diversity.R:
#
#  - Species diversity: richness, Shannon's H', Simpson's (Gini-Simpson),
#    Pielou's evenness J' -- species level only (no genus/family rollup).
#  - Phylogenetic diversity: standardized effect sizes (SES, Webb et al.
#    2008) of Faith's PD and mean nearest taxon distance (MNTD), via
#    picante's null-model framework. Presence/absence, "richness" null
#    model, runs = 199, same as the AMF script.
#  - Functional diversity: functional dispersion (FDis; Laliberte & Legendre
#    2010), via FD::dbFD() on the full available continuous/categorical
#    plant trait set with Gower distance.
#
# BAPAUS (Baptisia australis) is excluded from the phylogenetic and
# functional diversity calculations -- it has no tree tip or trait-table
# entry (it was an accidental co-seeded addition, not one of the 127
# originally planted species) -- but is retained for richness/Shannon/
# Simpson/Pielou, which only need the community matrix.
#
# traits/Plant_tra.xlsx is read via process_seed_utils.R's build_code_lookup(),
# used to align the trait table's 6-letter codes to the abundance table's
# column names.
#
# Output columns: sample, richness, shannon, simpson, pielou_evenness, PD_SES,
# MNTD_SES, FDis.
# =============================================================================

library(tidyverse)
library(picante)
library(FD)
library(ape)
library(readxl)
library(here)  # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

data_dir   <- here("vegetation")
script_dir <- here("r_scripts", "vegetation processing")
phylo_dir  <- file.path(data_dir, "phylogeny")
traits_dir <- file.path(data_dir, "traits")

source(file.path(script_dir, "process_seed_utils.R"))  # SYNONYM_OVERRIDES, build_code_lookup()

set.seed(42)

# =============================================================================
# 1. Load community matrix and tree
# =============================================================================
abundance <- read_csv(here("Veg_abundance.csv"), show_col_types = FALSE)
comm <- abundance %>% select(-sample) %>% as.data.frame()
rownames(comm) <- abundance$sample

tree <- read.tree(file.path(phylo_dir, "tr.analysis.tre"))

# =============================================================================
# 2. Matrix-column-name -> tree-tip-name lookup
# =============================================================================
# Tree tips are lowercase "genus_species". Four species carry different
# taxonomy or punctuation on the tree than the pipeline's matrix column name
# (same 4 species as SYNONYM_OVERRIDES, but mapping the OTHER direction --
# the tree uses the un-overridden taxonomic name):
TREE_TIP_OVERRIDES <- c(
  Koeleria_pyramidata          = "koeleria_macrantha",
  Solidago_rigida              = "oligoneuron_rigidum",
  Vernonia_altissima           = "vernonia_gigantea",
  Symphyotrichum_novae.angliae = "symphyotrichum_novae-angliae"
)

species_cols <- setdiff(colnames(comm), "BAPAUS")
tip_lookup <- tibble(species = species_cols) %>%
  mutate(tip = if_else(species %in% names(TREE_TIP_OVERRIDES),
                        TREE_TIP_OVERRIDES[species], str_to_lower(species)))

stopifnot(all(tip_lookup$tip %in% tree$tip.label))

# =============================================================================
# 3. Trait table: 6-letter code -> matrix column name, then select the full
#    available trait set (numeric + categorical)
# =============================================================================
code_lookup <- build_code_lookup(file.path(traits_dir, "Plant_tra.xlsx"))

my_traits <- read_csv(file.path(traits_dir, "ImputedMiceTraits.2016-01-06.csv"), show_col_types = FALSE) %>%
  left_join(code_lookup %>% select(CODE, matrix_name), by = c("Species" = "CODE")) %>%
  filter(!is.na(matrix_name))

stopifnot(setequal(my_traits$matrix_name, species_cols))

# FD::gowdis() requires any 0/1-only variable to stay class "numeric" -- it
# always auto-detects and treats these as (a)symmetric binary regardless of
# class, and errors if they're factors instead. So the 9 binary root-system/
# n-fixation flags stay numeric; only the genuinely multi-level categorical
# traits (>2 categories) are converted to factor.
numeric_traits <- c(
  "seedMass", "LDMC", "SLA", "LNC", "LCC", "LPC", "SDMC", "circularity",
  "vegetativeHeight", "leafLength", "leafThickness", "leafWidth",
  "petioleLength", "floweringStartcoded", "genome_Use",
  "adventitious", "primary", "bulbs", "corms", "fibrous", "rhizomes",
  "stolons", "tubers", "nFixer"
)
categorical_traits <- c("Lifeform", "photosyntheticPathway", "habitClean", "lifeCycleCoded")
stopifnot(all(c(numeric_traits, categorical_traits) %in% names(my_traits)))

traits_df <- my_traits %>%
  select(matrix_name, all_of(numeric_traits), all_of(categorical_traits)) %>%
  mutate(across(all_of(categorical_traits), as.factor)) %>%
  column_to_rownames("matrix_name")

# =============================================================================
# 4. Species diversity: richness, Shannon, Simpson (Gini-Simpson), Pielou's
#    evenness -- BAPAUS included (only needs the community matrix)
# =============================================================================
species_diversity_metrics <- function(comm) {
  m <- as.matrix(comm)
  richness <- rowSums(m > 0)
  shannon  <- vegan::diversity(m, index = "shannon")
  simpson  <- vegan::diversity(m, index = "simpson")
  pielou   <- ifelse(richness > 1, shannon / log(richness), NA_real_)  # undefined for richness <= 1
  tibble(sample = rownames(m),
         richness = richness, shannon = shannon, simpson = simpson, pielou_evenness = pielou)
}

species_diversity <- species_diversity_metrics(comm)

# =============================================================================
# 5. Phylogenetic diversity: PD-SES and MNTD-SES (Webb et al. 2008)
# =============================================================================
# BAPAUS dropped (no tree tip). Presence/absence, "richness" null model
# (holds observed richness constant while permuting species identity),
# runs = 199 -- same choices as the AMF script.

comm_tree <- comm %>% select(all_of(species_cols))
colnames(comm_tree) <- tip_lookup$tip[match(colnames(comm_tree), tip_lookup$species)]

comm_tree_pa <- as.matrix(comm_tree)
comm_tree_pa[comm_tree_pa > 0] <- 1
storage.mode(comm_tree_pa) <- "integer"
phylo_dist <- cophenetic(tree)

message("Running ses.pd/ses.mntd (199 null-model permutations each)...")
pd_ses   <- ses.pd(comm_tree_pa, tree, null.model = "richness", runs = 199, include.root = TRUE)
mntd_ses <- ses.mntd(comm_tree_pa, phylo_dist, null.model = "richness", runs = 199, abundance.weighted = FALSE)

phylogenetic_diversity <- tibble(
  sample   = rownames(comm_tree_pa),
  PD_SES   = pd_ses$pd.obs.z,
  MNTD_SES = mntd_ses$mntd.obs.z
)

# =============================================================================
# 6. Functional diversity: FDis via FD::dbFD, Gower distance on the full
#    available trait set
# =============================================================================
# BAPAUS dropped (no trait-table row). Abundance-weighted (cover-weighted),
# not presence/absence, same as the AMF script.

comm_mat <- comm %>% select(all_of(species_cols)) %>% as.matrix()
traits_df <- traits_df[colnames(comm_mat), ]  # dbFD requires trait rows and community columns in identical order

message("Running FD::dbFD (Gower distance, ", length(numeric_traits), " numeric + ",
        length(categorical_traits), " categorical traits)...")
fd_result <- dbFD(x = traits_df, a = comm_mat, w.abun = TRUE, calc.FRic = FALSE, calc.FDiv = FALSE,
                   corr = "cailliez", messages = FALSE)

functional_diversity <- tibble(sample = rownames(comm_mat), FDis = fd_result$FDis)

# =============================================================================
# 7. Master table
# =============================================================================
diversity_master <- species_diversity %>%
  left_join(phylogenetic_diversity, by = "sample") %>%
  left_join(functional_diversity, by = "sample")

stopifnot(ncol(diversity_master) == 8, nrow(diversity_master) == nrow(abundance), !anyNA(diversity_master$sample))

# written to the repo root, not data_dir -- this is one of the manuscript's 4 deliverable tables
write_csv(diversity_master, here("Veg_diversity_metrics.csv"))
message("Wrote Veg_diversity_metrics.csv (", ncol(diversity_master), " columns, ",
        nrow(diversity_master), " samples)")
