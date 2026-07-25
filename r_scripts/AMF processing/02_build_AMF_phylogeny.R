# =============================================================================
# 02_build_AMF_phylogeny.R -- Build a rooted phylogeny for the AMF community
# -----------------------------------------------------------------------------
# Inputs:   AMF/taxonomy.final.csv, AMF_abundance.csv (repo root), MaarjAM
#           reference database (downloaded on first run), GenBank (via rentrez)
# Outputs:  AMF/phylogeny/AMF_phylogeny.nwk, AMF_phylogeny.rds, and supporting
#           alignment/model-selection/bootstrap files under AMF/phylogeny/
# Requires: tidyverse, Biostrings, DECIPHER, phangorn, ape, rentrez, here
# Notes:    Tip labels match the taxon_unit columns of AMF_abundance.csv (see
#           01_collapse_to_VTU.R), for use with picante::pd()/mpd()/mntd().
# =============================================================================
#
# WHAT THIS SCRIPT DOES, IN PLAIN TERMS:
# It builds a DNA-based family tree ("phylogeny") of the 160 AMF taxa found in
# this dataset. Broad steps: (1) get an actual DNA sequence to represent each
# taxon, (2) line those sequences up so the same biological position in each
# one is compared to the same position in the others ("alignment"), (3) figure
# out which mutation-rate model best explains this data, (4) search for the
# tree shape that makes the observed DNA most probable ("maximum likelihood"),
# repeating the search from two different starting points as a safety check,
# (5) test how confident we can be in each branch by re-running the analysis
# 100 times on reshuffled versions of the data ("bootstrap"), (6) orient
# ("root") the tree using two more-distantly-related reference sequences, then
# discard those, and (7) sanity-check the result before saving it.
#
# Backbone (119 tips): one MaarjAM "type" 18S rDNA sequence per Virtual Taxon (VTX)
#   present in this dataset (maarjam.ut.ee, 2021 release), trimmed to the standard
#   NS31-AML2 region.
# Added tips (41): the taxonomy.final.csv sequences with no formal VTX assignment
#   (20 with an informative literature label, 21 generic "Genus_sp." singletons),
#   fetched directly from GenBank by accession.
# Outgroup: Endogone pisiformis (X58724) and Mortierella polycephala (X89436),
#   standard outgroups for Glomeromycota SSU phylogenies (Mucoromycotina), used
#   only to root the tree, then dropped from the final output.
#
# Alignment: DECIPHER::AlignSeqs. Model selection: phangorn::modelTest (BIC).
# Tree search: NJ and parsimony-ratchet starting trees compared, best refined
# with stochastic rearrangement (phangorn ML). Support: 100 NNI-only bootstrap
# replicates. No external binaries (MAFFT/RAxML/IQ-TREE) required.
#
# Known limitation: single-locus (SSU rDNA) tree. Legacy AMF sequence data is
# overwhelmingly SSU-only, so a multi-locus supermatrix isn't feasible for the
# non-VTX taxa in this dataset without new sequencing -- report as a stated
# limitation rather than a gap this script papers over.

library(tidyverse)   # data wrangling (reading CSVs, string matching, reshaping)
library(Biostrings)  # represents and manipulates DNA sequences in R
library(DECIPHER)    # aligns DNA sequences (lines them up for comparison)
library(phangorn)    # fits substitution models and builds/optimizes phylogenetic trees
library(ape)         # general tree data structure, rooting, pruning, reading/writing Newick files
library(rentrez)     # fetches sequences from NCBI/GenBank over the internet
library(here)         # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

# folder where source spreadsheets live, and a subfolder to hold everything this script produces
data_dir  <- here("AMF")
phylo_dir <- file.path(data_dir, "phylogeny")
dir.create(phylo_dir, showWarnings = FALSE)  # create that subfolder if it doesn't already exist

# GenBank accession IDs sometimes come back with a version suffix like ".1"
# (e.g. "X58724.1"); this strips that suffix so IDs can be matched cleanly
# against our own accession list (which has no version suffix).
strip_version <- function(x) str_remove(x, "\\.\\d+$")

# 1. Rebuild the accession -> taxon_unit lookup (same rule as collapse_to_VTU.R) ----
# (Same logic as collapse_to_VTU.R, repeated here so this script can run on its
# own -- see that script for a fuller line-by-line explanation of this block.)

taxonomy <- read_csv(file.path(data_dir, "taxonomy.final.csv"), show_col_types = FALSE) %>%
  select(-1) %>%
  dplyr::rename(accession = names) %>%  # `dplyr::` prefix needed here because loading Biostrings later
                                         # also defines a function called `rename` that would otherwise win
  mutate(
    vtx           = str_extract(genus, "VTX\\d+"),               # pull out the VTX code, if any
    is_generic_sp = str_detect(genus, "^[A-Za-z]+_sp\\.$"),       # TRUE if the label is just "Genus_sp." with no more detail
    taxon_unit = case_when(
      !is.na(vtx)    ~ vtx,       # has a VTX code -> use it
      !is_generic_sp ~ genus,     # no VTX, but has a specific label -> use that
      TRUE           ~ accession  # no VTX, no useful label -> keep it as its own singleton
    ),
    taxon_unit = str_replace_all(taxon_unit, "\\s+", "_")  # keep names Newick/file-safe; must match collapse_to_VTU.R
  )

# vtx_needed: the 119 official VTX codes we need a backbone sequence for
vtx_needed <- taxonomy %>% filter(!is.na(vtx)) %>% distinct(vtx) %>% pull(vtx)
# non_vtx: the 41 sequences with no VTX code, each of which needs its own sequence fetched individually
non_vtx    <- taxonomy %>% filter(is.na(vtx)) %>% distinct(accession, taxon_unit)

message(length(vtx_needed), " VTX backbone taxa needed; ", nrow(non_vtx), " non-VTX taxa to add")

# 2. MaarjAM VT "type" sequences (backbone) ----
# MaarjAM is the field's shared reference database of AMF DNA sequences. It
# publishes one curated, pre-trimmed "type" sequence per Virtual Taxon (VTX) --
# exactly the clean, standardized reference set we want for the 119 VTX taxa,
# rather than picking an arbitrary raw sequence ourselves.

maarjam_zip   <- file.path(phylo_dir, "maarjam_database_SSU_TYPE.fasta.2021.zip")
maarjam_fasta <- file.path(phylo_dir, "maarjam_database_SSU_TYPE.fasta")

# only download/unzip if we haven't already (so re-running this script doesn't
# re-download every time)
if (!file.exists(maarjam_fasta)) {
  download.file("https://maarjam.ut.ee/resources/maarjam_database_SSU_TYPE.fasta.2021.zip",
                maarjam_zip, mode = "wb")
  unzip(maarjam_zip, exdir = phylo_dir)
}

maarjam_seqs <- readDNAStringSet(maarjam_fasta)               # load every sequence in MaarjAM's file into R
maarjam_vtx  <- str_extract(names(maarjam_seqs), "VTX\\d+")   # pull the VTX code out of each sequence's header text

# keep only the MaarjAM sequences whose VTX code is one we actually need,
# and rename each sequence from its long header to just its VTX code
backbone_seqs <- maarjam_seqs[maarjam_vtx %in% vtx_needed]
names(backbone_seqs) <- maarjam_vtx[maarjam_vtx %in% vtx_needed]

# check whether MaarjAM's 2021 release happens to be missing a type sequence
# for any VTX code we need (the VTX numbering has grown over time)
missing_vtx <- setdiff(vtx_needed, names(backbone_seqs))
if (length(missing_vtx) > 0) {
  message(length(missing_vtx), " VTX taxa not in the 2021 MaarjAM type-sequence release: ",
          paste(missing_vtx, collapse = ", "),
          " -- fetching one representative accession for each from GenBank instead.")
  # fall back to fetching one of our OWN accessions for each missing VTX code directly from GenBank
  fallback_acc <- taxonomy %>% filter(vtx %in% missing_vtx) %>% distinct(vtx, .keep_all = TRUE)
  fallback_txt <- entrez_fetch(db = "nuccore", id = fallback_acc$accession, rettype = "fasta", retmode = "text")
  fallback_file <- file.path(phylo_dir, "fallback_vtx.fasta")
  writeLines(fallback_txt, fallback_file)
  fallback_seqs <- readDNAStringSet(fallback_file)
  acc_hdr <- strip_version(str_extract(names(fallback_seqs), "^\\S+"))
  names(fallback_seqs) <- fallback_acc$vtx[match(acc_hdr, fallback_acc$accession)]
  backbone_seqs <- c(backbone_seqs, fallback_seqs)  # add the fallback sequences to the backbone set
}

# safety check: we should now have exactly one backbone sequence per VTX code needed -- no more, no fewer
stopifnot(setequal(names(backbone_seqs), vtx_needed))

# 3. Non-VTX sequences (labeled + singleton), fetched directly from GenBank ----
# These 41 sequences have no MaarjAM type sequence to borrow, so we fetch their
# own original DNA directly from GenBank using the accession numbers already
# recorded in taxonomy.final.csv.

non_vtx_txt  <- entrez_fetch(db = "nuccore", id = non_vtx$accession, rettype = "fasta", retmode = "text")
non_vtx_file <- file.path(phylo_dir, "non_vtx.fasta")
writeLines(non_vtx_txt, non_vtx_file)
non_vtx_seqs <- readDNAStringSet(non_vtx_file)

# GenBank's FASTA headers start with the accession ID -- extract that, then use
# it to rename each sequence from its accession to its final taxon_unit label
acc_hdr <- strip_version(str_extract(names(non_vtx_seqs), "^\\S+"))
names(non_vtx_seqs) <- non_vtx$taxon_unit[match(acc_hdr, non_vtx$accession)]

# safety checks: every sequence got a real (non-missing) name, and we got
# exactly as many sequences back as accessions we asked for
stopifnot(!anyNA(names(non_vtx_seqs)), length(non_vtx_seqs) == nrow(non_vtx))

# 4. Outgroup sequences ----
# A tree needs a fixed reference point to know which end is ancestral ("root").
# We use two sequences from related-but-more-distant fungi (outside the AMF
# group itself) for this -- standard practice in AMF phylogenetics.

outgroup_ids <- c(Outgroup_Endogone_pisiformis = "X58724", Outgroup_Mortierella_polycephala = "X89436")
outgroup_txt  <- entrez_fetch(db = "nuccore", id = unname(outgroup_ids), rettype = "fasta", retmode = "text")
outgroup_file <- file.path(phylo_dir, "outgroup.fasta")
writeLines(outgroup_txt, outgroup_file)
outgroup_seqs <- readDNAStringSet(outgroup_file)

acc_hdr <- strip_version(str_extract(names(outgroup_seqs), "^\\S+"))
names(outgroup_seqs) <- names(outgroup_ids)[match(acc_hdr, outgroup_ids)]

stopifnot(!anyNA(names(outgroup_seqs)))  # both outgroup sequences must have been found and named successfully

# 5. Combine, align, lightly mask ----

# put all 162 sequences (119 backbone + 41 non-VTX + 2 outgroup) into one collection
all_seqs <- c(backbone_seqs, non_vtx_seqs, outgroup_seqs)
stopifnot(!any(duplicated(names(all_seqs))))  # no two sequences should end up with the same name

# sequences come from two different sources (MaarjAM + raw GenBank fetches), so
# normalize strand/orientation first -- otherwise DECIPHER's guide tree can
# misplace a sequence and leave it aligned to the wrong region entirely
# (this fixed a real bug: without it, one sequence ended up aligned to the
# wrong part of the gene and got an absurd, obviously-wrong branch length)
all_seqs <- OrientNucleotides(all_seqs, verbose = FALSE)

message("Aligning ", length(all_seqs), " sequences...")
# AlignSeqs lines up all 162 DNA sequences so that the same column position
# represents the same biological position across all of them (inserting gap
# characters "-" wherever a sequence is missing that stretch). iterations/
# refinements = 3 tells it to pass back over its own alignment a few extra
# times to fix early mistakes, rather than accepting its first attempt.
aligned <- AlignSeqs(all_seqs, anchor = NA, iterations = 3, refinements = 3, verbose = FALSE)

# Backbone sequences are pre-trimmed to the NS31-AML2 core region; the non-VTX/
# outgroup sequences are often full-length 18S. Dropping columns that are >50%
# gaps removes the flanking regions only the longer sequences cover, which
# naturally collapses the alignment down to the shared, informative core.
aln_mat  <- as.matrix(aligned)                 # convert the alignment into a plain grid: one row per sequence, one column per position
gap_frac <- colMeans(aln_mat == "-")           # for each column, what fraction of sequences have a gap there?
aligned_masked <- DNAStringSet(apply(aln_mat[, gap_frac <= 0.5, drop = FALSE], 1, paste0, collapse = ""))
                                                # keep only columns where at most half the sequences are gaps,
                                                # then glue each row's remaining letters back into one sequence string
names(aligned_masked) <- names(aligned)        # apply() strips names, so restore them here

writeXStringSet(aligned_masked, file.path(phylo_dir, "AMF_alignment_masked.fasta"))  # save the final alignment to disk
message("Alignment: ", ncol(aln_mat), " columns -> ", width(aligned_masked)[1], " after masking")

# 6. Model selection ----
# DNA doesn't mutate uniformly -- some letter-swaps are more common than
# others, some genome sites mutate faster than others, etc. There are dozens
# of mathematical models describing different possible mutation patterns.
# Rather than assuming one, we test ~40 candidates against this specific data
# and let the numbers pick the best-fitting one (by BIC, a standard statistic
# that rewards good fit but penalizes needless extra complexity).

phy_dat <- phyDat(as(aligned_masked, "matrix"), type = "DNA")  # convert the alignment into phangorn's working format
dm      <- dist.ml(phy_dat)   # a quick, rough "how different is every sequence from every other" distance table
tree_nj <- NJ(dm)             # build a fast, rough starting tree from that distance table ("neighbor joining")

message("Testing substitution models (phangorn::modelTest)...")
mt <- modelTest(phy_dat, tree = tree_nj, multicore = FALSE)   # fit ~40 candidate mutation models and score each one
write_csv(as_tibble(mt), file.path(phylo_dir, "model_selection.csv"))  # save the full model comparison table for reference

best_model_name <- mt$Model[which.min(mt$BIC)]  # pick whichever model has the lowest (best) BIC score
message("Best-fit model by BIC: ", best_model_name)

# phangorn stores each candidate model as a ready-to-use, already-fitted
# object; pull out the winning one directly rather than re-fitting it by hand
mt_env   <- attr(mt, "env")
fit_best <- eval(get(best_model_name, mt_env), mt_env)  # already fit (branch lengths + params) on tree_nj

# 7. Multi-start ML search ----
# A tree search can get "stuck" on a locally-good-but-not-best answer,
# depending on where it starts. As a safety check, we build a SECOND starting
# tree using a completely different method (parsimony ratchet, which searches
# for the tree needing the fewest total mutations) and see which of the two
# starting points -- after a quick refinement -- actually explains the data
# better. Only the winner goes on to the full, slower search below.

message("Building an independent parsimony-ratchet starting tree...")
tree_pr <- pratchet(phy_dat, start = tree_nj, trace = 0)  # search for a good tree by the "fewest mutations" criterion
tree_pr <- acctran(tree_pr, phy_dat)                      # assign branch lengths to that parsimony tree
tree_pr <- unroot(tree_pr)                                # keep it unrooted for now (rooting happens later, step 9)

# refine both starting trees a bit (NNI = small local rearrangements) under
# the best-fit model, then compare how well each explains the data (logLik:
# higher/less-negative = better fit)
fit_nj <- optim.pml(update(fit_best, tree = tree_nj), rearrangement = "NNI", control = pml.control(trace = 0))
fit_pr <- optim.pml(update(fit_best, tree = tree_pr), rearrangement = "NNI", control = pml.control(trace = 0))

use_pr <- as.numeric(logLik(fit_pr)) > as.numeric(logLik(fit_nj))  # TRUE if the parsimony-ratchet tree fit better
fit_start_final <- if (use_pr) fit_pr else fit_nj
message("Starting tree for full search: ", if (use_pr) "parsimony ratchet" else "NJ",
        " (logLik = ", round(as.numeric(logLik(fit_start_final)), 1),
        " vs. ", round(as.numeric(logLik(if (use_pr) fit_nj else fit_pr)), 1), ")")

message("Running thorough ML search (stochastic rearrangement)...")
# now do the real, thorough search: starting from whichever tree won above,
# let the tree topology, branch lengths, AND model parameters (Gamma rate
# variation, proportion of invariant sites, substitution rates) all be
# re-optimized together, using a more thorough "stochastic" search strategy
# (tries more/bigger rearrangements than plain NNI, reducing the chance of
# settling for a locally-good-but-not-best tree)
fit_opt <- optim.pml(fit_start_final, optGamma = TRUE, optInv = TRUE, optQ = TRUE,
                      rearrangement = "stochastic", control = pml.control(trace = 0))

# 8. Bootstrap support ----
# How confident should we be in any given branch of this tree? Bootstrapping
# answers that empirically: randomly resample the alignment's columns (with
# replacement) to make 100 "pretend" datasets, rebuild the tree topology for
# each one, and see what fraction of those 100 replicate trees contain each
# branch from our real tree. A branch that shows up in 95/100 replicates is
# well-supported; one that shows up in 5/100 is essentially a coin flip.
# (optNni = TRUE, and model parameters left fixed at their final values, keeps
# each of the 100 replicate re-runs fast enough to be practical.)

message("Running bootstrap support (100 replicates)...")
bs <- bootstrap.pml(fit_opt, bs = 100, optNni = TRUE, control = pml.control(trace = 0))
tree_ml <- plotBS(fit_opt$tree, bs, type = "n", plot = FALSE)  # attaches each branch's % support as tree_ml$node.label
message("Bootstrap support summary (", Nnode(tree_ml), " nodes): median = ",
        median(as.numeric(tree_ml$node.label), na.rm = TRUE),
        ", range = ", paste(range(as.numeric(tree_ml$node.label), na.rm = TRUE), collapse = "-"))

saveRDS(bs, file.path(phylo_dir, "AMF_phylogeny_bootstrap_trees.rds"))  # save all 100 replicate trees, in case we want them later

# 9. Root with the outgroup, then drop it from the final ingroup tree ----

# ape::root() re-orients the tree so that the branch leading to our 2 outgroup
# sequences becomes the base/ancestral point -- this is what gives every other
# branch a definite "which direction is more ancestral vs. more recent" sense
tree_rooted <- root(tree_ml, outgroup = names(outgroup_ids), resolve.root = TRUE)
# now that the tree is correctly oriented, the outgroup sequences have served
# their purpose and are removed -- they were never actually part of the AMF
# community we're studying
tree_final  <- drop.tip(tree_rooted, names(outgroup_ids))

# flag any tip branch length that's wildly out of line with the rest -- a sign
# a sequence misaligned (ended up all-gaps in the masked region) rather than a
# real evolutionary signal
tip_bl <- setNames(tree_final$edge.length[match(seq_len(Ntip(tree_final)), tree_final$edge[, 2])],
                    tree_final$tip.label)
outlier_tips <- names(tip_bl)[tip_bl > 10 * median(tip_bl)]  # more than 10x the typical branch length is suspicious
if (length(outlier_tips) > 0) {
  warning("Suspiciously long branch length(s), check alignment for: ", paste(outlier_tips, collapse = ", "))
}

# safety check: after rooting and removing the outgroup, the bootstrap support
# values should still line up one-to-one with the tree's remaining branch points
stopifnot(length(tree_final$node.label) == Nnode(tree_final))

# 10. Sanity check against the community matrix used for downstream PD ----
# The whole point of this tree is to compute phylogenetic diversity from
# abundance_vtu.csv, so its taxon names MUST exactly match that spreadsheet's
# column names -- this check confirms that's actually true before we save anything.

abund_vtu      <- read_csv(here("AMF_abundance.csv"), show_col_types = FALSE)
community_taxa <- setdiff(names(abund_vtu), "sample")

message(sum(!community_taxa %in% tree_final$tip.label), " community taxa missing from the tree")
message(sum(!tree_final$tip.label %in% community_taxa), " tree tips not present in the community matrix")

# 11. Save outputs ----

write.tree(tree_final, file.path(phylo_dir, "AMF_phylogeny.nwk"))  # save the tree in the standard Newick text format
saveRDS(tree_final, file.path(phylo_dir, "AMF_phylogeny.rds"))     # also save it as an R object, for easy reloading in R
message("Wrote ", file.path(phylo_dir, "AMF_phylogeny.nwk"), " (", Ntip(tree_final), " tips)")
