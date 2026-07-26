# =============================================================================
# 03_plot_AMF_phylogeny.R -- Plot the AMF phylogeny, tips colored by family
# -----------------------------------------------------------------------------
# Inputs:   AMF/phylogeny/AMF_phylogeny.nwk, AMF/taxonomy.final.csv,
#           AMF/phylogeny/maarjam_database_SSU_TYPE.fasta,
#           AMF/phylogeny/model_selection.csv
# Outputs:  AMF/phylogeny/AMF_phylogeny.png
# Requires: tidyverse, ape, Biostrings, here
# =============================================================================
#
# WHAT THIS SCRIPT DOES, IN PLAIN TERMS:
# Draws the tree built by build_AMF_phylogeny.R as a circular ("fan") diagram:
# each tip's text color shows its taxonomic family, and a dot at each branch
# point shows how confident we can be in that branch (bootstrap support --
# bigger/darker dot = more confident), so the picture is honest about which
# parts of the tree are well-resolved and which aren't.

library(tidyverse)  # data wrangling
library(ape)        # reads the tree file and draws it
library(Biostrings) # reads MaarjAM's reference sequence headers (authoritative family per VTX)
library(here)        # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

data_dir  <- here("AMF")
phylo_dir <- file.path(data_dir, "phylogeny")

tree <- read.tree(file.path(phylo_dir, "AMF_phylogeny.nwk"))  # load the tree that build_AMF_phylogeny.R produced

# Rebuild the accession -> taxon_unit -> family lookup (same rule as build_AMF_phylogeny.R)
# (identical logic to the other two scripts -- see collapse_to_VTU.R for the
# fullest line-by-line explanation of this block)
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
    taxon_unit = str_replace_all(taxon_unit, "\\s+", "_")  # must match collapse_to_VTU.R / build_AMF_phylogeny.R
  )

# For VTX-backed taxa, override family with MaarjAM's own official
# type-sequence classification (authoritative at the VT level) before
# collapsing to one row per taxon_unit -- 2 taxon_units (VTX00056, VTX00063)
# have member accessions that disagree on family among themselves (old vs.
# current nomenclature on different GenBank submission dates for the same
# VT). MaarjAM's classification is the actual authority these sequences were
# grouped under; non-VTX taxa (single accession each) keep their own
# accession's family.
maarjam_seqs <- readDNAStringSet(file.path(phylo_dir, "maarjam_database_SSU_TYPE.fasta"))
maarjam_family_lookup <- tibble(
  vtx = str_extract(names(maarjam_seqs), "VTX\\d+"),
  family_maarjam = str_match(names(maarjam_seqs), "\\| ([A-Za-z]+) ")[, 2]
) %>% distinct(vtx, .keep_all = TRUE)

# build a simple lookup table: taxon_unit -> family name, one row per taxon_unit
family_lookup <- taxonomy %>%
  left_join(maarjam_family_lookup, by = "vtx") %>%
  mutate(family = coalesce(family_maarjam, family)) %>%
  distinct(taxon_unit, family) %>%
  distinct(taxon_unit, .keep_all = TRUE) %>%   # safe now -- MaarjAM already resolved any VTX-level disagreement above
  deframe()                                     # convert the 2-column table into a named lookup vector

families <- family_lookup[tree$tip.label]  # look up each tip's family, in the same order as the tree's tips
stopifnot(!anyNA(families))                # every tip must have found a family -- NA would mean a naming mismatch

fam_levels <- sort(unique(families))  # the distinct family names present, alphabetically
palette <- setNames(
  c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000"),  # 8 distinct colors
  fam_levels                                                                                    # one assigned to each family
)
tip_colors <- palette[families]  # look up each tip's assigned color, in tip order

# Bootstrap support (0-1 proportion, from 100 replicates) as node symbols.
# Only show nodes with >=50% support to keep the fan legible; size/darkness
# scale continuously with support so weakly-resolved regions of the tree are
# visually honest rather than hidden.
support   <- as.numeric(tree$node.label)      # the bootstrap % (as a 0-1 proportion) saved at each branch point
show_node <- which(support >= 0.5)            # only decorate branch points with at least 50% support
support_shade <- gray(1 - support[show_node]) # convert each support value into a shade of gray (darker = higher support)

# read back the model-selection table saved by build_AMF_phylogeny.R, purely
# to print the winning model's name in the figure caption below
model_table <- read_csv(file.path(phylo_dir, "model_selection.csv"), show_col_types = FALSE)
best_model_name <- model_table$Model[which.min(model_table$BIC)]

png(file.path(phylo_dir, "AMF_phylogeny.png"), width = 4200, height = 4200, res = 300)  # open a large, high-resolution image file to draw into
par(mar = c(1, 1, 1, 1))  # shrink the plot margins so the tree fills almost the whole image
plot(tree, type = "fan", cex = 0.45, tip.color = tip_colors, label.offset = 0.002,
     no.margin = TRUE)  # draw the tree as a circle ("fan"), tip labels colored by family
# overlay a small circle at each well-supported branch point; node numbers
# need + Ntip(tree) because ape numbers tips 1..160 and internal branch
# points 161 onward, but `support` was indexed starting from the first
# internal branch point (1)
nodelabels(node = show_node + Ntip(tree), pch = 21, cex = 0.5 + support[show_node],
           bg = support_shade, col = "black", lwd = 0.3)
legend("topleft", legend = fam_levels, col = palette[fam_levels], pch = 19,
       bty = "n", cex = 0.9, title = "Family")  # color key for family
legend("bottomleft",
       legend = c("Bootstrap support (>=50%)", "50%", "75%", "100%"),
       pch = c(NA, 21, 21, 21), pt.bg = c(NA, gray(0.5), gray(0.25), gray(0)),
       pt.cex = c(NA, 1.0, 1.25, 1.5), bty = "n", cex = 0.9)  # size/shade key for bootstrap support
mtext(paste0("Model: ", best_model_name, " (BIC-selected) | 100 bootstrap replicates | median support = ",
             round(median(support), 2), " | single-locus SSU rDNA"),
      side = 1, line = -1, cex = 0.6, adj = 0)  # small caption along the bottom stating key methodology facts
dev.off()  # finish drawing and write the image file to disk

message("Wrote ", file.path(phylo_dir, "AMF_phylogeny.png"))
