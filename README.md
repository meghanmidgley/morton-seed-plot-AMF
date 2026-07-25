# Morton Arboretum Seed-Plot AMF & Vegetation Diversity

Data-processing pipeline behind a manuscript on arbuscular mycorrhizal fungal
(AMF) and plant community diversity in prairie restoration seed plots at the
Morton Arboretum. This repository contains the code and (mostly) the data
needed to reproduce the pipeline's 4 deliverable tables and the plot spatial
data. It does not contain the downstream statistical analyses/models used in
the manuscript itself.

## Repository structure

```
AMF_abundance.csv           # deliverable: sample x AMF-taxon read-count matrix
AMF_diversity_metrics.csv   # deliverable: per-sample AMF diversity metrics
Veg_abundance.csv           # deliverable: sample x plant-species cover matrix
Veg_diversity_metrics.csv   # deliverable: per-sample plant diversity metrics

AMF/                        # AMF sequencing/trait/phylogeny inputs & intermediate outputs
  taxonomy.final.csv, abundance.final.csv   # raw per-accession inputs
  phylogeny/                                # built AMF phylogeny + supporting files
  traits/                                   # trait tables (hand-curated + derived)
    trait references/                       # 3rd-party trait databases (see Data sources)

vegetation/                 # vegetation survey inputs & intermediate outputs
  VegetationCover.*.xlsx, matrix.of.planted.species_alt.csv
  phylogeny/, traits/

spatial/                    # seed-plot shapefile + derived plot centroids

r_scripts/
  00_download_external_data.R       # fetch the 3 external trait databases
  AMF processing/                   # 01-08, run in order
  vegetation processing/            # 01-04, run in order (+ process_seed_utils.R, a shared library)
  spatial processing/               # 01, independent (reads vegetation/01's output)
```

`originals/`, `figures/`, and a few top-level analysis scripts (used for the
manuscript's statistical models, not for producing the 4 deliverable tables
above) are outside this repository's scope and are gitignored.

## Reproducing the pipeline

1. Clone the repo and open it as your R working directory (paths are
   resolved relative to the repo root via the `here` package, anchored by
   the `.here` file — this works regardless of where you clone it).
2. Install dependencies (see below).
3. Run `r_scripts/00_download_external_data.R` once. See "Data sources" below
   — as of this writing, all 3 downloads require a one-time manual step
   (the script tells you exactly what to do if the automatic attempt fails).
4. Run the AMF pipeline in order: `r_scripts/AMF processing/01_collapse_to_VTU.R`
   through `08_calculate_diversity.R`.
5. Run the vegetation pipeline in order: `r_scripts/vegetation processing/01_process_seasonal_cover.R`
   through `04_process_veg_diversity_indices.R`.
6. Run `r_scripts/spatial processing/01_calculate_plot_centroids.R` (depends
   on vegetation step 01's output).

Each script's header comment states its inputs, outputs, and required
packages. `02_build_AMF_phylogeny.R` is by far the slowest step (sequence
alignment, maximum-likelihood tree search, 100 bootstrap replicates, plus
GenBank/MaarjAM downloads) — expect it to take a while.

### Dependencies

CRAN: `tidyverse`, `here`, `readxl`, `ape`, `picante`, `FD`, `vegan`, `sf`, `rentrez`

Bioconductor (`BiocManager::install(...)`): `Biostrings`, `DECIPHER`, `phangorn`

## Data sources

Three trait-reference datasets are fetched from their original public
sources rather than redistributed in this repository (`r_scripts/00_download_external_data.R`):

- **MycoDB** — Chaudhary VB, Rúa MA, Antoninka A, et al. (2016). MycoDB, a
  global database of plant response to mycorrhizal fungi. *Scientific Data*
  3:160028. https://doi.org/10.1038/sdata.2016.28 — data:
  https://datadryad.org/dataset/doi:10.5061/dryad.723m1 (version 4)
- **TraitAM** — Chaudhary VB, Nokes L, Gonzalez J, et al. (2025). TraitAM, a
  global spore trait database for arbuscular mycorrhizal fungi. *Scientific
  Data* 12:588. https://doi.org/10.1038/s41597-025-04940-x — data:
  https://datadryad.org/dataset/doi:10.5061/dryad.6hdr7sr8z. Note: this is a
  newer/updated release of the database than what this project originally
  used (its reference PDFs cite an earlier "Sale et al. 2021" source); the
  column schema matches exactly, but the underlying data has been updated.
- **Life-history strategy (AMF-RSI)** — Odriozola I, Wesener F, Baldrian P,
  et al. (2026). A root–soil association index reveals life-history
  strategies of arbuscular mycorrhizal fungi. *New Phytologist* (open
  access). https://doi.org/10.1111/nph.71338 — Table S1 of the Supporting
  Information.

As of this writing, none of the 3 sources can be fetched by a plain,
unauthenticated download request — Dryad and Wiley both serve a bot-
verification challenge page instead of the file. `00_download_external_data.R`
attempts the download, detects this, and prints exact manual-download
instructions (source page + expected local filename/path) when it happens.
This is a one-time step per clone; the script skips already-present files on
subsequent runs.

Reference PDFs for the above (and for a fourth trait source, Hart 2002) are
kept locally under `AMF/traits/trait references/` for citation purposes but
are not committed to this repository, since they are copyrighted journal
articles.

## License

Not yet assigned.
