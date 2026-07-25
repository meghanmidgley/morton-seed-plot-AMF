# =============================================================================
# 01_calculate_plot_centroids.R -- Calculate the center lat/long of each plot
#                                   polygon in Seed_Plots_and_Controls.shp
# -----------------------------------------------------------------------------
# Inputs:   spatial/Seed_Plots_and_Controls.shp (+ sidecar files),
#           vegetation/VegetationCover.2018.05.processed.csv (for the surveyed-
#           plot ID filter)
# Outputs:  spatial/plot_centroids.csv, figures/plot_centroids_check_map.png
# Requires: tidyverse, sf, here
# =============================================================================
#
# WHAT THIS SCRIPT DOES, IN PLAIN TERMS:
# The seed-plot boundaries were digitized as polygons (one polygon per plot)
# in a GIS shapefile. For downstream spatial analyses (e.g. joining plots to
# environmental rasters, computing distances between plots, mapping sample
# points) we often just need ONE representative coordinate per plot rather
# than the full polygon outline. This script reads in the plot polygons,
# calculates the geometric center (centroid) of each one, and writes out a
# plain table of plot ID + center latitude/longitude that can be joined to
# any other plot-level dataset (abundance, traits, etc.) by Id. The shapefile
# contains more plots (111) than we actually need -- it's filtered down to
# just the plots that appear in VegetationCover.2018.05.processed.csv, and a
# simple map with plot-ID labels is drawn at the end so the filtered set can
# be checked visually before it's used anywhere else.
#
# A NOTE ON THE ID COLUMN:
# The shapefile's `Plot_ID` attribute is blank (0) for every single feature,
# so it can't be used as an identifier here. `Id` is used instead -- it's
# unique for every feature except two (Id == 0, TARGET_FID 360 and 377),
# which are otherwise entirely blank across every attribute column (no
# Block/Type/soil-chemistry values either) and look like leftover
# placeholder/control polygons rather than real data-bearing plots. Neither
# is a surveyed plot, so both drop out naturally in the filtering step below.
#
# A NOTE ON HOW CENTROIDS ARE CALCULATED:
# Polygon centroids are calculated on PLANAR (projected) coordinates -- math
# that assumes a flat surface. Our plot boundaries are stored in geographic
# coordinates (latitude/longitude, i.e. positions on a curved surface), so we
# first reproject to a local flat (UTM) coordinate system, compute the
# centroid there (where "flat-surface" math is valid and accurate), and then
# reproject the resulting centroid points back to latitude/longitude for
# reporting. Skipping the reprojection step still runs in sf, but produces a
# warning and a very slightly distorted centroid -- for plots this small the
# distortion is negligible, but we do it properly anyway since it costs
# nothing.

library(tidyverse)  # data-wrangling toolkit (dplyr, readr, ggplot2, etc.) used below
library(sf)          # "simple features" package -- reads shapefiles and does the centroid/reprojection geometry
library(here)        # resolves paths relative to the repo root (anchored by the .here file), regardless of working directory

# folders where the source files live, and where outputs will be saved
spatial_dir <- here("spatial")
veg_dir     <- here("vegetation")
figures_dir <- here("figures")

# Read the plot polygons ----

# Seed_Plots_and_Controls.shp has one row (polygon) per plot, with attribute
# columns describing the plot (Plot_ID, Block, Type, soil chemistry, etc.).
plots <- st_read(
  file.path(spatial_dir, "Seed_Plots_and_Controls.shp"),
  quiet = TRUE
)

# sanity check: confirm every feature is a polygon (or multipolygon) -- if
# some other geometry type snuck in, centroid math below still "works" but
# wouldn't mean what we think it means (e.g. centroid of a line)
stopifnot(all(st_geometry_type(plots) %in% c("POLYGON", "MULTIPOLYGON")))

# Repair invalid ring geometry ----

# Every polygon in this particular shapefile is missing its ring-closing
# vertex (the last point of the outline doesn't match the first point) --
# a malformed-but-common export quirk. R's default spherical geometry
# engine (s2) silently tolerates this on read, but the flat-earth (GEOS)
# engine used for the UTM reprojection below does not, and errors out with
# "Points of LinearRing do not form a closed linestring". st_make_valid()
# repairs this (and any other minor topology issues) before we reproject.
plots <- st_make_valid(plots)

# Filter down to just the plots we actually need ----

# VegetationCover.2018.05.processed.csv has one row per surveyed plot, with
# its `Plot ID` column holding the same plot-numbering scheme as the
# shapefile's `Id` column. Read just that ID column and use it to keep only
# the shapefile polygons that correspond to a surveyed plot -- the shapefile
# has 111 features total, but we only need the subset that was actually
# sampled.
veg_plot_ids <- read_csv(file.path(veg_dir, "VegetationCover.2018.05.processed.csv"), show_col_types = FALSE) %>%
  pull(`Plot ID`) %>%
  unique()

# sanity check: every surveyed plot ID should have a matching polygon -- if
# this fails, the vegetation data references a plot that doesn't exist in
# the shapefile (or the ID numbering schemes don't actually line up), and we
# should stop and investigate rather than silently drop survey plots
stopifnot(all(veg_plot_ids %in% plots$Id))

plots <- plots %>%
  filter(Id %in% veg_plot_ids)

# sanity check: filtering should leave exactly the plots we asked for, with
# no duplicates introduced by the filter itself
stopifnot(nrow(plots) == length(veg_plot_ids))

# Reproject to a local flat coordinate system ----

# The plots sit around 41.82 N, -88.09 W (near the Morton Arboretum, IL),
# which falls in UTM zone 16N. EPSG:32616 is the standard projected
# coordinate reference system (CRS) for that zone, with coordinates in
# meters -- this is what makes the centroid calculation below geometrically
# accurate rather than just approximate.
plots_utm <- plots %>%
  st_transform(crs = 32616)

# Calculate each polygon's centroid, then convert back to lat/long ----

plot_centroids <- plots_utm %>%
  # THE ACTUAL CENTROID STEP: replace each plot's polygon outline with a
  # single point at its geometric center, still in the flat UTM CRS.
  st_centroid() %>%
  # reproject that center point back to geographic coordinates (WGS84,
  # EPSG:4326) so the result is expressed as ordinary latitude/longitude
  st_transform(crs = 4326) %>%
  # pull the point coordinates out of the geometry column into their own
  # plain numeric columns -- this also drops the sf geometry, leaving a
  # normal tibble that's easy to write to csv and join elsewhere
  mutate(
    center_lon = st_coordinates(.)[, "X"],
    center_lat = st_coordinates(.)[, "Y"]
  ) %>%
  st_drop_geometry() %>%
  # keep just the plot identifier and its center coordinates -- drop the
  # many soil-chemistry / trait attribute columns carried over from the
  # shapefile, since those live in other files and aren't needed here
  select(Id, center_lon, center_lat)

# sanity check: one centroid per input polygon, no missing coordinates, and
# no duplicate plot IDs slipping through the filter above
stopifnot(nrow(plot_centroids) == nrow(plots))
stopifnot(all(!is.na(plot_centroids$center_lon), !is.na(plot_centroids$center_lat)))
stopifnot(!anyDuplicated(plot_centroids$Id))

# save the plot-level centroid table for use in downstream spatial analyses
write_csv(plot_centroids, file.path(spatial_dir, "plot_centroids.csv"))

# Basic map for a visual check ----

# Plot the (already-filtered) plot polygons with their Id labels at each
# centroid -- a quick sanity map to eyeball before trusting these
# coordinates in any downstream spatial analysis (e.g. confirming the right
# plots were kept, no plot looks wildly out of place, labels aren't
# obviously mismatched).
plot_map <- ggplot() +
  geom_sf(data = plots, fill = "grey90", color = "grey40") +
  geom_text(
    data = plot_centroids,
    aes(x = center_lon, y = center_lat, label = Id),
    size = 2.5,
    color = "firebrick"
  ) +
  labs(title = "Seed plots included in vegetation survey", x = NULL, y = NULL) +
  theme_minimal()

ggsave(file.path(figures_dir, "plot_centroids_check_map.png"), plot_map, width = 8, height = 8, dpi = 300)
