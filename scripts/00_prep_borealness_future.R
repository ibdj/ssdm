# 00_prep_borealness_future
# version 2026-12-14
# Borealness index (B, B-std) for all recorded species from GBIF occurrences in
# the boreal and tundra biomes (WWF), counted as occupied 50 km cells.
# Outputs: gbif_backbone_match_all.rds, keys_all.rds, occ_raw_all.rds,
#          occ_clean_all.rds, biome_r.tif, idx_all.rds, idx_modelable.rds
# GBIF download: DOI 10.15468/dl.ac73b3 (key 0000143-261214114630708)

#### packages ##################################################################
library(rgbif)
library(CoordinateCleaner)
library(sf)
library(terra)
library(tidyverse)

#### 1. match full species list to GBIF backbone ###############################
all_species <- read_rds("data/species_frequency.rds") |>
  dplyr::pull(taxon) |>
  unique()

length(all_species)

matched_all <- purrr::map(all_species, \(x) {
  r <- tryCatch(rgbif::name_backbone(name = x), error = \(e) NULL)
  if (is.null(r)) { Sys.sleep(5); r <- rgbif::name_backbone(name = x) }
  r |> dplyr::mutate(verbatim_name = x)
}, .progress = TRUE) |>
  purrr::list_rbind()

# cases to review by hand: not an exact accepted species match
matched_all |>
  dplyr::filter(!(matchType == "EXACT" & status == "ACCEPTED" & rank == "SPECIES")) |>
  dplyr::select(verbatim_name, scientificName, rank, status, matchType) |>
  print(n = Inf)

# manual decisions:
# - Gnaphalium supinum -> Omalotheca supina (matched only to genus)
# - Phleum commutatum  -> Phleum alpinum (matched only to family)
# - Linnaea borealis ssp. americana -> species key for the download; restricted
#   to North America and Greenland in step 3b (subspecies by geography)
# - Hieracium hyparcticum: excluded, taxonomic concept differs between GBIF and POWO
fix_names <- c("Gnaphalium supinum"              = "Omalotheca supina",
               "Phleum commutatum"               = "Phleum alpinum",
               "Linnaea borealis ssp. americana" = "Linnaea borealis")

rematched <- purrr::imap(fix_names, \(new, old)
                         rgbif::name_backbone(name = new) |> dplyr::mutate(verbatim_name = old)) |>
  purrr::list_rbind()

matched_final <- matched_all |>
  dplyr::filter(!verbatim_name %in% c(names(fix_names), "Hieracium hyparcticum")) |>
  dplyr::bind_rows(rematched) |>
  dplyr::mutate(key = dplyr::coalesce(acceptedUsageKey, usageKey))

# species-level key under which GBIF files each taxon's records
# (differs from the accepted key for e.g. subspecies such as Deschampsia alpina)
matched_final <- matched_final |>
  dplyr::mutate(occ_key = purrr::map_chr(key, \(k)
                                         as.character(rgbif::name_usage(key = k)$data$speciesKey)))

# checks
nrow(matched_final) == length(all_species) - 1                # TRUE expected
table(matched_final$rank, matched_final$matchType)             # only SPECIES; EXACT/VARIANT
stopifnot(!any(duplicated(matched_final$key)))                 # no field names merged
stopifnot(!any(duplicated(matched_final$occ_key)))

keys_all <- unique(matched_final$key)
length(keys_all)                                               # 79 expected

#### 2. one bulk download (needs GBIF credentials in .Renviron) ################
# run once; later runs read the saved file
if (!file.exists("data/occ_raw_all.rds")) {
  d_all <- occ_download(
    pred_in("taxonKey", keys_all),
    pred("hasCoordinate", TRUE),
    pred("hasGeospatialIssue", FALSE),
    pred_lt("coordinateUncertaintyInMeters", 10000),
    pred_in("basisOfRecord", c("PRESERVED_SPECIMEN", "HUMAN_OBSERVATION")),
    format = "SIMPLE_CSV"
  )
  occ_download_wait(d_all)
  occ_download_get(d_all, path = ".", overwrite = TRUE)
}

occ_all <- occ_download_import(key = "0000143-261214114630708", path = ".",
                               select = c("speciesKey", "species", "infraspecificEpithet",
                                          "decimalLongitude", "decimalLatitude",
                                          "countryCode", "basisOfRecord",
                                          "coordinateUncertaintyInMeters"))

nrow(occ_all)                       # 9,450,224 expected
dplyr::n_distinct(occ_all$species)  # 79 expected

#### 3. clean ##################################################################
occ_clean_all <- occ_all |>
  as.data.frame() |>
  cc_val(lon = "decimalLongitude", lat = "decimalLatitude") |>
  cc_equ(lon = "decimalLongitude", lat = "decimalLatitude") |>
  cc_zero(lon = "decimalLongitude", lat = "decimalLatitude") |>
  cc_cen(lon = "decimalLongitude", lat = "decimalLatitude", buffer = 1000) |>
  cc_inst(lon = "decimalLongitude", lat = "decimalLatitude")

#### 3b. Linnaea borealis ssp. americana by geography ##########################
# few records are identified to subspecies; americana = North America and
# Greenland, excluding records identified as another subspecies
occ_clean_all <- occ_clean_all |>
  dplyr::filter(species != "Linnaea borealis" |
                  (countryCode %in% c("CA", "US", "GL") &
                     !infraspecificEpithet %in% c("borealis", "longiflora", "pallida", "sulphurescens")))

dplyr::n_distinct(occ_clean_all$species)                          # 79 expected
occ_clean_all |> dplyr::filter(species == "Linnaea borealis") |> nrow()   # ~24,650

#### 4. biome raster: WWF ecoregions, boreal (6) / tundra (11), 50 km grid #####
if (!file.exists("data/biome_r.tif")) {
  eco <- st_read("data/wwf_terr_ecos/wwf_terr_ecos.shp") |>
    dplyr::filter(BIOME %in% c(6, 11)) |>
    st_make_valid()
  # drop Southern Hemisphere polygons (Antarctic/Patagonian "tundra")
  eco <- eco[sapply(st_geometry(eco), \(g) st_bbox(g)["ymax"] > 30), ] |>
    st_transform("EPSG:6931")
  stopifnot(nrow(eco) > 0)
  eco_v   <- vect(eco)
  grid    <- rast(ext(eco_v), resolution = 50000, crs = "EPSG:6931")
  biome_r <- rasterize(eco_v, grid, field = "BIOME")
  writeRaster(biome_r, "data/biome_r.tif")
}

biome_r <- rast("data/biome_r.tif")
biome_freq <- terra::freq(biome_r)
n_cells_boreal_total <- biome_freq$count[biome_freq$value == 6]
n_cells_tundra_total <- biome_freq$count[biome_freq$value == 11]
n_cells_boreal_total / n_cells_tundra_total   # ~1.8

#### 4b. assign each occurrence to a cell + biome ##############################
pts <- occ_clean_all |>
  st_as_sf(coords = c("decimalLongitude", "decimalLatitude"), crs = 4326) |>
  st_transform("EPSG:6931") |>
  vect()

occ_cells_all <- occ_clean_all |>
  mutate(cell  = cells(biome_r, pts)[, "cell"],
         biome = terra::extract(biome_r, pts)[, 2]) |>
  filter(!is.na(biome)) |>
  mutate(biome = if_else(biome == 6, "boreal", "tundra"))

#### 5. index: occupied 50 km cells per species per biome ######################
idx_all <- occ_cells_all |>
  dplyr::distinct(speciesKey, species, cell, biome) |>
  dplyr::summarise(n = dplyr::n(), .by = c(speciesKey, species, biome)) |>
  tidyr::pivot_wider(names_from = biome, values_from = n, values_fill = 0) |>
  dplyr::mutate(B = boreal / (boreal + tundra),
                B_std = (boreal / n_cells_boreal_total) /
                  (boreal / n_cells_boreal_total + tundra / n_cells_tundra_total),
                speciesKey = as.character(speciesKey)) |>
  dplyr::right_join(matched_final |> dplyr::transmute(taxon = verbatim_name, speciesKey = occ_key),
                    by = "speciesKey")

nrow(idx_all)                 # 79 expected
sum(is.na(idx_all$B_std))     # 0 expected

# modelled species: subset of the full index, keyed by the field name (taxon)
modelable_species <- read_rds("data/modelable_species.rds")
idx_modelable <- idx_all |> dplyr::filter(taxon %in% modelable_species)
setdiff(modelable_species, idx_modelable$taxon)   # character(0) expected

saveRDS(idx_all,       "data/idx_all.rds")
saveRDS(idx_modelable, "data/idx_modelable.rds")
#### saving outputs ############################################################
saveRDS(matched_final, "data/gbif_backbone_match_all.rds")
saveRDS(keys_all,      "data/keys_all.rds")
saveRDS(occ_clean_all, "data/occ_clean_all.rds")
saveRDS(idx_all,       "data/idx_all.rds")
saveRDS(idx_modelable, "data/idx_modelable.rds")

#### comparison all species vs model species ###################################
idx_cmp <- idx_all |>
  dplyr::mutate(modelled = taxon %in% modelable_species)

idx_cmp |>
  dplyr::summarise(n = dplyr::n(), median = median(B_std),
                   min = min(B_std), max = max(B_std),
                   n_boreal = sum(B_std > 0.5), .by = modelled)

idx_cmp |>
  dplyr::arrange(dplyr::desc(B_std)) |>
  dplyr::select(taxon, B_std, modelled) |>
  head(15)
