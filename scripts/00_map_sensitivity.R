# fig1_map
# version 2026-12-25
# Fig. 1: study area with plots and TMS loggers on orthophoto; inset of Greenland

#### packages ##################################################################

library(tidyverse)
library(sf)
library(terra)
library(tidyterra)
library(ggspatial)

#### data ######################################################################

crs_utm <- "EPSG:32622"

aoi    <- vect("data/aoi_masked.gpkg") |> project(crs_utm)
plots  <- readRDS("data/plots_sf.rds")   |> st_transform(crs_utm)
tms    <- readRDS("data/tms_all_sf.rds") |> st_transform(crs_utm)

ortho  <- rast("data/orthophoto.tif") |>          # <- your file
  project(crs_utm) |>
  crop(ext(aoi) + 200)                             # 200 m margin around the AOI

ortho  <- aggregate(ortho, fact = max(1, round(2 / res(ortho)[1])))  # ~2 m for plotting
nlyr(ortho); res(ortho)                            # expect 3 (RGB) or 4 bands

#### main panel ################################################################

pts <- bind_rows(
  plots |> transmute(type = "Vegetation plot"),
  tms   |> transmute(type = "Temperature logger"))

p_main <- ggplot() +
  geom_spatraster_rgb(data = ortho, r = 1, g = 2, b = 3) +
  geom_sf(data = pts, aes(shape = type, fill = type), size = 1.8, colour = "black", stroke = 0.3) +
  scale_shape_manual(values = c("Vegetation plot" = 21, "Temperature logger" = 24), name = NULL) +
  scale_fill_manual(values = c("Vegetation plot" = "#FFD23F", "Temperature logger" = "#E4572E"), name = NULL) +
  annotation_scale(location = "bl", width_hint = 0.25, unit_category = "metric") +
  annotation_north_arrow(location = "tr", height = unit(0.8, "cm"), width = unit(0.6, "cm"),
                         style = north_arrow_minimal()) +
  coord_sf(crs = crs_utm, datum = "EPSG:4326", expand = FALSE) +   # lat/long labels
  theme_minimal(base_size = 8) +
  theme(legend.position = "bottom", axis.title = element_blank())

p_main