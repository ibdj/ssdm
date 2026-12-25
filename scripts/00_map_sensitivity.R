# fig1_map
# version 2026-12-25
# Fig. 1: study area with plots and TMS loggers on orthophoto; inset of Greenland

#### packages ##################################################################

library(tidyverse)
library(sf)
library(terra)
library(tidyterra)
library(ggspatial)
library(rnaturalearth)     # needs rnaturalearthdata for scale = "medium"
library(patchwork)

#### data ######################################################################

crs_utm <- "EPSG:32622"

aoi   <- vect("data/aoi_masked.gpkg") |> project(crs_utm)
plots <- readRDS("data/plots_sf.rds")   |> st_transform(crs_utm)
tms   <- readRDS("data/tms_all_sf.rds") |> st_transform(crs_utm)

pts <- rbind(
  st_sf(type = "Vegetation plot",    geometry = st_geometry(plots)),
  st_sf(type = "Temperature logger", geometry = st_geometry(tms))
)
pts$type <- factor(pts$type, levels = c("Temperature logger", "Vegetation plot"))  # plots drawn on top
pts <- pts[order(pts$type), ]

#### map extent ################################################################

# 150 m around all points, plus 500 m extra in the south for scale bar and inset
bb <- st_bbox(st_buffer(st_as_sfc(st_bbox(pts)), 150))
bb["ymin"] <- bb["ymin"] - 500

#### orthophoto ################################################################

ortho_path <- "~/Library/CloudStorage/OneDrive-Aarhusuniversitet/MappingPlants/gis/Kobbefjord_2015_Ortophoto_RGB_10cm.tif"

ortho <- rast(ortho_path)
ortho <- ortho |>
  crop(project(ext(bb["xmin"], bb["xmax"], bb["ymin"], bb["ymax"]),
               from = crs_utm, to = crs(ortho))) |>   # crop in its own CRS
  aggregate(fact = 20)                                 # 10 cm -> 2 m for plotting
if (crs(ortho, describe = TRUE)$code != "32622") ortho <- project(ortho, crs_utm)

ortho <- mask(ortho, sum(ortho) < 15, maskvalues = TRUE)   # black no-data -> transparent
nlyr(ortho); res(ortho)                                     # expect 3 bands, 2 m

#### graticule labels (inside the frame, two decimals) #########################

bb_ll  <- st_bbox(st_transform(st_as_sfc(bb), 4326))
lon_br <- seq(ceiling(bb_ll["xmin"] * 50) / 50, floor(bb_ll["xmax"] * 50) / 50, by = 0.02)
lat_br <- seq(ceiling(bb_ll["ymin"] * 100) / 100, floor(bb_ll["ymax"] * 100) / 100, by = 0.01)

grat <- st_graticule(st_as_sfc(bb), crs = st_crs(crs_utm), datum = st_crs(4326),
                     lon = lon_br, lat = lat_br) |> st_drop_geometry()

lab_lon <- grat |> dplyr::filter(type == "E") |>
  dplyr::transmute(x = x_start, y = bb[["ymin"]], label = sprintf("%.2f°W", abs(degree)))
lab_lat <- grat |> dplyr::filter(type == "N") |>
  dplyr::transmute(x = bb[["xmin"]], y = y_start, label = sprintf("%.2f°N", degree))

#### main panel ################################################################

p_main <- ggplot() +
  geom_spatraster_rgb(data = ortho, r = 1, g = 2, b = 3) +
  geom_sf(data = pts, aes(shape = type, fill = type),
          size = ifelse(pts$type == "Temperature logger", 2.7, 1.9),
          colour = "black", stroke = 0.3) +
  geom_label(data = lab_lon, aes(x, y, label = label), vjust = -0.3, size = 2.3,
             label.size = 0, fill = alpha("white", 0.7), label.padding = unit(0.08, "lines")) +
  geom_label(data = lab_lat, aes(x, y, label = label), angle = 90, vjust = 1.3, size = 2.3,
             label.size = 0, fill = alpha("white", 0.7), label.padding = unit(0.08, "lines")) +
  scale_x_continuous(breaks = lon_br) +
  scale_y_continuous(breaks = lat_br) +
  scale_shape_manual(values = c("Vegetation plot" = 21, "Temperature logger" = 24),
                     breaks = c("Vegetation plot", "Temperature logger"), name = NULL) +
  scale_fill_manual(values = c("Vegetation plot" = "#FF00A4", "Temperature logger" = "#FFFFFF"),
                    breaks = c("Vegetation plot", "Temperature logger"), name = NULL) +
  annotation_scale(location = "bl", width_hint = 0.25, unit_category = "metric",
                   pad_x = unit(0.8, "cm"), pad_y = unit(0.6, "cm")) +
  annotation_north_arrow(location = "tr", height = unit(0.8, "cm"), width = unit(0.6, "cm"),
                         style = north_arrow_minimal()) +
  coord_sf(crs = crs_utm, datum = "EPSG:4326", expand = FALSE,
           xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")]) +
  theme_minimal(base_size = 8) +
  theme(panel.background = element_rect(fill = "white", colour = "black"),
        panel.grid = element_line(colour = "grey80", linewidth = 0.2),
        axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.01, 0.99),
        legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", colour = NA))

p_main

#### inset: Greenland ##########################################################

gl <- ne_countries(scale = "medium", type = "map_units", geounit = "Greenland",
                   returnclass = "sf") |> st_transform(3413)   # polar stereographic north
site <- st_sfc(st_point(c(-51.38, 64.134)), crs = 4326) |> st_transform(3413)

p_inset <- ggplot() +
  geom_sf(data = gl, fill = "grey85", colour = "grey40", linewidth = 0.2) +
  geom_sf(data = site, shape = 22, size = 2.5, fill = "#FF00A4", colour = "black") +
  theme_void() +
  theme(panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.3))

#### combine and export ########################################################

fig1 <- p_main + inset_element(p_inset, left = 0.80, bottom = 0.03, right = 0.99, top = 0.40)

w <- 168                                                     # mm, GEB full page width
h <- w * (bb[["ymax"]] - bb[["ymin"]]) / (bb[["xmax"]] - bb[["xmin"]]) + 10   # + legend margin
dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig1_map.pdf", fig1, width = w, height = h, units = "mm")
ggsave("figures/fig1_map.png", fig1, width = w, height = h, units = "mm", dpi = 300)