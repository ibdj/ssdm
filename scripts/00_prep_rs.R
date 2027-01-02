# 00_prep_rs
# version 2026-12-25
# Run in a fresh R session from the project folder: source("scripts/00_prep_rs.R", echo = TRUE)
# Outputs (saved at the end): rs.rds, pred_stack.tif
# Needs: data/plots_sf.rds, data/tms_all_sf.rds, data/tms_metrics.rds (from 00_prep_tms.R)

#### packages ##################################################################

library(tidyverse)
library(vegan)
library(janitor)
library(terra)
library(sf)
library(car)
library(caret)

#### functions #################################################################

process_rast <- function(r, ref = ref_rast) {
  aoi_src <- project(aoi_masked, crs(r))   # AOI in the raster's own CRS
  r |>
    crop(aoi_src) |>                        # shrink BEFORE projecting
    project("EPSG:32622") |>
    mask(aoi_masked) |>
    resample(ref)
}

#### plots and aoi #############################################################

plots_sf <- readRDS("data/plots_sf.rds")

aoi_plots <- plots_sf |>
  st_bbox() |>
  st_as_sfc() |>
  st_buffer(50) |>
  vect()  # convert to terra format for cropping

aoi_raw <- buffer(aoi_plots, width = 500)

plot(aoi_plots)

gpkg <- "data/aoi_masked.gpkg"

# see what layers the gpkg contains
vector_layers(gpkg)
aoi_masked <- vect(gpkg)

# removing corner part
parts <- disagg(aoi_masked)
aoi_masked <- parts[which.max(expanse(parts)), ]

crs(aoi_masked, describe = TRUE)$code

# 10 m buffer around the aoi (units = metres, UTM)
aoi_masked <- buffer(aoi_masked, width = 10)

plot(aoi_masked)
plot(aoi_raw)

#### raster import #############################################################

rast_dem        <- rast("data/elevation_arcticdem-30_32622.tif") |> crop(aoi_masked)
rast_ndvi       <- rast("data/ndvi_export_2025.tif") |> crop(aoi_masked)
rast_ndwi       <- rast("data/ndwi.tif")
rast_snowfree   <- rast("data/snow_free_days.tif")

rast_slope      <- terrain(rast_dem, v = "slope", unit = "degrees") |> crop(aoi_masked)

#### raster standardising ######################################################

# Define reference raster - everything gets matched to this
ref_rast <- rast("data/ndvi_export_2025.tif") |>
  mask(aoi_masked) |>
  project("EPSG:32622")

plot(trim(ref_rast))
plot(aoi_masked, add = TRUE)

rast_dem_proc        <- rast_dem |> process_rast()
rast_ndvi_proc       <- rast_ndvi |> process_rast()
rast_ndwi_proc       <- rast_ndwi |> process_rast()
rast_snowfree_proc   <- rast_snowfree |> process_rast()
rast_slope_proc      <- rast_slope |> process_rast()

plot(trim(rast_snowfree_proc))

#### raster solar radiation / heat load index ##################################

# hli needs to be calculated on the uncropped dem because there will be na cells in hli otherwise
hli <- spatialEco::hli(rast_dem)   # accepts a terra SpatRaster in recent versions
names(hli) <- "hli"
plot(hli)
plot(aoi_masked, add = TRUE)

rast_hli_proc <- hli |> process_rast()

# check: all layers in EPSG:32622
sapply(list(rast_dem_proc, rast_ndvi_proc, rast_ndwi_proc,
            rast_snowfree_proc, rast_slope_proc, rast_hli_proc),
       function(r) crs(r, describe = TRUE)$code)

#### raster summer temp (interpolation) ########################################

# --- Temperature interpolation: predictor selection ---
# Goal: pick a small, physically sensible set of spatial predictors to
# interpolate mean summer (June-August) soil temperature (-8 cm) across the AOI.

# --- import the tms data and metrics ---
tms_all_sf <- readRDS("data/tms_all_sf.rds") |>
  mutate(serial_number = as.character(serial_number))
tms_metrics <- readRDS("data/tms_metrics.rds")

common <- intersect(names(tms_all_sf), names(tms_metrics))
print(common)   # expect serial_number (+ plot), no value columns
tms_sf <- dplyr::left_join(tms_all_sf, tms_metrics, by = common)

# prediction stack (without temperature)
pred_stack <- c(rast_dem_proc, rast_slope_proc, rast_ndwi_proc,
                rast_snowfree_proc, rast_hli_proc)
names(pred_stack) <- c("elevation", "slope", "ndwi", "snowfree", "hli")

tms_sf <- tms_sf |>
  dplyr::bind_cols(terra::extract(pred_stack, terra::vect(tms_sf), ID = FALSE))

summary(tms_sf)   # check: no NAs in the five new columns

# checking for multicollinearity
cand <- c("elevation", "hli", "ndwi", "snowfree", "slope")

# Correlation matrix among candidates: flags redundant predictors.
# Informs interpretation, not inclusion by itself.
round(cor(sf::st_drop_geometry(tms_sf)[, cand]), 2)

# VIF on the full candidate model: quantifies multicollinearity.
# Rule of thumb: >5 worth a look, >10 severe.
full <- lm(summer_t ~ elevation + hli + ndwi + snowfree + slope, data = tms_sf)
vif(full)

# --- Best-subset selection by cross-validated prediction error ---
# Fit every non-empty subset of candidates; rank by LOOCV-RMSE.
# Out-of-sample error (not in-sample R2) is the selection criterion.

ctrl <- trainControl(method = "LOOCV", allowParallel = FALSE)

preds <- c("elevation", "hli", "ndwi", "snowfree", "slope")

# all non-empty subsets of the candidate predictors
combos <- unlist(
  lapply(seq_along(preds), \(k) combn(preds, k, simplify = FALSE)),
  recursive = FALSE
)

# LOOCV-RMSE for each candidate model
results <- sapply(combos, function(vars) {
  f <- reformulate(vars, response = "summer_t")
  train(f, data = tms_sf, method = "lm", trControl = ctrl)$results$RMSE
})

out <- data.frame(
  vars = sapply(combos, paste, collapse = " + "),
  n    = sapply(combos, length),
  RMSE = results
)

out[order(out$RMSE), ] |> head(10)   # 10 best models by CV-RMSE

# --- Fit the selected temperature model ---
# hli + ndwi + slope: lowest LOOCV-RMSE, all physically motivated (n = 57 loggers).
temp_lm <- lm(summer_t ~ hli + ndwi + slope, data = tms_sf)
summary(temp_lm)   # in-sample R2: "Multiple R-squared"
par(mfrow = c(2, 2)); plot(temp_lm); par(mfrow = c(1, 1))

# cross-validated performance of the selected model (numbers for the methods)
train(summer_t ~ hli + ndwi + slope, data = tms_sf,
      method = "lm", trControl = ctrl)$results[, c("RMSE", "Rsquared")]

# interpolation with the model
rast_temp <- terra::predict(pred_stack, temp_lm)
names(rast_temp) <- "summer_t_int"
plot(trim(rast_temp))

summary(values(rast_temp), na.rm = TRUE)
plot(trim(rast_temp > max(tms_sf$summer_t, na.rm = TRUE)))   # where the warmest logger is exceeded

# Winter temperature, soil moisture and growing season length were also tested
# for interpolation but could not be spatialised (LOOCV R2 < 0.12); not used.

#### saving outputs ############################################################

pred_stack <- c(pred_stack, rast_temp)
names(pred_stack)   # expect elevation, slope, ndwi, snowfree, hli, summer_t_int

rs <- plots_sf |>
  dplyr::bind_cols(terra::extract(pred_stack, terra::vect(plots_sf), ID = FALSE))

summary(rs)          # 130 rows, no NAs in the six predictors

saveRDS(rs, "data/rs.rds")
writeRaster(pred_stack, "data/pred_stack.tif", overwrite = TRUE)

#### comparing summer soil interpolation with and without ndwi #################

foreach::registerDoSEQ()
ctrl <- trainControl(method = "LOOCV", allowParallel = FALSE)
d    <- sf::st_drop_geometry(tms_sf)

rbind(
  hli_ndwi_slope = train(summer_t ~ hli + ndwi + slope, data = d, method = "lm", trControl = ctrl)$results[, c("RMSE", "Rsquared")],
  hli_slope      = train(summer_t ~ hli + slope,        data = d, method = "lm", trControl = ctrl)$results[, c("RMSE", "Rsquared")]
)

terra::res(terra::rast("data/elevation_arcticdem-30_32622.tif"))

##### LOOCV RMSE and R2 for each candidate model ###############################
results <- t(sapply(combos, function(vars) {
  f <- reformulate(vars, response = "summer_t")
  unlist(train(f, data = tms_sf, method = "lm", trControl = ctrl)$results[, c("RMSE", "Rsquared")])
}))

interp_selection <- data.frame(
  vars = sapply(combos, paste, collapse = " + "),
  n    = sapply(combos, length),
  RMSE = results[, "RMSE"],
  R2   = results[, "Rsquared"]
) |> dplyr::arrange(RMSE)

head(interp_selection, 10)
saveRDS(interp_selection, "data/interp_selection.rds")   # Table S1.2

#### logger check: measured vs interpolated (LOOCV) ############################

ctrl_pred <- trainControl(method = "LOOCV", savePredictions = "final", allowParallel = FALSE)
cv_fit    <- train(summer_t ~ hli + ndwi + slope, data = sf::st_drop_geometry(tms_sf),
                   method = "lm", trControl = ctrl_pred)
lc <- cv_fit$pred                                   # obs = measured, pred = LOOCV predicted

range(lc$obs); range(lc$pred)                       # measured vs predicted range
sd(lc$obs);    sd(lc$pred)
coef(lm(pred ~ obs, data = lc))                     # slope < 1 = compression towards the mean

#### plotting the temperature relations ship #####

fit   <- lm(pred ~ obs, data = lc)
b0    <- coef(fit)[1]; b1 <- coef(fit)[2]
cross <- b0 / (1 - b1)                      # where fitted line meets 1:1
r2_cv <- cor(lc$obs, lc$pred)^2             # compare with b1

lims <- range(c(lc$obs, lc$pred))

ggplot(lc, aes(obs, pred)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, colour = "darkorange") +
  geom_vline(xintercept = cross, linetype = "dotted", colour = "grey40") +
  annotate("text", x = cross, y = lims[1], hjust = -0.05, vjust = 0, size = 3,
           label = sprintf("lines cross at %.1f °C", cross)) +
  coord_equal(xlim = lims, ylim = lims) +
  labs(x = "Measured summer temperature (°C)",
       y = "LOOCV predicted summer temperature (°C)",
       subtitle = sprintf("slope = %.2f, intercept = %.2f, LOOCV R² = %.2f",
                          b1, b0, r2_cv)) +
  theme_minimal()
