# 03_projections
# version 2026-12-14

#### packages ##################################################################

library(tidyverse)
library(terra)
library(dbarts)
library(raster)


#### setup #####################################################################
deltas <- readRDS("data/deltas.rds")

set.seed(42)

pred_stack <- rast("data/pred_stack.tif")
pred_names <- names(pred_stack)

modelable_species <- readRDS("data/species_frequency.rds") |>
  dplyr::filter(n_plots >= 10) |>
  dplyr::pull(taxon)

for (sc in names(deltas)) {
  
  stack_sc <- pred_stack
  stack_sc[["summer_t_int"]] <- stack_sc[["summer_t_int"]] + deltas[[sc]]
  
  stack_sc_r <- raster::stack(stack_sc)
  pred_df    <- as.data.frame(stack_sc_r, na.rm = FALSE)
  idx        <- complete.cases(pred_df)
  
  for (sp in modelable_species) {
    model <- readRDS(paste0("data/bart_pa_", gsub(" ", "_", sp), ".rds"))
    stopifnot(length(model$fit$state) == 4)
    p     <- colMeans(dbarts:::predict.bart(model, newdata = pred_df[idx, ]))
    
    full  <- rep(NA_real_, nrow(pred_df)); full[idx] <- p
    r     <- raster::raster(stack_sc_r[[1]]); raster::values(r) <- full
    raster::writeRaster(r,
                        paste0("data/sdm_", gsub(" ", "_", sp), "_", sc, ".tif"), overwrite = TRUE)
  }
  cat(sc, "done\n")
}

#### change maps and richness stacks ###########################################
scenarios <- names(deltas)

  # stacked richness (sum of PA probabilities) per time slice
richness <- list()

richness$present <- rast(lapply(modelable_species, \(sp)
                                rast(paste0("data/sdm_", gsub(" ", "_", sp), ".tif")))) |> sum()

for (sc in scenarios) {
  richness[[sc]] <- rast(lapply(modelable_species, \(sp)
                                rast(paste0("data/sdm_", gsub(" ", "_", sp), "_", sc, ".tif")))) |> sum()
  writeRaster(richness[[sc]] - richness$present,
              paste0("data/richness_change_", sc, ".tif"), overwrite = TRUE)
}
writeRaster(richness$present, "data/richness_present.tif", overwrite = TRUE)

# Plot change for first scenario
plot(trim(rast(paste0("data/richness_present.tif"))))
plot(trim(rast(paste0("data/richness_change_", scenarios[1], ".tif"))))
plot(trim(rast(paste0("data/richness_change_", scenarios[2], ".tif"))))
plot(trim(rast(paste0("data/richness_change_", scenarios[3], ".tif"))))


# per-species change, headline scenario example
plot(trim(rast(paste0("data/sdm_Betula_nana_ssp585.tif")) -
            rast("data/sdm_Betula_nana.tif")))

plot(trim(rast(paste0("data/sdm_Betula_nana_ssp126.tif")) -
            rast("data/sdm_Betula_nana.tif")))

sapply(names(deltas), \(sc)
       global(richness[[sc]] - richness$present, "mean", na.rm = TRUE)[1, 1])


#### pr species change #########

sp_change <- map_dfr(modelable_species, function(sp) {
  pres <- rast(paste0("data/sdm_", gsub(" ", "_", sp), ".tif"))
  map_dfr(names(deltas), function(sc) {
    fut <- rast(paste0("data/sdm_", gsub(" ", "_", sp), "_", sc, ".tif"))
    tibble(species = sp, scenario = sc,
           mean_change = global(fut - pres, "mean", na.rm = TRUE)[1, 1])
  })
})

sp_change |>
  pivot_wider(names_from = scenario, values_from = mean_change) |>
  arrange(desc(ssp585)) |>
  print(n = 17)

#### soil-air temperature relationship (for scaling the deltas) ###############

tms_long_filt <- readRDS("data/tms_long_filt.rds")
air_t         <- readRDS("data/air_t.rds")

tms_long_filt |>
  dplyr::filter(sensor_name == "TMS_T1",
                lubridate::month(datetime) %in% 6:8) |>
  dplyr::distinct(year = lubridate::year(datetime), serial_number) |>
  dplyr::count(year)

soil_summer <- tms_long_filt |>
  dplyr::filter(sensor_name == "TMS_T1", lubridate::month(datetime) %in% 6:8) |>
  dplyr::mutate(date = as.Date(datetime), year = lubridate::year(datetime)) |>
  dplyr::summarise(soil_t = mean(value, na.rm = TRUE), n_days = dplyr::n_distinct(date),
                   .by = c(serial_number, year)) |>
  dplyr::filter(n_days >= 85)          # of 92 summer days

air_summer <- air_t |>
  dplyr::filter(lubridate::month(date) %in% 6:8) |>
  dplyr::mutate(year = lubridate::year(date)) |>
  dplyr::summarise(air_t = mean(air_t), n_days_air = dplyr::n(), .by = year)

soil_air <- dplyr::inner_join(soil_summer, air_summer, by = "year")

air_summer
dplyr::count(soil_air, year)

# model 
m_sa <- lme4::lmer(soil_t ~ air_t + (1 | serial_number), data = soil_air)

summary(m_sa)$coefficients
confint(m_sa, parm = "air_t", method = "profile")

# how many loggers carry the slope (>= 2 complete summers)
soil_air |> dplyr::count(serial_number) |> dplyr::count(n_years = n)

##### richness #################################################################
  
#### Mean richness change per scenario #####
  richness_summary <- map_dfr(scenarios, function(sc) {
    change <- rast(paste0("data/richness_change_", sc, ".tif"))
    tibble(
      scenario = sc,
      mean_change = mean(values(change), na.rm = TRUE),
      sd_change   = sd(values(change), na.rm = TRUE),
      pct_increase = mean(values(change) > 0, na.rm = TRUE) * 100,
      pct_decrease = mean(values(change) < 0, na.rm = TRUE) * 100
    )
  })
  
  print(richness_summary)

  richness_summary |>
    pivot_longer(cols = c(pct_increase, pct_decrease),
                 names_to = "direction",
                 values_to = "pct") |>
    mutate(direction = factor(direction, 
                              levels = c("pct_increase", "pct_decrease"),
                              labels = c("Increase", "Decrease"))) |>
    ggplot(aes(x = scenario, y = pct, fill = direction)) +
    geom_bar(stat = "identity") +
    geom_text(aes(x = scenario, label = round(mean_change, 3)), 
              data = richness_summary,
              y = 50, colour = "white", fontface = "bold",
              inherit.aes = FALSE)+
    scale_fill_manual(values = c("Increase" = "#2E75B6", "Decrease" = "#C00000")) +
    labs(x = "Scenario", y = "% of pixels", fill = NULL,
         title = "Richness change direction per scenario",
         subtitle = "Numbers show mean richness change") +
    theme_minimal()
    