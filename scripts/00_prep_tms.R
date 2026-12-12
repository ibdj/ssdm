#00_prep_tms
# Run in a fresh R session: source("00_prep_tms.R", echo = TRUE)
# Outputs (all saved at the end): tms.rds, tms_all_sf.rds, tms_long_filt.rds,
# tms_metrics.rds, air_t.rds

#### packages ##################################################################

library(tidyverse)
library(sf)
library(myClim)

#### importing tms index (meta)data ############################################

path <- "~/Library/CloudStorage/OneDrive-Aarhusuniversitet/MappingPlants/02 Modelling future changes/data/tms_data"

path2 <- "~/Library/CloudStorage/OneDrive-GrønlandsNaturinstitut/General - BioBasis/04_GEM_Rådata/TMS4_Logger_Data"

tms_index_mp <- read_delim("~/Library/CloudStorage/OneDrive-Aarhusuniversitet/MappingPlants/02 Modelling future changes/data/tms_index.csv", delim = ";", escape_double = FALSE, trim_ws = TRUE) |>
  rename(serial = tms_serial)

tms_index_biobasis <- read_csv("~/Library/CloudStorage/OneDrive-GrønlandsNaturinstitut/General - BioBasis/04_GEM_Rådata/TMS4_Logger_Data/tms_metadata2025.csv") |>
  rename(plot = plot_name, serial = serialnumber, tms_placed = date_installed) |>
  dplyr::select(-masl) |>
  dplyr::filter(!grepl("^\\d+[st]$", plot)) # remove the manipulation plots

tms_index_all <- bind_rows(tms_index_mp, tms_index_biobasis) |>
  dplyr::select(plot, serial, tms_placed, lon, lat, wkt_geom) |>
  rename(serial_number = serial)

#### importing actual tms data with myClim #####################################

files <- c(
  list.files(path,  pattern = "^data_.*\\.csv$", recursive = TRUE, full.names = TRUE),
  list.files(path2, pattern = "^data_.*\\.csv$", recursive = TRUE, full.names = TRUE)
)

length(files)   # sanity check on total count

# cleaned copies go to a temporary folder; it is emptied when R restarts,
# so the cleaned files are rebuilt on every run
clean_dir <- file.path(tempdir(), "tms_clean")

dir.create(clean_dir, showWarnings = FALSE)

files_clean <- imap_chr(files, \(f, i) {
  serial <- str_extract(basename(f), "\\d{8}")
  out <- file.path(clean_dir, paste0("data_", serial, "_", i, ".csv"))
  lines <- readLines(f)
  lines <- lines[str_detect(lines, "^\\d+;\\d{4}[.-]\\d{2}[.-]\\d{2} \\d{2}:00")]
  lines |>
    str_replace("^(\\d+;[^;]+);-?\\d+;", "\\1;4;") |>
    str_replace("([^;])$", "\\1;") |>
    writeLines(out)
  out
})

tms <- mc_read_files(files_clean, dataformat_name = "TOMST")

tms <- mc_filter(tms, localities = tms_index_all$serial_number)

mc_info(tms) |>
  dplyr::summarise(latest = max(end_date), .by = serial_number)

tms <- mc_join(tms)                    # merges the _1/_2 series per serial
tms <- mc_prep_clean(tms)              # checks step regularity, flags gaps

# crop each logger from the day after placement (drops readings taken before
# the logger was in the ground)
deploy_crop <- tms_index_all |>
  dplyr::select(serial_number, tms_placed) |>
  dplyr::distinct() |>
  dplyr::mutate(serial_number = as.character(serial_number))

for (i in seq_len(nrow(deploy_crop))) {
  tms <- mc_prep_crop(
    tms,
    start      = as.POSIXct(deploy_crop$tms_placed[i], tz = "UTC") + lubridate::days(1),
    localities = deploy_crop$serial_number[i]
  )
}

tms <- mc_calc_vwc(tms, soiltype = "universal", output_sensor = "VWC_universal")
tms <- mc_calc_snow(tms, sensor = "TMS_T2")

unique(mc_info(tms)$sensor_name)   # expect TMS_T1-3, TMS_moist, VWC_universal, snow

#### changing into a df (from the myClim list) #################################
# per-logger deployment lookup, keyed to match myClim's serial_number
deploy <- tms_index_all |>
  mutate(serial_number = as.character(serial_number)) |>
  dplyr::select(serial_number, tms_placed, plot, wkt_geom)

deploy |> dplyr::count(serial_number) |> dplyr::filter(n > 1)   # expect 0 rows

tms_long <- mc_reshape_long(tms)

tms_long_filt <- tms_long |>
  mutate(serial_number = as.character(serial_number)) |>
  filter(lubridate::minute(datetime) == 0) |>   # hourly first — cuts ~75% immediately
  left_join(deploy, by = "serial_number") |>
  filter(datetime >= as.POSIXct(tms_placed, tz = "UTC") + lubridate::days(1))

str(tms_long_filt)
summary(tms_long_filt)

# check: no logger should have readings from its placement day (expect all FALSE)
tms_long_filt |>
  dplyr::summarise(first_reading = min(datetime), tms_placed = dplyr::first(tms_placed),
                   .by = serial_number) |>
  dplyr::mutate(same_day = as.Date(first_reading) == as.Date(tms_placed)) |>
  dplyr::count(same_day)

#### metrics calculation #######################################################
# TMS_T1 = soil temperature at -8 cm (Wild et al., 2019)

doy_clim_tms_t1 <- tms_long_filt |>
  filter(sensor_name == "TMS_T1") |>
  mutate(doy = lubridate::yday(datetime)) |>
  group_by(serial_number, doy, plot) |>
  summarise(doy_mean = mean(value, na.rm = TRUE), .groups = "drop")

n_distinct(doy_clim_tms_t1$serial_number)   # expect 57
range(doy_clim_tms_t1$doy)                  # expect 1, 366
summary(doy_clim_tms_t1$doy_mean)           # plausible soil temps, no wild outliers

tms_metrics <- doy_clim_tms_t1 |>
  group_by(serial_number, plot) |>
  summarise(
    mat         = mean(doy_mean),
    summer_t    = mean(doy_mean[doy >= 152 & doy <= 243]),  # Jun–Aug
    winter_t    = mean(doy_mean[doy <= 59 | doy >= 335]),   # Dec–Feb
    days_above0 = sum(doy_mean > 0),
    gdd         = sum(pmax(doy_mean, 0)),
    fdd         = sum(pmin(doy_mean, 0)),
    .groups = "drop"
  )

# snow cover per logger #
record_len <- mc_info(tms) |>
  dplyr::filter(sensor_name == "TMS_T2") |>
  dplyr::summarise(
    years = as.numeric(difftime(max(end_date), min(start_date), units = "days")) / 365.25,
    .by = serial_number
  )

snow_summary <- mc_calc_snow_agg(tms, snow_sensor = "snow") |>
  rename(serial_number = locality_id)

common1 <- intersect(names(snow_summary), names(record_len))
common1

common2 <- intersect(names(snow_summary), names(tms_index_all))
common2

snow_per_year <- snow_summary |>
  dplyr::left_join(record_len, by = common1) |>
  dplyr::mutate(snow_days_yr = snow_days / years) |>
  dplyr::left_join(
    tms_index_all |> dplyr::mutate(serial_number = as.character(serial_number)) |> dplyr::select(serial_number, plot),
    by = common2
  )

snow_summary

common3 <- intersect(names(tms_metrics), names(tms_index_all))
common3
tms_metrics <- tms_metrics |>
  dplyr::left_join(
    tms_index_all |> dplyr::mutate(serial_number = as.character(serial_number)) |> dplyr::select(serial_number, plot),
    by = common3
  )

common4 <- intersect(names(tms_metrics), names(snow_per_year))
common4
tms_metrics <- dplyr::left_join(tms_metrics, snow_per_year, by = common4) |>
  dplyr::select(serial_number, plot, mat, summer_t, winter_t, days_above0, gdd, fdd, snow_days_yr)

#### fixing geometry ###########################################################

tms_all_sf <- tms_index_all |>
  st_as_sf(wkt = "wkt_geom", crs = 32622)

# check of the coordinates
st_bbox(tms_all_sf)
sum(!st_is_valid(tms_all_sf))   # expect 0
nrow(tms_all_sf)

#### within-landscape variation ################################################

summary(tms_metrics$summer_t)
sd(tms_metrics$summer_t, na.rm = TRUE)
range(tms_metrics$summer_t, na.rm = TRUE)

#### air temperature (GEM ClimateBasis, 2 m) ###################################

air_dir  <- "data/air temperature 2 m - 30 min sample_10.17897_PGN3-7597"
air_path <- file.path(air_dir, "air temperature 2 m - 30 min sample_10.17897_PGN3-7597_data.txt")

file.exists(air_path)   # expect TRUE

air_raw <- readr::read_tsv(air_path, na = c("-9999", ""), show_col_types = FALSE)

summary(air_raw$air_temperature_2m)
table(air_raw$`Quality Flag`)
range(air_raw$Date)

# good-quality values only; GEM time is UTC-3 ("Etc/GMT+3"), converted to UTC
# to match the loggers; daily means from days with >= 40 of 48 half-hours
air_t <- air_raw |>
  dplyr::filter(`Quality Flag` == "good") |>
  dplyr::mutate(datetime = lubridate::force_tz(as.POSIXct(paste(Date, Time)), "Etc/GMT+3") |>
                  lubridate::with_tz("UTC"),
                date = as.Date(datetime)) |>
  dplyr::summarise(air_t = mean(air_temperature_2m), n = dplyr::n(), .by = date) |>
  dplyr::filter(n >= 40)

range(air_t$date)
nrow(air_t)

#### saving outputs ############################################################

saveRDS(tms,           "data/tms.rds")
saveRDS(tms_all_sf,    "data/tms_all_sf.rds")      # 57 loggers, spatial index
saveRDS(tms_long_filt, "data/tms_long_filt.rds")
saveRDS(tms_metrics,   "data/tms_metrics.rds")
saveRDS(air_t,         "data/air_t.rds")