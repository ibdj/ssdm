# 02_soil_air
# version 2025-12-25
# Summer soil (-8 cm, TMS-4) vs air temperature (GEM, 2 m) between years:
# justifies applying CMIP6 air-temperature deltas 1:1 to soil temperature (Fig. S1.3)

#### packages ##################################################################

library(tidyverse)
library(lme4)

#### temperatures ##############################################################

tms_long_filt <- readRDS("data/tms_long_filt.rds")
air_t         <- readRDS("data/air_t.rds")

soil_summer <- tms_long_filt |>
  dplyr::filter(sensor_name == "TMS_T1", lubridate::month(datetime) %in% 6:8) |>
  dplyr::mutate(date = as.Date(datetime), year = lubridate::year(datetime)) |>
  dplyr::summarise(soil_t = mean(value, na.rm = TRUE), n_days = dplyr::n_distinct(date),
                   .by = c(serial_number, year)) |>
  dplyr::filter(n_days >= 85)                      # of 92 summer days

air_summer <- air_t |>
  dplyr::filter(lubridate::month(date) %in% 6:8) |>
  dplyr::mutate(year = lubridate::year(date)) |>
  dplyr::summarise(air_t = mean(air_t), .by = year)

soil_air <- dplyr::inner_join(soil_summer, air_summer, by = "year") |>
  dplyr::add_count(serial_number, name = "n_years") |>
  dplyr::filter(n_years >= 2)                      # loggers that carry the slope

m_sa <- lmer(soil_t ~ air_t + (1 | serial_number), data = soil_air)
summary(m_sa)$coefficients
confint(m_sa, parm = "air_t", method = "profile")
dplyr::n_distinct(soil_air$serial_number); range(soil_air$year)

#### Fig. S1.3 #################################################################

soil_air$fit <- predict(m_sa)                      # logger-specific lines
fe <- fixef(m_sa)

soil_air <- soil_air |>
  dplyr::mutate(soil_dev = soil_t - mean(soil_t), air_dev = air_t - mean(air_t),
                .by = serial_number)

p_sa <- ggplot(soil_air, aes(air_dev, soil_dev)) +
  #geom_line(aes(group = serial_number), colour = "grey75", linewidth = 0.3) +
  geom_point(size = 1.2, alpha = 0.7) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey40") +
  geom_abline(intercept = 0, slope = fixef(m_sa)[2], linewidth = 0.9) +
  labs(x = "Summer air temperature, deviation from logger mean (°C)",
       y = "Summer soil temperature, deviation from logger mean (°C)") +
  theme_minimal(base_size = 10)

p_sa
ggsave("figures/figS1_3_soil_air.png", p_sa, width = 110, height = 90, units = "mm", dpi = 300)

soil_air |> dplyr::filter(soil_t > 14)

soil_air |> dplyr::filter(abs(soil_dev) > 3)
summary(m_sa)$coefficients
confint(m_sa, parm = "air_t", method = "profile")
dplyr::n_distinct(soil_air$serial_number); range(soil_air$year)

#### wwithout outlier logger ###################################################
soil_air |> dplyr::filter(serial_number == 94246514)

m_sa_ex <- lmer(soil_t ~ air_t + (1 | serial_number),
                data = dplyr::filter(soil_air, serial_number != 94246514))
summary(m_sa)$coefficients["air_t", ]
summary(m_sa_ex)$coefficients["air_t", ]
confint(m_sa_ex, parm = "air_t", method = "profile")
