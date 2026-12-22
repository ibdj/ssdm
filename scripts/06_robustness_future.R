# 06_robustness_future
# Robustness of projected sensitivity: main vs reduced models (without hli,
# ndwi, slope), each with the CMIP6 deltas x1 and x1.56 (upper 95% CI of the
# soil-air slope). AOI-level summaries from posterior draws on 10,000 pixels.

#### packages ##################################################################
library(tidyverse)
library(terra)
library(dbarts)
library(sf)

#### setup #####################################################################
set.seed(42)

pred_stack        <- rast("data/pred_stack.tif")
pred_names        <- names(pred_stack)
modelable_species <- read_rds("data/modelable_species.rds")
species_matrix_pa <- read_rds("data/species_matrix_pa.rds")
rs                <- readRDS("data/rs.rds")
deltas            <- readRDS("data/deltas.rds")
idx               <- readRDS("data/idx_modelable.rds")

pa_matrix <- species_matrix_pa |>
  as.data.frame() |>
  tibble::rownames_to_column("plot") |>
  dplyr::select(plot, dplyr::all_of(modelable_species)) |>
  dplyr::left_join(sf::st_drop_geometry(rs), by = "plot")

x_train <- pa_matrix |>
  dplyr::select(all_of(pred_names)) |>
  as.data.frame()

b <- idx$B_std[match(modelable_species, idx$taxon)]
stopifnot(!anyNA(b))

#### main models (fitted in 01_bart_pa.R) ######################################
bart_models <- setNames(lapply(modelable_species, \(sp)
                               readRDS(paste0("data/bart_pa_", gsub(" ", "_", sp), ".rds"))), modelable_species)

# stop if any model lost its tree state (would predict 0.5 everywhere)
stopifnot(all(sapply(bart_models, \(m) length(m$fit$state)) == 4))

#### reduced models: temperature carries the terrain signal ####################
red_names   <- setdiff(pred_names, c("hli", "ndwi", "slope"))
x_train_red <- x_train[, red_names]
red_names   # expect elevation, snowfree, summer_t_int

bart_models_red <- setNames(lapply(modelable_species, function(sp) {
  train_data <- cbind(x_train_red, y = pa_matrix[[sp]]) |> as.data.frame()
  model <- dbarts::bart2(y ~ ., data = train_data, keepTrees = TRUE,
                         seed = which(modelable_species == sp))
  invisible(model$fit$state)
  model
}), modelable_species)

stopifnot(all(sapply(bart_models_red, \(m) length(m$fit$state)) == 4))

saveRDS(bart_models_red, "data/bart_models_red.rds")

#### robustness runs on a 10,000-pixel sample ##################################
set.seed(42)
pix <- terra::spatSample(pred_stack, size = 10000, method = "random",
                         na.rm = TRUE, as.df = TRUE)

# per scenario and posterior draw: mean probability per species, stacked
# richness and community borealness (probability-weighted mean B-std)
run_sens <- function(models, vars, scale) {
  purrr::map_dfr(c("current", names(deltas)), \(s) {
    nd <- pix[, vars, drop = FALSE]
    if (s != "current") nd$summer_t_int <- nd$summer_t_int + deltas[[s]] * scale
    sum_p <- 0; sum_pb <- 0; out <- list()
    for (i in seq_along(modelable_species)) {
      p <- dbarts:::predict.bart(models[[modelable_species[i]]], newdata = nd)  # draws x pixels
      sum_p  <- sum_p  + p
      sum_pb <- sum_pb + p * b[i]
      out[[i]] <- tibble::tibble(taxon = modelable_species[i], draw = seq_len(nrow(p)),
                                 value = rowMeans(p))
    }
    dplyr::bind_rows(
      out,
      tibble::tibble(taxon = ".richness",   draw = seq_len(nrow(sum_p)), value = rowMeans(sum_p)),
      tibble::tibble(taxon = ".borealness", draw = seq_len(nrow(sum_p)), value = rowMeans(sum_pb / sum_p))
    ) |> dplyr::mutate(scenario = s)
  })
}

# slow: about 20-40 min
sens <- dplyr::bind_rows(
  main_x1    = run_sens(bart_models,     pred_names, 1),
  main_x1.56 = run_sens(bart_models,     pred_names, 1.56),
  red_x1     = run_sens(bart_models_red, red_names,  1),
  red_x1.56  = run_sens(bart_models_red, red_names,  1.56),
  .id = "run"
)

dplyr::count(sens, run, scenario) |> dplyr::distinct(n)   # expect 38000 (19 x 2000 draws)

#### comparison ################################################################

sens_change <- sens |>
  tidyr::pivot_wider(names_from = scenario, values_from = value) |>
  tidyr::pivot_longer(dplyr::starts_with("ssp"), names_to = "scenario", values_to = "future") |>
  dplyr::mutate(change = future - current) |>
  dplyr::summarise(mean   = mean(change),
                   lower  = quantile(change, 0.025),
                   upper  = quantile(change, 0.975),
                   p_incr = mean(change > 0),
                   .by = c(run, taxon, scenario))

sens_change |>
  dplyr::filter(taxon %in% c(".richness", ".borealness"), scenario == "ssp585") |>
  dplyr::arrange(taxon, run) |>
  print(n = Inf)

#### extrapolation share #######################################################
t_max <- max(x_train$summer_t_int)

extrap <- tidyr::expand_grid(scenario = names(deltas), scale = c(1, 1.56)) |>
  dplyr::mutate(pct_beyond_max = purrr::map2_dbl(scenario, scale, \(s, k)
                                                 100 * mean(pix$summer_t_int + deltas[[s]] * k > t_max)))

c(t_max = t_max, current_pct = 100 * mean(pix$summer_t_int > t_max))
extrap

#### change within the training range only #####################################
within <- purrr::map_dfr(names(deltas), \(s) {
  keep   <- pix$summer_t_int + deltas[[s]] <= t_max
  nd_cur <- pix[keep, pred_names, drop = FALSE]
  nd_fut <- nd_cur
  nd_fut$summer_t_int <- nd_fut$summer_t_int + deltas[[s]]
  
  sum_c <- 0; sum_f <- 0; sum_cb <- 0; sum_fb <- 0
  for (i in seq_along(modelable_species)) {
    m  <- bart_models[[modelable_species[i]]]
    pc <- dbarts:::predict.bart(m, newdata = nd_cur)
    pf <- dbarts:::predict.bart(m, newdata = nd_fut)
    sum_c <- sum_c + pc;  sum_cb <- sum_cb + pc * b[i]
    sum_f <- sum_f + pf;  sum_fb <- sum_fb + pf * b[i]
  }
  rich <- rowMeans(sum_f) - rowMeans(sum_c)
  bor  <- rowMeans(sum_fb / sum_f) - rowMeans(sum_cb / sum_c)
  
  tibble::tibble(scenario = s, n_pixels = sum(keep),
                 metric = c("richness", "borealness"),
                 mean   = c(mean(rich), mean(bor)),
                 lower  = c(quantile(rich, 0.025), quantile(bor, 0.025)),
                 upper  = c(quantile(rich, 0.975), quantile(bor, 0.975)),
                 p_incr = c(mean(rich > 0), mean(bor > 0)))
})

within

#### distrubution of temp pixels ###############################################
logger_t <- readRDS("data/tms_metrics.rds")$summer_t

tibble::tibble(
  source = c("loggers (measured)", "plots (interpolated)", "pixels (interpolated)"),
  min    = c(min(logger_t, na.rm = TRUE), min(x_train$summer_t_int), min(pix$summer_t_int)),
  median = c(median(logger_t, na.rm = TRUE), median(x_train$summer_t_int), median(pix$summer_t_int)),
  max    = c(max(logger_t, na.rm = TRUE), max(x_train$summer_t_int), max(pix$summer_t_int))
) |> dplyr::mutate(range = max - min)

quantile(t_max - pix$summer_t_int, c(0.1, 0.5, 0.9))   # headroom per pixel (°C)

#### figure: pixel temperatures vs observed range ##############################
t_mean <- t_dist |>
  dplyr::summarise(mean_t = mean(t), .by = scenario)

ggplot(t_dist, aes(t)) +
  annotate("rect", xmin = t_min, xmax = t_max, ymin = -Inf, ymax = Inf,
           fill = "steelblue", alpha = 0.12) +
  geom_histogram(binwidth = 0.25, fill = "grey40") +
  geom_vline(data = t_mean, aes(xintercept = mean_t), linetype = "dashed") +
  geom_vline(xintercept = c(l_min, l_max), linetype = "dotted", colour = "grey20") +
  geom_text(data = pct_lab, aes(x = Inf, y = Inf, label = paste0(pct, "% warmer than warmest plot")),
            hjust = 1.05, vjust = 1.5, size = 3.2) +
  facet_wrap(~scenario, ncol = 1, strip.position = "left") +
  labs(x = "Summer soil temperature (°C)", y = "Number of pixels",
       caption = paste0("Shaded: temperature range of vegetation plots (", round(t_min, 1), "–", round(t_max, 1),
                        " °C). Dashed: mean pixel temperature. Dotted: range measured by loggers (",
                        round(l_min, 1), "–", round(l_max, 1), " °C).")) +
  theme_minimal() +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0),
        plot.caption = element_text(hjust = 0))

#### saving outputs ############################################################

saveRDS(sens,        "data/robustness_draws.rds")
saveRDS(sens_change, "data/robustness_summary.rds")