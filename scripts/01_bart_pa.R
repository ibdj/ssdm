# 01_bart_pa

#### packages ##################################################################
# install once only - comment out after first run
# devtools::install_github('cjcarlson/embarcadero')

library(embarcadero)
library(pROC)
library(dbarts)
library(raster)
library(parallel)
library(doParallel)
library(foreach)
library(tidyverse)
library(terra)
library(sf)

#### TO DO #####################################################################


#### setup #####################################################################

set.seed(42)

pred_stack <- rast("data/pred_stack.tif")
names(pred_stack)

pred_names <- names(pred_stack)


#### prepare plot data and set up model ########################################

species_frequency <- read_rds("data/species_frequency.rds")

# Get modelable species
modelable_species <- read_rds("data/modelable_species.rds")

species_matrix_pa <- read_rds("data/species_matrix_pa.rds")
names(species_matrix_pa)
rs <- readRDS("data/rs.rds")
names(rs)

# Build predictor + PA matrix
pa_matrix <- species_matrix_pa |>
  as.data.frame() |>
  tibble::rownames_to_column("plot") |>
  dplyr::select(plot, dplyr::all_of(modelable_species)) |>
  dplyr::left_join(sf::st_drop_geometry(rs), by = "plot")

# Verify no NAs in predictors
pa_matrix |>
  dplyr::select(all_of(pred_names)) |>
  summarise(across(everything(), ~sum(is.na(.x)))) |>
  pivot_longer(everything(), names_to = "variable", values_to = "n_na") |>
  filter(n_na > 0)

# Predictor matrix for BART
x_train <- pa_matrix |>
  dplyr::select(all_of(pred_names)) |>
  as.data.frame()

# Prediction dataframe from raster stack — keep NAs, track complete cases
pred_df      <- as.data.frame(terra::values(pred_stack))
complete_idx <- complete.cases(pred_df)
pred_env     <- pred_df[complete_idx, ]   # complete cases only, for prediction

identical(pred_names, names(pred_stack))

#### BART model fitting ########################################################
# Sequential: models fitted in parallel workers lose their C++ tree state.
# These are THE models — rasters, credible intervals and response curves
# are all computed from them. Fits take seconds.

bart_models <- setNames(lapply(modelable_species, function(sp) {
  train_data <- cbind(x_train, y = pa_matrix[[sp]]) |> as.data.frame()
  model <- dbarts::bart2(y ~ ., data = train_data, keepTrees = TRUE,
                         seed = which(modelable_species == sp))
  invisible(model$fit$state)   # force C++ tree state into the R object
  model
}), modelable_species)

# save one file per species (a saved list of all models lost its tree state)
for (sp in modelable_species) {
  invisible(bart_models[[sp]]$fit$state)
  saveRDS(bart_models[[sp]], paste0("data/bart_pa_", gsub(" ", "_", sp), ".rds"))
}

# verify the saved files, not the objects in memory
# (a check in memory passes even when the saved file is broken)
check <- sapply(modelable_species, \(sp)
                length(readRDS(paste0("data/bart_pa_", gsub(" ", "_", sp), ".rds"))$fit$state))
stopifnot(all(check == 4))

# In a fresh session, load instead of refitting:
# bart_models <- setNames(lapply(modelable_species, \(sp)
#   readRDS(paste0("data/bart_pa_", gsub(" ", "_", sp), ".rds"))), modelable_species)
# stopifnot(all(sapply(bart_models, \(m) length(m$fit$state)) == 4))


#### spatial projection ########################################################
# Sequential, from the saved models. (bart_models cannot be exported to
# parallel workers — the tree state does not survive the transfer.)

species_rasts <- setNames(lapply(modelable_species, function(sp) {
  
  prob_vals <- colMeans(
    dbarts:::predict.bart(bart_models[[sp]], newdata = pred_env)
  )
  
  # Insert predictions into full vector with NAs for masked pixels
  prob_full <- rep(NA_real_, nrow(pred_df))
  prob_full[complete_idx] <- prob_vals
  
  sp_rast <- rast(pred_stack[[1]])
  values(sp_rast) <- prob_full
  
  writeRaster(sp_rast,
              paste0("data/sdm_", gsub(" ", "_", sp), ".tif"),
              overwrite = TRUE)
  sp_rast
}), modelable_species)

# Verify
plot(trim(species_rasts[["Betula nana"]]))

##### 5 fold validation ########################################################
# CV refits are throwaway (only AUC is kept), so parallel is fine here.

library(parallel)
library(doParallel)
library(foreach)

cl <- makeCluster(4)
registerDoParallel(cl)
clusterSetRNGStream(cl, 42)
clusterExport(cl, c("pa_matrix", "x_train", "modelable_species"))

cv_results <- foreach(sp = modelable_species,
                      .packages = c("dbarts", "pROC"),
                      .combine = rbind,
                      .errorhandling = "pass") %dopar% {
                        
                        y <- pa_matrix[[sp]]
                        
                        # Stratified folds
                        pres_idx <- which(y == 1)
                        abs_idx  <- which(y == 0)
                        folds <- numeric(length(y))
                        folds[pres_idx] <- sample(rep(1:5, length.out = length(pres_idx)))
                        folds[abs_idx]  <- sample(rep(1:5, length.out = length(abs_idx)))
                        
                        fold_auc <- sapply(1:5, function(k) {
                          train_idx <- which(folds != k)
                          test_idx  <- which(folds == k)
                          
                          train_data <- cbind(x_train[train_idx, ], y = y[train_idx]) |>
                            as.data.frame()
                          
                          cv_model <- dbarts::bart2(
                            y ~ .,
                            data = train_data,
                            keepTrees = TRUE,
                            seed = which(modelable_species == sp) * k
                          )
                          
                          pred <- colMeans(
                            dbarts:::predict.bart(cv_model,
                                                  newdata = as.data.frame(x_train[test_idx, ]))
                          )
                          
                          as.numeric(auc(roc(y[test_idx], pred, quiet = TRUE)))
                        })
                        
                        data.frame(species = sp, cv_auc = mean(fold_auc), sd_auc = sd(fold_auc))
                      }

stopCluster(cl)

cv_results <- cv_results |>
  arrange(desc(cv_auc)) |>
  mutate(assessment = case_when(
    cv_auc >= 0.90 ~ "Excellent",
    cv_auc >= 0.80 ~ "Good",
    cv_auc >= 0.70 ~ "Acceptable",
    cv_auc >= 0.60 ~ "Poor",
    TRUE           ~ "Fail"
  ))

cv_results |>
  tibble::as_tibble() |>
  print(n = Inf)


#### learning curves ###########################################################
sizes <- c(30, 50, 70, 90, 110, 130)

cl <- makeCluster(4)
registerDoParallel(cl)
clusterSetRNGStream(cl, 42)
clusterExport(cl, c("pa_matrix", "x_train", "modelable_species"))

learn_curves <- foreach(sp = modelable_species,
                        .packages = c("dbarts", "pROC"),
                        .combine = rbind,
                        .errorhandling = "remove") %dopar% {
                          
                          y <- pa_matrix[[sp]]
                          
                          do.call(rbind, lapply(sizes, function(n) {
                            aucs <- sapply(1:5, function(rep) {
                              idx_train <- sample(seq_along(y), n)
                              idx_test  <- setdiff(seq_along(y), idx_train)
                              if (length(unique(y[idx_train])) < 2 ||
                                  length(unique(y[idx_test]))  < 2) return(NA)
                              
                              m <- dbarts::bart2(y ~ .,
                                                 data = cbind(x_train[idx_train, ], y = y[idx_train]) |> as.data.frame(),
                                                 keepTrees = TRUE, seed = rep)
                              p <- colMeans(dbarts:::predict.bart(m,
                                                                  newdata = as.data.frame(x_train[idx_test, ])))
                              as.numeric(auc(roc(y[idx_test], p, quiet = TRUE)))
                            })
                            data.frame(species = sp, n_train = n, mean_auc = mean(aucs, na.rm = TRUE))
                          }))
                        }
stopCluster(cl)

ggplot(learn_curves, aes(n_train, mean_auc, colour = species)) +
  geom_line() +
  labs(x = "Training sample size", y = "Mean AUC", title = "Learning curves") +
  theme_minimal()

#### diagnostics ###############################################################

# Training AUC
auc_results <- map_dfr(modelable_species, function(sp) {
  predicted <- colMeans(
    dbarts:::predict.bart(bart_models[[sp]],
                          newdata = as.data.frame(x_train))
  )
  observed <- pa_matrix[[sp]]
  
  auc_val <- auc(roc(observed, predicted, quiet = TRUE))
  
  tibble(
    species = sp,
    n_plots = sum(observed),
    auc = round(as.numeric(auc_val), 3)
  )
}) |>
  arrange(desc(auc))

#### credible intervals of SSP changes #########################################
# deltas: CMIP6 JJA temperature change, created in 00_prep_deltas.R
deltas <- readRDS("data/deltas.rds")

# Table of mean change, 95% CI and P(increase) per species x scenario
cred_table <- map_dfr(modelable_species, function(sp) {
  model <- bart_models[[sp]]
  draws_cur <- dbarts:::predict.bart(model, newdata = pred_env)
  cur <- rowMeans(draws_cur)
  
  map_dfr(names(deltas), function(scen) {
    pred_ssp <- pred_env
    pred_ssp$summer_t_int <- pred_ssp$summer_t_int + deltas[[scen]]
    change <- rowMeans(dbarts:::predict.bart(model, newdata = pred_ssp)) - cur
    
    tibble(species = sp, scenario = scen,
           mean_change = mean(change),
           lower95 = quantile(change, 0.025),
           upper95 = quantile(change, 0.975),
           p_increase = mean(change > 0))
  })
})
print(cred_table, n = Inf)

saveRDS(cred_table, "data/cred_table.rds")

# Forest plot of changes
cred_table <- cred_table |>
  mutate(species = fct_reorder(species, mean_change, .fun = max, .desc = TRUE))

ggplot(cred_table, aes(x = species, y = mean_change,
                       colour = scenario, shape = scenario)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(ymin = lower95, ymax = upper95),
                  position = position_dodge(width = 0.7), size = 0.3) +
  labs(x = NULL, y = "Change in mean occurrence probability",
       colour = "Scenario", shape = "Scenario") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"))
#### variable importance plot ##################################################

varimp_long <- map_dfr(modelable_species, function(sp) {
  vc <- bart_models[[sp]]$varcount
  
  # Average across chains (dim 1) and iterations (dim 2)
  counts <- apply(vc, 3, mean)
  
  tibble(
    variable = pred_names,
    importance = counts / sum(counts),
    species = sp
  )
})

head(varimp_long)

ggplot(varimp_long, aes(x = variable, y = species, fill = importance)) +
  geom_tile() +
  scale_fill_viridis_c(name = "Importance") +
  labs(x = "Variable", y = "Species",
       title = "Variable importance across BART SDMs") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(face = "italic"))

#### Explained variance partitioned by predictor plot ##########################

# Calculate full model R2 per species
r2_results <- map_dfr(modelable_species, function(sp) {
  predicted <- colMeans(
    dbarts:::predict.bart(bart_models[[sp]],
                          newdata = as.data.frame(x_train))
  )
  observed <- pa_matrix[[sp]]
  
  ss_res <- sum((observed - predicted)^2)
  ss_tot <- sum((observed - mean(observed))^2)
  r2 <- 1 - (ss_res / ss_tot)
  
  tibble(species = sp, r2 = round(r2, 3))
}) |>
  arrange(desc(r2))

# R2 drop when each variable is excluded
varimp_r2 <- map_dfr(modelable_species, function(sp) {
  observed <- pa_matrix[[sp]]
  
  # Full model R2
  full_pred <- colMeans(dbarts:::predict.bart(bart_models[[sp]],
                                              newdata = as.data.frame(x_train)))
  ss_tot <- sum((observed - mean(observed))^2)
  r2_full <- 1 - sum((observed - full_pred)^2) / ss_tot
  
  # R2 drop per variable
  map_dfr(pred_names, function(var) {
    x_reduced <- x_train
    x_reduced[[var]] <- mean(x_train[[var]], na.rm = TRUE)
    
    red_pred <- colMeans(dbarts:::predict.bart(bart_models[[sp]],
                                               newdata = as.data.frame(x_reduced)))
    r2_reduced <- 1 - sum((observed - red_pred)^2) / ss_tot
    
    tibble(species = sp, variable = var,
           r2_drop = max(0, r2_full - r2_reduced))
  })
})

# Normalise r2_drop to sum to r2_full per species
varimp_r2_norm <- varimp_r2 |>
  left_join(r2_results, by = "species") |>
  group_by(species) |>
  mutate(r2_drop_norm = (r2_drop / sum(r2_drop)) * r2) |>
  ungroup()

# Recalculate unexplained
unexplained <- r2_results |>
  mutate(variable = "Unexplained",
         r2_drop_norm = 1 - r2)

# Combine
plot_data <- dplyr::bind_rows(varimp_r2_norm, unexplained) |>
  mutate(
    species  = factor(species, levels = rev(r2_results$species)),   # highest R² on top
    variable = factor(variable, levels = c("Unexplained", "snowfree", "elevation",
                                           "slope", "ndwi", "hli", "summer_t_int"))
  )

auc_lab <- cv_results |>
  dplyr::mutate(species = factor(species, levels = levels(plot_data$species)))

ggplot(plot_data, aes(x = r2_drop_norm, y = species, fill = variable)) +
  geom_bar(stat = "identity") +
  geom_text(data = auc_lab, aes(x = 1.02, y = species, label = sprintf("%.2f", cv_auc)),
            inherit.aes = FALSE, hjust = 0, size = 3.2) +
  annotate("text", x = 1.02, y = length(levels(plot_data$species)) + 0.8,
           label = "AUC", hjust = 0, size = 3.2, fontface = "bold") +
  scale_x_continuous(labels = scales::percent, expand = c(0, 0)) +
  scale_fill_manual(
    values = c(summer_t_int = "#d62728", hli = "#9467bd", ndwi = "#1f77b4",
               slope = "#ff7f0e", elevation = "#2ca02c", snowfree = "#e377c2",
               Unexplained = "#D9D9D9"),
    breaks = c("summer_t_int", "hli", "ndwi", "slope", "elevation", "snowfree", "Unexplained")
  ) +
  coord_cartesian(clip = "off") +
  labs(x = "Proportion of variance", y = NULL, fill = "Predictor") +
  theme_minimal() +
  theme(axis.text.y = element_text(face = "italic"),
        legend.position = "bottom",
        plot.margin = margin(15, 40, 5, 5))+
  guides(fill = guide_legend(nrow = 1))

r2_results |> dplyr::arrange(dplyr::desc(r2)) |> print(n = Inf)

varimp_r2_norm |>
  dplyr::mutate(share = r2_drop_norm / r2) |>
  dplyr::summarise(mean_share = mean(share), min_share = min(share), max_share = max(share),
                   .by = variable) |>
  dplyr::arrange(dplyr::desc(mean_share))

#### explained variance plot II ################################################
share_data <- varimp_r2_norm |>
  dplyr::mutate(share = r2_drop_norm / r2,
                species = factor(species, levels = rev(r2_results$species[order(-r2_results$r2)])),
                variable = factor(variable, levels = rev(c("summer_t_int", "hli", "ndwi",
                                                           "slope", "elevation", "snowfree"))))

r2_lab <- r2_results |>
  dplyr::mutate(species = factor(species, levels = levels(share_data$species)))

ggplot(share_data, aes(x = share, y = species, fill = variable)) +
  geom_col(width = 0.8) +
  geom_text(data = r2_lab, aes(x = 1.02, y = species, label = sprintf("%.2f", r2)),
            inherit.aes = FALSE, hjust = 0, size = 3.2) +
  annotate("text", x = 1.02, y = length(levels(share_data$species)) + 0.8,
           label = "R²", hjust = 0, size = 3.2, fontface = "bold") +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.08))) +
  scale_fill_manual(values = c(summer_t_int = "#d62728", hli = "#9467bd", ndwi = "#1f77b4",
                               slope = "#ff7f0e", elevation = "#2ca02c", snowfree = "#e377c2"),
                    breaks = c("summer_t_int", "hli", "ndwi", "slope", "elevation", "snowfree")) +
  coord_cartesian(clip = "off") +
  labs(x = "Share of explained variance", y = NULL, fill = "Predictor") +
  theme_minimal() +
  theme(axis.text.y = element_text(face = "italic"))

#### response curves ###########################################################
# Partial dependence on summer soil temperature, 95% credible band
# (rowMeans over plots = one curve per posterior draw).
# Grid extends 3.9 °C (SSP5-8.5 delta) beyond the warmest plot to show extrapolation.

t_min <- min(x_train$summer_t_int)
t_max <- max(x_train$summer_t_int)
t_seq <- seq(t_min, t_max + 3.9, length.out = 40)

pd_all <- map_dfr(modelable_species, function(sp) {
  map_dfr(t_seq, function(t) {
    x_pd <- x_train
    x_pd$summer_t_int <- t
    d <- rowMeans(dbarts:::predict.bart(bart_models[[sp]], newdata = x_pd))
    tibble(species = sp, summer_t_int = t,
           median = median(d),
           lower  = quantile(d, 0.025),
           upper  = quantile(d, 0.975))
  })
}, .progress = TRUE)

saveRDS(pd_all, "data/pd_summer_t.rds")

dplyr::count(pd_all, species) |> dplyr::distinct(n)   # 40 expected

ggplot(pd_all, aes(summer_t_int, median)) +
  annotate("rect", xmin = t_max, xmax = Inf, ymin = -Inf, ymax = Inf,
           fill = "grey90") +                                  # beyond warmest plot
  geom_vline(xintercept = t_max, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.3) +
  geom_line() +
  facet_wrap(~ species, ncol = 4) +
  labs(x = "Summer soil temperature (°C)", y = "Occurrence probability") +
  theme_minimal() +
  theme(strip.text = element_text(face = "italic"),
        panel.grid.minor = element_blank())


#### credible temperature response ############################################
# Posterior contrast: occurrence at warmest plot minus coldest plot temperature

pd_contrast <- map_dfr(modelable_species, function(sp) {
  x_lo <- x_train; x_lo$summer_t_int <- t_min
  x_hi <- x_train; x_hi$summer_t_int <- t_max
  d <- rowMeans(dbarts:::predict.bart(bart_models[[sp]], newdata = x_hi)) -
    rowMeans(dbarts:::predict.bart(bart_models[[sp]], newdata = x_lo))
  tibble(species = sp,
         median = median(d),
         lower  = quantile(d, 0.025),
         upper  = quantile(d, 0.975),
         p_incr = mean(d > 0))
}) |>
  mutate(credible = lower > 0 | upper < 0) |>
  arrange(median)

saveRDS(pd_contrast, "data/pd_contrast.rds")
print(pd_contrast, n = Inf)

#### credible hump response ####################################################
# Per draw: curve at the extreme of the median curve vs. both ends of the observed range

t_obs <- seq(t_min, t_max, length.out = 30)

pd_hump <- map_dfr(modelable_species, function(sp) {
  draws <- sapply(t_obs, function(t) {
    x_pd <- x_train; x_pd$summer_t_int <- t
    rowMeans(dbarts:::predict.bart(bart_models[[sp]], newdata = x_pd))
  })                                                  # draws x temperatures
  med   <- apply(draws, 2, median)
  k     <- which.max(abs(med - mean(med)))            # peak or trough
  sgn   <- sign(med[k] - mean(med))                   # +1 hump, -1 dip
  d_lo  <- sgn * (draws[, k] - draws[, 1])
  d_hi  <- sgn * (draws[, k] - draws[, length(t_obs)])
  both  <- pmin(d_lo, d_hi)                           # must exceed both ends
  tibble(species = sp, t_extreme = t_obs[k],
         shape   = ifelse(sgn > 0, "hump", "dip"),
         median  = median(both),
         lower   = quantile(both, 0.025),
         p_shape = mean(both > 0))
}) |>
  mutate(credible = lower > 0,
         interior = t_extreme > t_min & t_extreme < t_max) |>
  arrange(desc(p_shape))

saveRDS(pd_hump, "data/pd_hump.rds")
print(pd_hump, n = Inf)

#### upper bounds ##############################################################

bounds <- cred_table |>
  dplyr::filter(scenario == "ssp585") |>
  dplyr::transmute(species, proj_lower = lower95, proj_upper = upper95) |>
  dplyr::left_join(pd_contrast |>
                     dplyr::transmute(species, curve_lower = lower, curve_upper = upper),
                   by = "species") |>
  dplyr::mutate(dplyr::across(-species, \(x) round(x, 3)))

saveRDS(bounds, "data/upper_bounds.rds")
print(bounds, n = Inf)

bounds |> dplyr::summarise(dplyr::across(-species, list(min = min, median = median, max = max)))

##### Distribution of plots across environmental predictors ####################

# Pivot x_train to long format for faceted plotting
x_train_long <- x_train |>
  pivot_longer(everything(),
               names_to = "variable",
               values_to = "value")

# Histogram of plot distribution across each predictor
ggplot(x_train_long, aes(x = value)) +
  geom_histogram(bins = 20, fill = "#2E75B6", colour = "white") +
  facet_wrap(~ variable, scales = "free") +
  labs(x = "Value", y = "Number of plots",
       title = "Distribution of plots across environmental predictors") +
  theme_minimal()

