# 07_power_simulation
# Minimum detectable temperature effect with 130 plots:
# plant a known temperature effect, simulate presence-absence, refit, test.

#### 00 packages ##################################################################

library(tidyverse)
library(dbarts)
library(sf)
library(doParallel)
library(foreach)

#### 01 setup #####################################################################

set.seed(42)

pred_names        <- names(terra::rast("data/pred_stack.tif"))
modelable_species <- readRDS("data/modelable_species.rds")
species_matrix_pa <- readRDS("data/species_matrix_pa.rds")
rs                <- readRDS("data/rs.rds")

pa_matrix <- species_matrix_pa |>
  as.data.frame() |>
  tibble::rownames_to_column("plot") |>
  dplyr::select(plot, dplyr::all_of(modelable_species)) |>
  dplyr::left_join(sf::st_drop_geometry(rs), by = "plot")

x_train <- pa_matrix |> dplyr::select(dplyr::all_of(pred_names)) |> as.data.frame()

#### 02 choose three species: lowest, median and highest prevalence ###############

prev <- tibble(species = modelable_species,
               prevalence = colMeans(pa_matrix[modelable_species])) |>
  arrange(prevalence)

sim_species <- prev$species[c(1, ceiling(nrow(prev) / 2), nrow(prev))]
prev |> dplyr::filter(species %in% sim_species)

#### 03 baseline probabilities with temperature removed ###########################
# Fitted occurrence per plot with summer_t_int held at its mean:
# realistic probabilities from terrain alone, no temperature effect.

x_mean_t <- x_train
x_mean_t$summer_t_int <- mean(x_train$summer_t_int)

p0 <- map(setNames(sim_species, sim_species), function(sp) {
  m <- readRDS(paste0("data/bart_pa_", gsub(" ", "_", sp), ".rds"))
  stopifnot(length(m$fit$state) == 4)
  colMeans(dbarts:::predict.bart(m, newdata = x_mean_t))
})

map_dfr(p0, \(p) tibble(min = min(p), mean = mean(p), max = max(p)), .id = "species")

#### 04 plant a temperature effect: calibrate beta per target contrast ############

t_min <- min(x_train$summer_t_int)
t_max <- max(x_train$summer_t_int)
z     <- (x_train$summer_t_int - t_min) / (t_max - t_min) - 0.5   # -0.5 to 0.5

targets <- c(0.1, 0.2, 0.3, 0.4)

true_contrast <- function(beta, p) {
  mean(pnorm(qnorm(p) + beta * 0.5)) - mean(pnorm(qnorm(p) - beta * 0.5))
}

betas <- expand_grid(species = sim_species, target = targets) |>
  mutate(beta = map2_dbl(species, target, \(sp, tg)
                         uniroot(\(b) true_contrast(b, p0[[sp]]) - tg, c(0, 20))$root))

betas |> pivot_wider(names_from = target, values_from = beta)

#### 05 simulate, refit, test #####################################################

n_rep <- 20

tasks <- betas |>
  dplyr::bind_rows(tibble(species = sim_species, target = 0, beta = 0)) |>
  tidyr::expand_grid(rep = seq_len(n_rep))

x_lo <- x_train; x_lo$summer_t_int <- t_min
x_hi <- x_train; x_hi$summer_t_int <- t_max

cl <- makeCluster(4)
registerDoParallel(cl)
clusterSetRNGStream(cl, 42)

sim_res <- foreach(i = seq_len(nrow(tasks)), .packages = "dbarts",
                   .combine = rbind) %dopar% {
                     sp   <- tasks$species[i]
                     beta <- tasks$beta[i]
                     p    <- pnorm(qnorm(p0[[sp]]) + beta * z)
                     y    <- rbinom(length(p), 1, p)
                     if (sum(y) < 2) return(data.frame(tasks[i, ], lower = NA, upper = NA))
                     
                     m <- dbarts::bart2(y ~ ., data = cbind(x_train, y = y), keepTrees = TRUE,
                                        seed = i, verbose = FALSE)
                     d <- rowMeans(dbarts:::predict.bart(m, newdata = x_hi)) -
                       rowMeans(dbarts:::predict.bart(m, newdata = x_lo))
                     data.frame(tasks[i, ], lower = quantile(d, 0.025), upper = quantile(d, 0.975))
                   }
stopCluster(cl)

saveRDS(sim_res, "data/power_sim.rds")

power <- sim_res |>
  dplyr::summarise(power = mean(lower > 0, na.rm = TRUE),
                   false_neg = mean(upper < 0, na.rm = TRUE),
                   n_na = sum(is.na(lower)),
                   .by = c(species, target))

power |> dplyr::select(species, target, power) |>
  pivot_wider(names_from = target, values_from = power)


sim_res |>
  dplyr::mutate(mid = (lower + upper) / 2, width = upper - lower) |>
  dplyr::summarise(n_na = sum(is.na(lower)),
                   est = median(mid, na.rm = TRUE),
                   width = median(width, na.rm = TRUE),
                   .by = c(species, target)) |>
  tibble::as_tibble() |>
  print(n = Inf)

#### 06 simulate, refit, test: reduced predictors ################################
# Temperature not duplicated by HLI, NDWI and slope

n_rep   <- 20
red_var <- c("elevation", "snowfree", "summer_t_int")

tasks <- betas |>
  dplyr::bind_rows(tibble(species = sim_species, target = 0, beta = 0)) |>
  tidyr::expand_grid(rep = seq_len(n_rep))

x_red <- x_train[, red_var]
x_lo  <- x_red; x_lo$summer_t_int <- t_min
x_hi  <- x_red; x_hi$summer_t_int <- t_max

cl <- makeCluster(4)
registerDoParallel(cl)
clusterSetRNGStream(cl, 42)

sim_red <- foreach(i = seq_len(nrow(tasks)), .packages = "dbarts",
                   .combine = rbind) %dopar% {
                     sp <- tasks$species[i]
                     p  <- pnorm(qnorm(p0[[sp]]) + tasks$beta[i] * z)
                     y  <- rbinom(length(p), 1, p)
                     if (sum(y) < 2) return(data.frame(tasks[i, ], lower = NA, upper = NA))
                     
                     m <- dbarts::bart2(y ~ ., data = cbind(x_red, y = y), keepTrees = TRUE,
                                        seed = i, verbose = FALSE)
                     d <- rowMeans(dbarts:::predict.bart(m, newdata = x_hi)) -
                       rowMeans(dbarts:::predict.bart(m, newdata = x_lo))
                     data.frame(tasks[i, ], lower = quantile(d, 0.025), upper = quantile(d, 0.975))
                   }
stopCluster(cl)

saveRDS(sim_red, "data/power_sim_reduced.rds")

sim_red |>
  dplyr::mutate(mid = (lower + upper) / 2, width = upper - lower) |>
  dplyr::summarise(power = mean(lower > 0, na.rm = TRUE),
                   est   = median(mid, na.rm = TRUE),
                   width = median(width, na.rm = TRUE),
                   .by = c(species, target)) |>
  tibble::as_tibble() |>
  print(n = Inf)

#### 07 power simulation: design x method #####################################
# Same planted truth (p0, betas, z) for all four runs.

red_var <- c("elevation", "snowfree", "summer_t_int")

run_power <- function(vars, method, n_rep = 20) {
  
  tasks <- betas |>
    dplyr::bind_rows(tibble(species = sim_species, target = 0, beta = 0)) |>
    tidyr::expand_grid(rep = seq_len(n_rep))
  
  x_v  <- x_train[, vars, drop = FALSE]
  x_lo <- x_v; x_lo$summer_t_int <- t_min
  x_hi <- x_v; x_hi$summer_t_int <- t_max
  
  cl <- makeCluster(4)
  registerDoParallel(cl)
  clusterSetRNGStream(cl, 42)
  
  res <- foreach(i = seq_len(nrow(tasks)), .packages = c("dbarts", "MASS"),
                 .export = c("p0", "z"), .combine = rbind) %dopar% {
                   sp <- tasks$species[i]
                   p  <- pnorm(qnorm(p0[[sp]]) + tasks$beta[i] * z)
                   y  <- rbinom(length(p), 1, p)
                   na_row <- data.frame(tasks[i, ], lower = NA, upper = NA)
                   if (sum(y) < 2) return(na_row)
                   
                   if (method == "bart") {
                     m <- dbarts::bart2(y ~ ., data = cbind(x_v, y = y), keepTrees = TRUE,
                                        seed = i, verbose = FALSE)
                     d <- rowMeans(dbarts:::predict.bart(m, newdata = x_hi)) -
                       rowMeans(dbarts:::predict.bart(m, newdata = x_lo))
                   } else {
                     m <- glm(y ~ ., data = cbind(x_v, y = y), family = binomial(link = "probit"))
                     if (anyNA(coef(m))) return(na_row)          # temperature not identifiable
                     B <- MASS::mvrnorm(2000, coef(m), vcov(m))
                     d <- rowMeans(pnorm(B %*% t(model.matrix(~ ., x_hi)))) -
                       rowMeans(pnorm(B %*% t(model.matrix(~ ., x_lo))))
                   }
                   data.frame(tasks[i, ], lower = quantile(d, 0.025), upper = quantile(d, 0.975))
                 }
  stopCluster(cl)
  
  res$method <- method
  res$design <- ifelse(length(vars) == length(pred_names), "full", "reduced")
  res
}

power_all <- dplyr::bind_rows(
  run_power(pred_names, "bart"),
  run_power(red_var,    "bart"),
  run_power(pred_names, "glm"),
  run_power(red_var,    "glm")
)
saveRDS(power_all, "data/power_sim_all.rds")

power_all |>
  dplyr::summarise(power = mean(lower > 0, na.rm = TRUE),
                   n_na  = sum(is.na(lower)),
                   .by = c(method, design, species, target)) |>
  tidyr::pivot_wider(names_from = target, values_from = power,
                     names_prefix = "t") |>
  tibble::as_tibble() |>
  print(n = Inf)

#### 08 real data: reduced probit GLM, contrast test ###########################

x_red <- x_train[, red_var]
x_lo  <- x_red; x_lo$summer_t_int <- t_min
x_hi  <- x_red; x_hi$summer_t_int <- t_max

glm_contrast <- map_dfr(modelable_species, function(sp) {
  m <- glm(y ~ ., data = cbind(x_red, y = pa_matrix[[sp]]),
           family = binomial(link = "probit"))
  B <- MASS::mvrnorm(2000, coef(m), vcov(m))
  d <- rowMeans(pnorm(B %*% t(model.matrix(~ ., x_hi)))) -
    rowMeans(pnorm(B %*% t(model.matrix(~ ., x_lo))))
  tibble(species = sp,
         median = median(d),
         lower  = quantile(d, 0.025),
         upper  = quantile(d, 0.975),
         p_incr = mean(d > 0))
}) |>
  mutate(credible = lower > 0 | upper < 0) |>
  arrange(median)

saveRDS(glm_contrast, "data/glm_contrast_reduced.rds")
print(glm_contrast, n = Inf)

#### 09 attribution check: reduced GLM + NDWI ##################################

att_var <- c("elevation", "snowfree", "ndwi", "summer_t_int")
x_att <- x_train[, att_var]
x_lo  <- x_att; x_lo$summer_t_int <- t_min
x_hi  <- x_att; x_hi$summer_t_int <- t_max

glm_contrast_ndwi <- map_dfr(modelable_species, function(sp) {
  m <- glm(y ~ ., data = cbind(x_att, y = pa_matrix[[sp]]),
           family = binomial(link = "probit"))
  B <- MASS::mvrnorm(2000, coef(m), vcov(m))
  d <- rowMeans(pnorm(B %*% t(model.matrix(~ ., x_hi)))) -
    rowMeans(pnorm(B %*% t(model.matrix(~ ., x_lo))))
  tibble(species = sp, median = median(d),
         lower = quantile(d, 0.025), upper = quantile(d, 0.975))
}) |>
  mutate(credible = lower > 0 | upper < 0)

saveRDS(glm_contrast_ndwi, "data/glm_contrast_ndwi.rds")

glm_contrast |>
  dplyr::select(species, median_red = median, cred_red = credible) |>
  dplyr::left_join(glm_contrast_ndwi |>
                     dplyr::select(species, median_ndwi = median, cred_ndwi = credible),
                   by = "species") |>
  print(n = Inf)
