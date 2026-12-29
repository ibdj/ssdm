# 01_glm_pa
# version 2026-12-25 10:27
# Probit GLM per species: elevation, snowfree, ndwi, summer_t_int
# (HLI and slope excluded: summer_t_int is interpolated from hli + ndwi + slope)

#### packages ##################################################################

library(tidyverse)
library(sf)
library(pROC)
library(dbarts)

#### setup #####################################################################

set.seed(42)

modelable_species <- readRDS("data/modelable_species.rds")
species_matrix_pa <- readRDS("data/species_matrix_pa.rds")
rs                <- readRDS("data/rs.rds")

glm_vars <- c("elevation", "snowfree", "ndwi", "summer_t_int")

pa_matrix <- species_matrix_pa |>
  as.data.frame() |>
  tibble::rownames_to_column("plot") |>
  dplyr::select(plot, dplyr::all_of(modelable_species)) |>
  dplyr::left_join(sf::st_drop_geometry(rs), by = "plot")

x_train <- pa_matrix |> dplyr::select(dplyr::all_of(glm_vars)) |> as.data.frame()

#### fit: linear vs quadratic temperature, chosen by AIC #######################

f_lin  <- y ~ elevation + snowfree + ndwi + summer_t_int
f_quad <- y ~ elevation + snowfree + ndwi + summer_t_int + I(summer_t_int^2)

glm_fits <- map(setNames(modelable_species, modelable_species), function(sp) {
  d    <- cbind(x_train, y = pa_matrix[[sp]])
  lin  <- glm(f_lin,  data = d, family = binomial(link = "probit"))
  quad <- glm(f_quad, data = d, family = binomial(link = "probit"))
  list(lin = lin, quad = quad)
})

glm_form <- imap_dfr(glm_fits, \(f, sp) tibble(
  species  = sp,
  aic_lin  = AIC(f$lin),
  aic_quad = AIC(f$quad),
  form     = ifelse(AIC(f$lin) - AIC(f$quad) > 2, "quadratic", "linear")))

glm_models <- map(setNames(modelable_species, modelable_species), \(sp)
                  glm_fits[[sp]][[ifelse(glm_form$form[glm_form$species == sp] == "quadratic", "quad", "lin")]])

saveRDS(glm_models, "data/glm_models.rds")
print(glm_form, n = Inf)

#### projections: present + SSPs, temperature clamped to plot range ############

library(terra)

pred_stack <- rast("data/pred_stack.tif")[[glm_vars]]
deltas     <- readRDS("data/deltas.rds")
t_min      <- min(x_train$summer_t_int)
t_max      <- max(x_train$summer_t_int)
scenarios  <- c(present = 0, deltas)

for (sc in names(scenarios)) {
  s <- pred_stack
  s[["summer_t_int"]] <- clamp(s[["summer_t_int"]] + scenarios[[sc]],
                               lower = t_min, upper = t_max, values = TRUE)
  for (sp in modelable_species) {
    r <- predict(s, glm_models[[sp]], type = "response", na.rm = TRUE)
    writeRaster(r, paste0("data/glm_sdm_", gsub(" ", "_", sp), "_", sc, ".tif"),
                overwrite = TRUE)
  }
  cat(sc, "done\n")
}

#### stacked richness ##########################################################

glm_richness <- map(setNames(names(scenarios), names(scenarios)), \(sc)
                    rast(paste0("data/glm_sdm_", gsub(" ", "_", modelable_species), "_", sc, ".tif")) |> sum())

map_dfr(names(deltas), \(sc) tibble(
  scenario    = sc,
  mean_change = global(glm_richness[[sc]] - glm_richness$present, "mean", na.rm = TRUE)[1, 1],
  pct_up      = global((glm_richness[[sc]] - glm_richness$present) > 0, "mean", na.rm = TRUE)[1, 1] * 100))

#### community borealness ######################################################
# sum(p * B_std) / sum(p) per pixel

idx_modelable <- readRDS("data/idx_modelable.rds")
B <- idx_modelable$B_std[match(modelable_species, idx_modelable$taxon)]
stopifnot(!anyNA(B))

glm_boreal <- map(setNames(names(scenarios), names(scenarios)), function(sc) {
  s <- rast(paste0("data/glm_sdm_", gsub(" ", "_", modelable_species), "_", sc, ".tif"))
  sum(s * B) / sum(s)
})

map_dfr(names(deltas), \(sc) tibble(
  scenario    = sc,
  mean_change = global(glm_boreal[[sc]] - glm_boreal$present, "mean", na.rm = TRUE)[1, 1],
  pct_up      = global((glm_boreal[[sc]] - glm_boreal$present) > 0, "mean", na.rm = TRUE)[1, 1] * 100))

#### speicies changes ##########################################################

glm_sp_change <- map_dfr(modelable_species, \(sp) tibble(
  species = sp,
  B_std   = B[match(sp, modelable_species)],
  change  = global(rast(paste0("data/glm_sdm_", gsub(" ", "_", sp), "_ssp585.tif")) -
                     rast(paste0("data/glm_sdm_", gsub(" ", "_", sp), "_present.tif")),
                   "mean", na.rm = TRUE)[1, 1])) |>
  arrange(desc(change))

print(glm_sp_change, n = Inf)
cor(glm_sp_change$B_std, glm_sp_change$change, method = "spearman")

#### credible intervals: richness, borealness, species change ##################
# 10,000 pixels; 2,000 coefficient draws per species (multivariate normal)

set.seed(42)
pix    <- as.data.frame(pred_stack, na.rm = TRUE)
pix    <- pix[sample(nrow(pix), 10000), ]
n_draw <- 2000

coef_draws <- map(glm_models, \(m) MASS::mvrnorm(n_draw, coef(m), vcov(m)))

p_draws <- function(sp, sc) {                       # pixels x draws
  d <- pix
  d$summer_t_int <- pmin(pmax(d$summer_t_int + scenarios[[sc]], t_min), t_max)
  X <- model.matrix(delete.response(terms(glm_models[[sp]])), d)
  pnorm(X %*% t(coef_draws[[sp]]))
}

agg <- map(setNames(names(scenarios), names(scenarios)), function(sc) {
  num <- den <- matrix(0, nrow(pix), n_draw)
  sp_mean <- list()
  for (sp in modelable_species) {
    P   <- p_draws(sp, sc)
    num <- num + P * B[match(sp, modelable_species)]
    den <- den + P
    sp_mean[[sp]] <- colMeans(P)
  }
  list(rich = colMeans(den), bor = colMeans(num / den), sp = sp_mean)
}, .progress = TRUE)

summ <- \(x) tibble(median = median(x), lower = quantile(x, 0.025),
                    upper = quantile(x, 0.975), p_incr = mean(x > 0))

glm_ci_community <- map_dfr(names(deltas), \(sc) dplyr::bind_rows(
  summ(agg[[sc]]$rich - agg$present$rich) |> mutate(metric = "richness"),
  summ(agg[[sc]]$bor  - agg$present$bor)  |> mutate(metric = "borealness")) |>
    mutate(scenario = sc), .id = NULL)

glm_ci_species <- map_dfr(names(deltas), \(sc) map_dfr(modelable_species, \(sp)
                                                       summ(agg[[sc]]$sp[[sp]] - agg$present$sp[[sp]]) |> mutate(species = sp, scenario = sc)))

saveRDS(glm_ci_community, "data/glm_ci_community.rds")
saveRDS(glm_ci_species,   "data/glm_ci_species.rds")

print(glm_ci_community, n = Inf)
glm_ci_species |> dplyr::filter(scenario == "ssp585") |>
  mutate(credible = lower > 0 | upper < 0) |> arrange(median) |> print(n = Inf)

#### cross-validated AUC: GLM vs BART, same folds ##############################

bart_vars <- names(rast("data/pred_stack.tif"))
x_bart    <- pa_matrix |> dplyr::select(dplyr::all_of(bart_vars)) |> as.data.frame()

cv_auc <- map_dfr(seq_along(modelable_species), function(j) {
  sp <- modelable_species[j]
  y  <- pa_matrix[[sp]]
  
  set.seed(42 + j)                                    # stratified folds
  folds <- integer(length(y))
  folds[y == 1] <- sample(rep(1:5, length.out = sum(y == 1)))
  folds[y == 0] <- sample(rep(1:5, length.out = sum(y == 0)))
  
  f <- if (glm_form$form[glm_form$species == sp] == "quadratic") f_quad else f_lin
  
  res <- map_dfr(1:5, function(k) {
    tr <- folds != k; te <- folds == k
    g  <- glm(f, data = cbind(x_train[tr, ], y = y[tr]), family = binomial(link = "probit"))
    b  <- dbarts::bart2(y ~ ., data = cbind(x_bart[tr, ], y = y[tr]),
                        keepTrees = TRUE, seed = j * k, verbose = FALSE)
    tibble(
      glm  = as.numeric(auc(roc(y[te], predict(g, newdata = x_train[te, ], type = "response"), quiet = TRUE))),
      bart = as.numeric(auc(roc(y[te], colMeans(dbarts:::predict.bart(b, newdata = x_bart[te, ])), quiet = TRUE))))
  })
  
  tibble(species = sp,
         glm_auc = mean(res$glm),  glm_sd  = sd(res$glm),
         bart_auc = mean(res$bart), bart_sd = sd(res$bart))
}, .progress = TRUE) |>
  mutate(diff = glm_auc - bart_auc) |>
  arrange(desc(glm_auc))

saveRDS(cv_auc, "data/cv_auc_glm_bart.rds")
print(cv_auc, n = Inf)
cv_auc |> summarise(glm = median(glm_auc), bart = median(bart_auc), glm_better = sum(diff > 0))
