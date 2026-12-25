# 01_glm_pa
# version 2026-12-25 10:27
# Probit GLM per species: elevation, snowfree, ndwi, summer_t_int
# (HLI and slope excluded: summer_t_int is interpolated from hli + ndwi + slope)

#### packages ##################################################################

library(tidyverse)
library(sf)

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