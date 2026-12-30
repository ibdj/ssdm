#### Table S1.4: B-std for all recorded species ################################

modelable_species <- readRDS("data/modelable_species.rds")

tab_s1_4 <- idx_all |>
  dplyr::transmute(
    Species              = taxon,
    `GBIF accepted name` = dplyr::if_else(species == taxon, "", species),
    `Tundra cells`       = tundra,
    `Boreal cells`       = boreal,
    B                    = round(B, 2),
    `B-std`              = round(B_std, 2),
    Modelled             = dplyr::if_else(taxon %in% modelable_species, "yes", "")
  ) |>
  dplyr::arrange(dplyr::desc(`B-std`))

readr::write_csv(tab_s1_4, "data/table_S1_4_bstd.csv")
nrow(tab_s1_4); sum(tab_s1_4$Modelled == "yes")    # expect 79 and 17