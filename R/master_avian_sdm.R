#==============================================================================#
#
# Species distribution modelling for breeding bird species in GB
# By David Baker
# Started 31/10/2024
#
#==============================================================================#


#==============================================================================#
# Set up
#==============================================================================#

# === Set library paths ===
.libPaths()


# === Define directories ===
sysPath <- Sys.getenv("OneDrive")
shStdDat <- file.path(sysPath, "RENEW/AA_RENEW_STANDARD_PRODUCTS/outputs")
shareDir <- file.path(sysPath,"RENEW/renew_data")


# === Load packages ===
library(sf)
library(data.table)
library(dplyr)
library(terra)
library(lubridate)
library(duckdb)
library(ranger)
library(scam)
library(Metrics)
library(dismo)
library(scales)
library(spatstat)
library(exactextractr)
library(ggplot2)
library(tidyterra)


# === Source functions ===
source("R/wrapper_fit_calibrated_rf.R")
source("R/ebd_zero_fill.R")
source("R/fit_calibrated_rf.R")
source("R/prepare_enviro_species_data.R")
source("R/bto_atlas_smooth.R")


# === Load spatial data ===

# = 1km sf os grid
gbGrd1km <- st_read("data/BNG_1KM_GB.gpkg")

# = Add 10km grid ref
gbGrd1km$grid_10km <- paste0(
  substr(gbGrd1km$os_gridref, 1L, 2L),
  substr(gbGrd1km$os_gridref, 3L, 3L),
  substr(gbGrd1km$os_gridref, 5L, 5L)
)



#==============================================================================#
# Calibrated RF
#==============================================================================#

# === Data for calibrated RF

# = Load data
envDatComp <- readRDS("data/environmental_data_1km_complete.rds")

# = Species habitat lookup
species_hab_lkup <- fread("data/bird_habitat_associations.csv") |>
  dplyr::filter(SEASON == "B")

# = Habitat coding
new_hab_coding <- fread("data/ceh_lc_coding.csv") %>%
  dplyr::select(new_code, new_class)

# === Define data pathways

# = Output path
output_path <-"outputs/ebird_uk_sdms"

# = ebird species data
f_ebd <- file.path(shareDir,"BIOLOGICAL_RECORD_DATA/ebd_GB_200501_202502_smp_relJan-2025_all_species.duckdb")

# = eBird effort data
f_smp <- file.path(shareDir, "BIOLOGICAL_RECORD_DATA/ebd_GB_200501_202502_smp_relJan-2025_sampling.duckdb")

# === Other parameters

# = Years
start_year = 2000
end_year = 2022

# =  Number of threads for models
nthreads = 32

# === Run breeding season 
for (i in 1:length(species_hab_lkup$SPECIES_BINOMIAL)) {
  
  # Focal species
  sp_i <- species_hab_lkup$SPECIES_BINOMIAL[i]
  sp_tidy_i <- gsub(" ", "_", sp_i)
  
  # File path
  f_out <-
    file.path(
      output_path,
      sprintf("%s_1km_breeding_temporal_full.RData", sp_tidy_i)
    )
  
  # Prepare environmental data
  sppEnvDat <-
    prepare_enviro_species_data(
      focal_species = sp_i,
      env_data = envDatComp,
      species_hab_lkup = species_hab_lkup,
      new_hab_coding = new_hab_coding
    )
  
  # Environmental and effort predictor variables
  predictor_variables <-
    c(
      sppEnvDat[[2]],
      "hedgerow_length_total",
      "river_length_total",
      "gfSpg",
      "gfWnt",
      "rfAnn",
      "tmpAnn",
      "tMinWnt",
      "tMaxSmr",
      "hour",
      "week",
      "year",
      "duration_minutes",
      "effort_distance_km",
      "protocol_type",
      "easting",
      "northing"
    )
  
  if (!file.exists(f)) {
  
    message("Running species: ", sp_i)
    
    # Run SDMs
    mod_cal <-
      fit_sdm_wrapper(
        scientificName = sp_i,
        envDat = sppEnvDat[[1]],
        grdkm = gbGrd1km,
        ebd_obs_path = f_ebd,
        ebd_eff_path = f_smp,
        pred_var = predictor_variables,
        start_year = start_year,
        end_year = end_year,
        nthreads = nthreads
      )
    
    # Save predictions and evaluation
    if (!is.null(mod_cal)) {
      save(mod_cal,
           file = f)
    }
  }
}


#==============================================================================#
# Create ensemble projections of species distributions for eBird SDMs
#==============================================================================#

# === Create 1km to 10km association
coordLkUp <- data.table::as.data.table(
  sf::st_drop_geometry(gbGrd1km)
)[
  ,
  .(
    id,
    os_gridref,
    grid = paste0(
      substr(os_gridref, 1L, 2L),
      substr(os_gridref, 3L, 3L),
      substr(os_gridref, 5L, 5L)
    ),
    easting,
    northing
  )
]


# === BTO Bird Atlas data

# = Load + filter
btoAtlas <-
  fread(file.path(shareDir, "BIOLOGICAL_RECORD_DATA/bto_atlas_open_data_files/distributions.csv")) %>%
  filter(
    period %in% c("2007/08-10/11", "2008-11"),
    resolution == 10,
    status %in% c("Confirmed", "Present", "Probable", "Breeding", "Seen"),
    island == "B"
  )

# = Add in coordinates
btoAtlas <- coordLkUp[btoAtlas, on = "grid"]
  merge(btoAtlas, coordLkUp, by = "grid")
btoAtlas <- btoAtlas[!is.na(btoAtlas$id)]

# = Add in species names

species_lookup <- 
  fread(file.path(shareDir, "BIOLOGICAL_RECORD_DATA/bto_atlas_open_data_files/species_lookup.csv"))

btoAtlas <- left_join(btoAtlas, species_lookup, by = join_by(speccode)) #%>% 
  dplyr::select(easting, northing, id, grid, season, scientific_name)


# ===
# === Create ensemble projections at 1km
# ===

# = Path to bird sdms at 1km
SDM1KM_PATH <- file.path(sysPath,"RENEW/renew_R/bird_distribution_modelling/outputs/ebird_uk_sdms")

# = list 1km models
sdm_1km <- list.files(SDM1KM_PATH, pattern = "1km_breeding_temporal_full")


# === Apply threshold and BTO atlas filter 
for(i in 1:length(sdm_1km)) {

  # SDM path
  sdm_path_i <- sdm_1km[i]
  
  # Species name
  scientificName <- 
    paste(strsplit(sdm_path_i, split = "\\/|_")[[1]][1:2],collapse = "_")
  print(scientificName)
  
  # Load SDM projections
  sdm_i <- get(load(file.path(SDM1KM_PATH, sdm_path_i)))

  # == Threshold & Consensus ==
  
  # Get thresholds (sensitivity 80)
  get_thres <- 
    data.table::as.data.table(sdm_i$thresholds)[thesTypes == "sen80"]
  
  # Set thresholds 
  mod_proj <- data.table::as.data.table(data.table::copy(sdm_i[[1]]))
  fit_cols <- grep("fit", names(mod_proj), value = TRUE)
  mod_proj <- mod_proj[, c("os_gridref", fit_cols), with = FALSE]
  thresholds <- as.numeric(get_thres[, -1])
  for (j in seq_along(fit_cols)) {
    data.table::set(
      mod_proj,
      j = fit_cols[j],
      value = as.integer(mod_proj[[fit_cols[j]]] >= thresholds[j])
    )
  }
  mod_proj[,
    occurrence_concensus := rowSums(.SD, na.rm = TRUE),
    .SDcols = fit_cols
  ]
  mod_proj <- merge(
    data.table::as.data.table(gbGrd1km),
    mod_proj[, .(os_gridref, occurrence_concensus)],
    by = "os_gridref",
    all.x = TRUE
  )
  mod_proj[
    ,
    occurrence_concensus := as.integer(occurrence_concensus > 5)
  ][, .(os_gridref, easting, northing, occurrence_concensus)]
  
  # == Filter on BTO 10km atlas ==
  btoSp <- btoAtlas %>%
    filter(scientific_name == sub("_"," ", scientificName) &
             season %in% "B")
  
  # Spatially smooth because 10km cells don't include all extent at 1km
  btoSpGrd <- coordLkUp[
    , N := data.table::fifelse(grid %in% unique(btoSp$grid), 1L, 0L)
  ]
  btoSpGrd <- bto_atlas_smooth(btoSpGrd, gbGrd1km)
  btoSpGrd[
    , BTO2 := as.integer(
      BTO > stats::quantile(BTO, probs = 0.1, na.rm = TRUE)
    )
  ]
  btoSpGrdId <- btoSpGrd[BTO2 == 1L, id]
  
  # Mask out BTO absences
  mod_proj$occurrence_concensus[!(mod_proj$id %in% btoSpGrdId)] <- 0
  
  # Rename occurrence column
  mod_proj <- mod_proj[,c("os_gridref", "occurrence_concensus")]
  names(mod_proj)[which(names(mod_proj) == "occurrence_concensus")] <- scientificName

  # Save
  fwrite(mod_proj, sprintf("outputs/species_1km_maps/%s.csv",scientificName))
  
}

# ===
# === Compile cell by species dataframe
# ===

# = Get model predictions
pred_dist_f <- list.files("outputs/species_1km_maps", full.names = TRUE)

# = Load and check for duplicate cells
sppProjList <- lapply(seq_along(pred_dist_f), function(i) {
  x <- fread(pred_dist_f[i])
  
  value_cols <- setdiff(names(x), "os_gridref")
  
  x <- x[
    ,
    lapply(.SD, max, na.rm = TRUE),
    by = "os_gridref",
    .SDcols = value_cols
  ]
  
  x
})

# = Combine list into single data.frame
sppProjDf <- Reduce(function(x, y) merge(x, y, by = "os_gridref", all = TRUE), sppProjList)
names(sppProjDf)

# = Save
fwrite(sppProjDf, file = "outputs/breeding_birds_1km_great_britain.csv")

# = Check plots
check_plot <- left_join(gbGrd1km,mod_proj)
ggplot(data = check_plot) +
  geom_sf(aes(colour = occurrence_concensus, fill = occurrence_concensus)) +
  scale_colour_terrain_c() +
  scale_fill_terrain_c() +
  theme_minimal()


#==============================================================================#
#====================================END=======================================#
#==============================================================================#