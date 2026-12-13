####################################################################
# This script is for downloading the covariates and climate data   #
# for past and present time past time via an API                   #         
#                                                                  #                                                  
# Author: Mathias Bellat                                           #
# Affiliation : Tübingen University                                #
# Creation date : 01/12/2026                                       #
# E-mail: mathias.archaeology@gmail.com                            #
####################################################################


# 0 Environment setup ##########################################################

# 0.1 Prepare environment ======================================================

# Folder check
getwd()

# Set folder direction
setwd(dir="./analysis/data/raw_data/")

# Clean up workspace
rm(list = ls(all.names = TRUE))

# 0.2 Install packages =========================================================

install.packages("pacman")        #Install and load the "pacman" package (allow easier download of packages)
library(pacman)
pacman::p_load(pastclim, terra, sf, httr, geodata, cli, googledrive, mapview) # Specify required packages and download it if needed

# 0.3 Show session infos =======================================================

sessionInfo()

# 01 Import data sets ##########################################################

# 01.1 Import background layers ================================================
# Two are need as the reprojection of the CHELSA with a smaller extend exclude 
# a part of the layers
grid <- rast("./Large_grid.tif")
crs(grid) <- "EPSG:4326"

depth <- rast("./01 - Soil Indexes/Iprod/Prediction_depth.tif")
crs(depth) <- "EPSG:32638"

# 01.2 Transform it as a SFG  ==================================================
ext_poly <- as.polygons(ext(grid), crs = crs(grid))
sf_poly <- st_as_sf(ext_poly)
sfg_poly <- st_geometry(sf_poly)[[1]]  

# 02 Import data sets ##########################################################

# 02.1 Import from Google Drive ================================================
drive_auth()
files <- drive_ls()

# Import NDVI
file <- files[files$name == "Sentinel2_NDVI.tif",]
drive_download(
  as_id(file$id),
  path = "./covariates_raw/NDVI_raw.tif", 
  overwrite = TRUE
)

# Import NDWI
file <- files[files$name == "Sentinel2_NDWI.tif",]
drive_download(
  as_id(file$id),
  path = "./covariates_raw/NDWI_raw.tif", 
  overwrite = TRUE
)

# 02.2 Convert from polylign to distance raster ================================

water <- st_read("./shapefiles/Natural.gpkg", layer = "Waterways")
road <- st_read("./shapefiles/Sites.gpkg", layer = "Road")

mapview(road, color = "red") + mapview(water)

r_extent <- as.polygons(depth)
r_extent_sf <- st_as_sf(r_extent)

road_raster  <- rasterize(vect(road), depth, field=1, background=NA)
water_raster  <- rasterize(vect(water), depth, field=1, background=NA)

dist_road <- distance(road_raster)
dist_water <- distance(water_raster)

writeRaster(dist_road , "./03 - APM/covariates/distance/Road_distance.tif", overwrite=TRUE)
writeRaster(dist_water, "./03 - APM/covariates/distance/Water_distance.tif", overwrite=TRUE)

# 02.3 Convert from polygon to raster ==========================================

soil <- st_read("./shapefiles/Soils.gpkg", layer = "Soil_1960")
geohydro <- st_read("./shapefiles/Natural.gpkg", layer = "Geohydrology")
geomorpho <- st_read("./shapefiles/Natural.gpkg", layer = "Geomorphology")
geol <- st_read("./shapefiles/Natural.gpkg", layer = "Geology")

soil_raster  <- rasterize(vect(soil), depth, field= "Class", background=NA)
geohydro_raster  <- rasterize(vect(geohydro), depth, field="Class", background=NA)
geomorpho_raster  <- rasterize(vect(geomorpho), depth, field="Class", background=NA)
geol_raster  <- rasterize(vect(geol), depth, field="Class", background=NA)

writeRaster(soil_raster, "./covariates_raw/Soil.tif", overwrite=TRUE)
writeRaster(geohydro_raster, "./covariates_raw/Geohydrology.tif", overwrite=TRUE)
writeRaster(geomorpho_raster, "./covariates_raw/Geomorphology.tif", overwrite=TRUE)
writeRaster(geol_raster, "./covariates_raw/Geology.tif", overwrite=TRUE)

# 02.4 Resize GEE raster =======================================================
DEM_raw <- rast("./covariates_raw/DEM_raw.tif")
NDWI_raw <- rast("./covariates_raw/NDWI_raw.tif")
NDVI_raw <- rast("./covariates_raw/NDVI_raw.tif")

DEM <- resample(DEM_raw, depth, method = "bilinear")
DEM <- crop(DEM, depth)
NDWI <- resample(NDWI_raw, depth, method = "bilinear")
NDWI <- crop(NDWI, depth)
NDVI <- resample(NDVI_raw, depth, method = "bilinear")
NDVI <- crop(NDVI, depth)

writeRaster(DEM, "./covariates_raw/DEM.tif", overwrite=TRUE)
writeRaster(NDWI, "./covariates_raw/NDWI.tif", overwrite=TRUE)
writeRaster(NDVI, "./covariates_raw/NDVI.tif", overwrite=TRUE)

# 03 Download and compute the present-climate data ##############################

# 03.1 Download the present WolrdClim  =========================================
temp <- worldclim_country("Iraq",var="tavg", res=0.5, "./01 - Soil Indexes/Iprod/WolrdClim.tif", version="2.1")
prec <- worldclim_country("Iraq",var="prec", res=0.5, "./01 - Soil Indexes/Iprod/WolrdClim.tif", version="2.1")

# 03.2 Resize the present WolrdClim temperature ================================
temp_mean <- mean(temp)
BIO01 <- project(temp_mean, "EPSG:32638")
BIO01 <-resample(BIO01, depth, method = "bilinear") #Careful to implement "near" option for classification maps
BIO01 <- crop(BIO01, depth)
terra::writeRaster(BIO01, "./01 - Soil Indexes/Palaeosol/WorldClim_BIO01.tif", overwrite=T)
plot(BIO01)

# 03.3 Resize the present WolrdClim precipitation full =========================
prec_sum <- sum(prec)
BIO12 <- project(prec_sum, "EPSG:32638")
BIO12 <-resample(BIO12, depth, method = "bilinear") #Careful to implement "near" option for classification maps
BIO12 <-crop(BIO12, depth)
terra::writeRaster(BIO12, "./01 - Soil Indexes/Palaeosol/WorldClim_BIO12.tif", overwrite=T)
plot(BIO12)

# 03.4 Compute the water balance  ==============================================

# Compute PREC from Mars to August
sub_stack <- prec[[3:8]]
prec_sum <- sum(sub_stack)

BIO12 <- project(prec_sum, "EPSG:32638")
BIO12 <-resample(BIO12, depth, method = "bilinear") #Careful to implement "near" option for classification maps
BIO12 <-crop(BIO12, depth)

# Load PET
pet_raw <- rast("./covariates_raw/PET_raw.tif")
pet <- resample(pet_raw, depth, method = "bilinear")
pet <- crop(pet, depth)

# Compute water balance
water_balance <- BIO12 - pet
terra::writeRaster(water_balance, "./01 - Soil Indexes/Iprod/Water_balance.tif", overwrite=T)
plot(water_balance)

# 03.5 Download the present CHELSA  ============================================
help("CHELSA_trace21k_1.0")

get_vars_for_dataset(dataset = "CHELSA_trace21k_1.0_0.5m_vsi")
dir.create("./01 - Soil Indexes/Palaeosol/CHELSA_PRESENT")

# Say yes "1" for including the test samples of pastclim
set_data_path(path_to_nc = "./01 - Soil Indexes/Palaeosol/CHELSA_PRESENT")

download_dataset(dataset = "CHELSA_trace21k_1.0_0.5m_vsi")
get_time_bp_steps(dataset = "CHELSA_trace21k_1.0_0.5m_vsi")

CHELSA_present <- region_slice(
  time_bp = 0,
  bio_variables = get_vars_for_dataset(dataset = "CHELSA_trace21k_1.0_0.5m_vsi"),
  dataset = "CHELSA_trace21k_1.0_0.5m_vsi"
)

# 03.6 Resize the present CHELSA  ==============================================
CHELSA_present <- crop(CHELSA_present, grid)
CHELSA_present <- project(CHELSA_present, "EPSG:32638")
CHELSA_present <- resample(CHELSA_present, depth, method = "bilinear") #Careful to implement "near" option for classification maps
CHELSA_present <- crop(CHELSA_present, depth)
terra::writeRaster(CHELSA_present, "./01 - Soil Indexes/Palaeosol/CHELSA_present.tif", overwrite=T)
plot(CHELSA_present)

# 04 Download and compute past Climate CHELSA ##################################

# 04.1 Download the past CHELSA  ===============================================
dir.create("./01 - Soil Indexes/Palaeosol/CHELSA_PAST")

# If a VIF selection is done
# Select here the variables selected by the model in the training phase
#bio_variables <- read.csv("./analysis/data/derived_data/01 - Soil Indexes/Palaeosol/model/vif_results.txt", sep="")
#bio_variables <- bio_variables[-bio_variables$DEM,] #Remove the DEM layer

# If no VIF selection
bio_variables <- get_vars_for_dataset(dataset = "CHELSA_trace21k_1.0_0.5m_vsi")

eras <- c("EBA", "MBA", "LBA", "IA")
for (period in eras) {
  dir.create(paste0("./01 - Soil Indexes/Palaeosol/CHELSA_PAST/",period))
}

# Time slot goes from 2,600 B.C. to 300 B.C. 
time_period <- list(EBA = c(-4500, -4000), MBA = c(-3900, -3500),
                    LBA = c(-3400, -2900), IA = c(-2800, -2300)
)

# 04.2 Download variables for the palaeosol ====================================

for (variable in bio_variables) {
  cli_text("Running {.val {variable}} : ({length(bio_variables)} layers)")
  cli_progress_bar(
    format = "Running CHELSA {.val {period}} {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = 4, clear = FALSE)
  for (period in eras) {
    x <- region_series(
      time_bp = list(min = min(time_period[[period]]), max = max(time_period[[period]])),
      bio_variables = variable,
      dataset = "CHELSA_trace21k_1.0_0.5m_vsi"
    )
    x <- crop(x, grid)
    x <- rast(x)
    x <- mean(x, na.rm = TRUE)
    x <- project(x, "EPSG:32638")
    x <- resample(x, depth, method = "bilinear") #Careful to implement "near" option for classification maps
    x <- crop(x, depth)
    writeRaster(x, paste0("./01 - Soil Indexes/Palaeosol/CHELSA_PAST/",period, "/",variable, ".tif" ), overwrite=T)
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# 04.3 Combine all the bio variables in a raster ===============================

for (period in eras) {
  list <- list.files(paste0("./01 - Soil Indexes/Palaeosol/CHELSA_PAST/",period, "/"), full.names=T)
  r <- rast(list)
  names(r) <- get_vars_for_dataset(dataset = "CHELSA_trace21k_1.0_0.5m_vsi")
  writeRaster(r, paste0("./01 - Soil Indexes/Palaeosol/CHELSA_PAST/cov_", period,".tif"))
  
}
