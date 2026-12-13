####################################################################
# This script is the oak suitability mapping                       #                       
#                                                                  #                                                   
# Author: Mathias Bellat                                           #
# Affiliation : Tubingen University                                #
# Creation date : 02/09/2025                                       #
# E-mail: mathias.archaeology@gmail.com                            #
####################################################################


# 0 Environment setup ##########################################################

# 0.1 Prepare environment ======================================================

# Folder check
getwd()

# Set folder direction
save_dir <- file.path(getwd(),"analysis/data/derived_data")
setwd(dir="./analysis/data/raw_data")


# Clean up workspace
rm(list=setdiff(ls(), "save_dir"))

# 0.2 Install packages =========================================================

install.packages("pacman")        
#Install and load the "pacman" package (allow easier download of packages)
library(pacman)
pacman::p_load(terra)


# 0.3 Show session infos =======================================================

sessionInfo()

# 01 Import data sets ##########################################################

# 01.1 Import soils infos ======================================================
DEM <- rast("./covariates_raw/DEM_smooth.tif")
Slope <- rast("./covariates_raw/Slope.tif")
Texture <- rast(file.path(save_dir, "01 - Soil Indexes/Iprod/maps/Oak_texture_map.tif"))
Depth <- rast("./01 - Soil Indexes/Iprod/Prediction_depth.tif")

# 02 Compute the map ###########################################################

# 02.1 Compute the values ======================================================

DEM_values <- matrix(c(-Inf,500,0,   
                      500,700,1,
                      700,1450,2,
                      1450,2000,1,
                      2000, Inf,0),
                      ncol=3, byrow=TRUE)

DEM <- classify(DEM, DEM_values)

Slope_values <- matrix(c(-Inf,0,0,   
                        0,0.30,1,
                        0.3,0.45,2,
                        0.45,0.55,1,
                        0.55, Inf,0),
                      ncol=3, byrow=TRUE)

Slope <- classify(Slope, Slope_values)

Depth_values <- matrix(c(-Inf,30,0,   
                         30,70,1,
                         70, Inf,2),
                       ncol=3, byrow=TRUE)

Depth <- classify(Depth, Depth_values)

# 02.2 Combine the values ======================================================

Stack <- c(DEM, Slope, Texture, Depth)
names(Stack) <- c("DEM", "Slope", "Texture", "Depth")
plot(Stack)

Oak_suitability <- app(Stack, prod)

# 03.3 Plot and export the maps ================================================
writeRaster(Stack, file.path(save_dir, "02 - Oak suitability/Oak_stack.tif"), overwrite = TRUE)
writeRaster(Oak_suitability, file.path(save_dir, "02 - Oak suitability/Oak_map.tif"), overwrite = TRUE)
plot(Oak_suitability)
