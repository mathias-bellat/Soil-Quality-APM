####################################################################
# This script is for creating the Iprod soil index based on        #
# Vogel et al. 2019 and also other pedotransfer functions          #         
#                                                                  #                                                  
# Author: Mathias Bellat                                           #
# Affiliation : Tübingen University                                #
# Creation date : 29/07/2024                                       #
# E-mail: mathias.archaeology@gmail.com                            #
####################################################################


# 0 Environment setup ##########################################################

# 0.1 Prepare environment ======================================================

# Folder check
getwd()

# Set folder direction
save_dir <- file.path(getwd(),"/analysis/data/derived_data/01 - Soil Indexes/Iprod")
setwd(dir="./analysis/data/raw_data/01 - Soil Indexes/Iprod")

# Clean up workspace
rm(list=setdiff(ls(), "save_dir"))

# 0.2 Install packages =========================================================

install.packages("pacman") #Install and load the "pacman" package (allow easier download of packages)
library(pacman)
pacman::p_load(psych, soiltexture, ggplot2, dplyr, stringr, terra, sf, cli) # Specify required packages and download it if needed

library(remotes)
install_github("PredictiveEcology/SpaDES.tools", dependencies = TRUE)
library(SpaDES.tools)

# 0.3 Show session infos =======================================================

sessionInfo()

# 01 Import data sets ##########################################################

# 01.1 Import soils depths =====================================================
depth <- rast("./Prediction_depth.tif")

# 01.2 Import soils infos for different depths =================================

# Soil from 0 - 10cm depth
rlist <- list.files("./soil_info/0_10", full.names=T)
rlist1 <- rlist[c(1,3,8)]
rlist1 <- rast(rlist1)
rlist2 <- rlist[c(2,9,10)]
rlist2 <- rast(rlist2)
rlist2 <- resample(rlist2, rlist1[[1]])
zero <- c(rlist1, rlist2)

# Soil from 10 - 30cm depth
rlist <- list.files("./soil_info/10_30/", full.names=T)
rlist1 <- rlist[c(1,3,8)]
rlist1 <- rast(rlist1)
rlist2 <- rlist[c(2,9,10)]
rlist2 <- rast(rlist2)
rlist2 <- resample(rlist2, rlist1[[1]])
ten <- c(rlist1, rlist2)

# Soil from 30 - 50cm depth
rlist <- list.files("./soil_info/30_50/", full.names=T)
rlist1 <- rlist[c(1,3,8)]
rlist1 <- rast(rlist1)
rlist2 <- rlist[c(2,9,10)]
rlist2 <- rast(rlist2)
rlist2 <- resample(rlist2, rlist1[[1]])
thirty <- c(rlist1, rlist2)

# Soil from 50 - 70cm depth
rlist <- list.files("./soil_info/50_70/", full.names=T)
rlist1 <- rlist[c(1,3,8)]
rlist1 <- rast(rlist1)
rlist2 <- rlist[c(2,9,10)]
rlist2 <- rast(rlist2)
rlist2 <- resample(rlist2, rlist1[[1]])
fifty <- c(rlist1, rlist2)

# Soil from 70 - 100cm depth
rlist <- list.files("./soil_info/70_100/", full.names=T)
rlist1 <- rlist[c(1,3,8)]
rlist1 <- rast(rlist1)
rlist2 <- rlist[c(2,9,10)]
rlist2 <- rast(rlist2)
rlist2 <- resample(rlist2, rlist1[[1]])
seventy <- c(rlist1, rlist2)

# 01.3 Resample Wbal according to soil maps ====================================
Wbal <- rast("./Water_balance.tif")

# 01.4 Organise the names and position of the raster ===========================

Soil <- c(zero, ten, thirty, fifty, seventy, depth, Wbal)

names(Soil)

Soil <- Soil[[c(3,1,2,5,6,4,9,7,8,11,12,10,15,13,14,17,18,16,21,19,20,23,24,22,
                27,25,26,29,30,28,31,32)]] # Re-order the raster position

# 01.5 Divide the raster in tiles and df =======================================

tiles <- list()
cli_progress_bar(
  format = "  Running tiles split {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = nlyr(Soil), clear = FALSE)
for (i in 1:nlyr(Soil)) {
  tiles[[i]] <- splitRaster(Soil[[i]], nx = 5, ny = 5)
  cli_progress_update()
}
cli_progress_done()

# 0 - 10 cm df
x <- tiles[c(1:6)]
zero <- list()
for (i in 1:length(x[[1]])) {
  zero[i] <- c(x[[1]][[i]], x[[2]][[i]], x[[3]][[i]], x[[4]][[i]],
                        x[[5]][[i]], x[[6]][[i]])
}

zero_df <- list()
for (i in 1:length(zero)) {
zero_df[[i]] <- as.data.frame(zero[[i]], xy = TRUE)
names(zero_df[[i]]) <- c("x", "y", "pH","CaCO3","Corg","Sand","Silt","Clay")
}

# 10 - 30 cm df
x <- tiles[c(7:12)]
ten <- list()
for (i in 1:length(x[[1]])) {
  ten[i] <- c(x[[1]][[i]], x[[2]][[i]], x[[3]][[i]], x[[4]][[i]],
                   x[[5]][[i]], x[[6]][[i]])
}

ten_df <- list()
for (i in 1:length(ten)) {
  ten_df[[i]] <- as.data.frame(ten[[i]], xy = TRUE)
  names(ten_df[[i]]) <- c("x", "y", "pH","CaCO3","Corg","Sand","Silt","Clay")
}

# 30 - 50 cm df
x <- tiles[c(13:18)]
thirty <- list()
for (i in 1:length(x[[1]])) {
  thirty[i] <- c(x[[1]][[i]], x[[2]][[i]], x[[3]][[i]], x[[4]][[i]],
                  x[[5]][[i]], x[[6]][[i]])
}

thirty_df <- list()
for (i in 1:length(thirty)) {
  thirty_df[[i]] <- as.data.frame(thirty[[i]], xy = TRUE)
  names(thirty_df[[i]]) <- c("x", "y", "pH","CaCO3","Corg","Sand","Silt","Clay")
}

# 50 - 70 cm df
x <- tiles[c(19:24)]
fifty <- list()
for (i in 1:length(x[[1]])) {
  fifty[i] <- c(x[[1]][[i]], x[[2]][[i]], x[[3]][[i]], x[[4]][[i]],
                  x[[5]][[i]], x[[6]][[i]])
}

fifty_df <- list()
for (i in 1:length(fifty)) {
  fifty_df[[i]] <- as.data.frame(fifty[[i]], xy = TRUE)
  names(fifty_df[[i]]) <- c("x", "y", "pH","CaCO3","Corg","Sand","Silt","Clay")
}

# 70 - 10 cm df
x <- tiles[c(25:30)]
seventy <- list()
for (i in 1:length(x[[1]])) {
  seventy[i] <- c(x[[1]][[i]], x[[2]][[i]], x[[3]][[i]], x[[4]][[i]],
                  x[[5]][[i]], x[[6]][[i]])
}

seventy_df <- list()
for (i in 1:length(seventy)) {
  seventy_df[[i]] <- as.data.frame(seventy[[i]], xy = TRUE)
  names(seventy_df[[i]]) <- c("x", "y", "pH","CaCO3","Corg","Sand","Silt","Clay")
}

# Extra infos
x <- tiles[c(31:32)]
info <- list()
for (i in 1:length(x[[1]])) {
  info[i] <- c(x[[1]][[i]], x[[2]][[i]])
}

info_df <- list()
for (i in 1:length(info)) {
  info_df[[i]] <- as.data.frame(info[[i]], xy = TRUE)
  names(info_df[[i]]) <- c("x", "y", "depth", "Wbal")
}

# 01.6 save the infos ==========================================================

# Create a list with all soil infos
list <- list(info = info_df, zero = zero_df, ten = ten_df, thirty = thirty_df, 
             fifty = fifty_df, seventy = seventy_df)

save(list, file = file.path(save_dir, "save/Pre-process_Iprod.RData"))

rm(list=setdiff(ls(), "save_dir"))

# 02 Prepare additional measurements ###########################################

# 02.1 Import and merge data ===================================================
load(file.path(save_dir, "save/Pre-process_Iprod.RData"))

# 02.2 Convert the depth into 5 different groups ===============================

for (i in 1:length(list$info)) {
  list$info[[i]]$class <- ifelse(list$info[[i]]$depth <= 10, 0,
                           ifelse(list$info[[i]]$depth <= 30, 1,
                                  ifelse(list$info[[i]]$depth <= 50, 2,
                                         ifelse(list$info[[i]]$depth <= 70, 3,4))))
}

# 02.3 Create the variable on texture ==========================================

for (i in 2:6) {
  t <- i - 1
  cli_text("Running i = {.val {t}} ({.val {5}} layers)")
  cli_progress_bar(
    format = "Running texture {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = length(list[[1]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    x_df <- list[[i]][[j]]
    texture_df <- x_df[,c(6:8)]
    colnames(texture_df) <- c("SAND","SILT", "CLAY")
    texture_df <- TT.normalise.sum(texture_df, css.names =  c("SAND","SILT", "CLAY")) # Normalised on 100%
    texture_resize <- TT.text.transf(
      tri.data = texture_df, dat.css.ps.lim = c(0, 0.002, 0.063, 2),  # German system
      base.css.ps.lim = c(0, 0.002, 0.02, 2) # IUSS system
    ) #resize for 0.02 micron
    colnames(texture_df) <- c("sand", "silt", "clay")
    colnames(texture_resize) <- c("sand_res", "silt_res", "clay_res")
    x_df <- cbind(x_df[,c(1:5)], texture_df, texture_resize)
    list[[i]][[j]] <- x_df
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# 03 Create the texture class ##################################################
# 03.1 Create a df with the texture class based on BK94 ========================

# Replace non use texture class

replacement_patterns <- c("Ls4" = "Ls", "Ls3" = "Ls", "Ls2" = "Ls", "Lt3" = "Lt", 
"Lt2" = "Lt", "Ut4" = "Ut", "Ut3" = "Ut", "Ut2" = "Ut", "Su4" = "Su", "Su3" = "Su", 
"Su2" = "Su", "Sl4" = "Sl", "Sl3" = "Sl", "Sl2" = "Sl", "St3" = "St", "St2" = "St")

# Create the df base on the tt.point.classes function from soiltexture
for (i in 2:6) {
  t <- i - 1
  cli_text("Running i = {.val {t}} ({.val {5}} layers)")
  cli_progress_bar(
    format = "Running soil texture {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = length(list[[1]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    x_df <- list[[i]][[j]]
    texture_df <- x_df[,c(6:8)]
    colnames(texture_df) <- c("SAND","SILT", "CLAY")
    texture_class <- as.data.frame(TT.points.in.classes( 
    tri.data    = texture_df, 
    class.sys   = "DE.BK94.TT"))
    
list[[i]][[j]]$texture_full <- apply(texture_class, 1, function(row) names(texture_class)[as.logical(row)])
    
# Replace the non used classes  
list[[i]][[j]]$texture <- str_replace_all(list[[i]][[j]]$texture_full, replacement_patterns)
cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# 03.2 Create a df with the texture class based on USDA ========================
length(list[[i]])
for (i in 2:3) {
  t <- i - 1
  cli_text("Running i = {.val {t}} ({.val {5}} layers)")
  cli_progress_bar(
    format = "Running soil texture for oak map {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \\ ETA: {cli::pb_eta} - {cli::pb_elapsed_clock}", 
    total = length(list[[i]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    x_df <- list[[i]][[j]]
    texture_df <- x_df[,c(9:11)]
    colnames(texture_df) <- c("SAND","SILT", "CLAY")
    texture_class <- as.data.frame(TT.points.in.classes( 
      tri.data    = texture_df, 
      class.sys   = "USDA.TT"))
    
    list[[i]][[j]]$texture_USDA <- apply(texture_class, 1, function(row) names(texture_class)[as.logical(row)])
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# 03.3 Export only the clay, loam and clayic-loam for oak ======================
# We take the 10 - 30 interval as it is the most stable and present soil depth increment

oak_texture_raster <- list()

for (j in 1:length(list[[2]])) {
oak_texture <- ifelse(list[[2]][[j]]$texture_USDA %in% c("Cl", "Lo","ClLo"), 1, 0)
oak_texture <- as.data.frame(cbind(list[[2]][[j]]$x, list[[2]][[j]]$y, oak_texture))
oak_texture_raster[[j]] <- rast(oak_texture, type = "xyz")
}

raster_final <- do.call(merge, oak_texture_raster)
crs(raster_final) <- "EPSG:32638"
plot(raster_final, main = "Oak (Quercus Brantii) suitability according to texture")
writeRaster(raster_final, file.path(save_dir, "maps/Oak_texture_map.tif"), overwrite=TRUE)

# 03.4 save the infos ==========================================================

save(list, file = file.path(save_dir, "save/Texture-process.RData"))
rm(list=setdiff(ls(), "save_dir"))

# 04 Compute basic pedotransfer functions ######################################

load("./export/save/Texture-process.RData")

# 04.1 Calculate the bulk density  =============================================

# Based on Sevastas et al. 2018
for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$bulk <- 2.268 - (0.179 * log(list[[i]][[j]]$sand)) - (0.345 * log(list[[i]][[j]]$Corg)) 
  }
}

# 04.2 Calculate the cation-exchange capacity (CEC)  ===========================

# Based on Khaledian et al. 2017
for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$cec <- 39.964 + (0.339 * list[[i]][[j]]$clay) - (0.453 * list[[i]][[j]]$silt) - 
      (0.296 * list[[i]][[j]]$sand) + (0.964 * list[[i]][[j]]$pH) + (0.475 * list[[i]][[j]]$Corg)
  }
}

# 04.3 Calculate the soil erodibility in kg ha−1 (SE)  =========================

# Based on Vaezi et al. 2016
for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$se <- (-959 * 10^-5) + (66 * 10^-5 * list[[i]][[j]]$silt) + 
      (61 * 10^-5 * list[[i]][[j]]$clay) 
  }
}

# 04.4 save the infos ==========================================================

save(list, file = file.path(save_dir, "save/Pedotransfer-process.RData"))
rm(list=setdiff(ls(), "save_dir"))

# 05 Create the potential Iprod equation #######################################

load(file.path(save_dir, "save/Pedotransfer-process.RData"))
# 05.1 Available water capacity function =======================================

# AWC conversion table from texture and bulk density (based on Blume et al. 2011 p.43)
AWC <- function(soilClass, Bulk){
  x <- as.data.frame(cbind(soilClass, Bulk))
  for (i in 1:nrow(x)) {
    
    if (x$Bulk[i] < 1.2){
      if(x$soilClass[i] == "Ss"){
        x$values[i] <- 9
      }
      else if(x$soilClass[i] == "Sl"){
        x$values[i] <- 21
      }
      else if(x$soilClass[i] == "Su"){
        x$values[i] <- 24
      }
      else if(x$soilClass[i] == "Slu"){
        x$values[i] <- 23
      }
      else if(x$soilClass[i] == "St"){
        x$values[i] <- 18
      }
      else if(x$soilClass[i] == "Uu"){
        x$values[i] <- 30
      }
      else if(x$soilClass[i] == "Us"){
        x$values[i] <- 28
      }
      else if(x$soilClass[i] == "Uls"){
        x$values[i] <- 24
      }
      else if(x$soilClass[i] == "Ut"){
        x$values[i] <- 26
      }
      else if(x$soilClass[i] == "Ls"){
        x$values[i] <- 21
      }
      else if(x$soilClass[i] == "Lt"){
        x$values[i] <- 18
      }
      else if(x$soilClass[i] == "Lts"){
        x$values[i] <- 17
      }
      else if(x$soilClass[i] == "Lu"){
        x$values[i] <- 21
      }
      else if(x$soilClass[i] == "Tt"){
        x$values[i] <- 20
      }
      else if(x$soilClass[i] == "Tl"){
        x$values[i] <- 19
      }
      else if(x$soilClass[i] == "Tu2"){
        x$values[i] <- 20
      }
      else if(x$soilClass[i] == "Tu3"){
        x$values[i] <- 22
      }
      else if(x$soilClass[i] == "Tu4"){
        x$values[i] <- 22
      }
      else if(x$soilClass[i] == "Ts2"){
        x$values[i] <- 18
      }
      else if(x$soilClass[i] == "Ts3"){
        x$values[i] <- 17
      }
      else if(x$soilClass[i] == "Ts4"){
        x$values[i] <- 17
      }
    }
    else if( 1.2 <= x$Bulk[i] & x$Bulk[i] <= 1.45){
      if(x$soilClass[i] == "Ss"){
        x$values[i] <- 9
      }
      else if(x$soilClass[i] == "Sl"){
        x$values[i] <- 21
      }
      else if(x$soilClass[i] == "Su"){
        x$values[i] <- 24
      }
      else if(x$soilClass[i] == "Slu"){
        x$values[i] <- 23
      }
      else if(x$soilClass[i] == "St"){
        x$values[i] <- 18
      }
      else if(x$soilClass[i] == "Uu"){
        x$values[i] <- 30
      }
      else if(x$soilClass[i] == "Us"){
        x$values[i] <- 28
      }
      else if(x$soilClass[i] == "Uls"){
        x$values[i] <- 24
      }
      else if(x$soilClass[i] == "Ut"){
        x$values[i] <- 26
      }
      else if(x$soilClass[i] == "Ls"){
        x$values[i] <- 21
      }
      else if(x$soilClass[i] == "Lt"){
        x$values[i] <- 18
      }
      else if(x$soilClass[i] == "Lts"){
        x$values[i] <- 17
      }
      else if(x$soilClass[i] == "Lu"){
        x$values[i] <- 21
      }
      else if(x$soilClass[i] == "Tt"){
        x$values[i] <- 15
      }
      else if(x$soilClass[i] == "Tl"){
        x$values[i] <- 14
      }
      else if(x$soilClass[i] == "Tu2"){
        x$values[i] <- 15
      }
      else if(x$soilClass[i] == "Tu3"){
        x$values[i] <- 17
      }
      else if(x$soilClass[i] == "Tu4"){
        x$values[i] <- 17
      }
      else if(x$soilClass[i] == "Ts2"){
        x$values[i] <- 15
      }
      else if(x$soilClass[i] == "Ts3"){
        x$values[i] <- 17
      }
      else if(x$soilClass[i] == "Ts4"){
        x$values[i] <- 17
      }
    }
    else if (1.45 < x$Bulk[i] & x$Bulk[i] <= 1.65){
      if(x$soilClass[i] == "Ss"){
        x$values[i] <- 7
      }
      else if(x$soilClass[i] == "Sl"){
        x$values[i] <- 18
      }
      else if(x$soilClass[i] == "Su"){
        x$values[i] <- 21
      }
      else if(x$soilClass[i] == "Slu"){
        x$values[i] <- 21
      }
      else if(x$soilClass[i] == "St"){
        x$values[i] <- 16
      }
      else if(x$soilClass[i] == "Uu"){
        x$values[i] <- 26
      }
      else if(x$soilClass[i] == "Us"){
        x$values[i] <- 25
      }
      else if(x$soilClass[i] == "Uls"){
        x$values[i] <- 22
      }
      else if(x$soilClass[i] == "Ut"){
        x$values[i] <- 24
      }
      else if(x$soilClass[i] == "Ls"){
        x$values[i] <- 16
      }
      else if(x$soilClass[i] == "Lt"){
        x$values[i] <- 13
      }
      else if(x$soilClass[i] == "Lts"){
        x$values[i] <- 14
      }
      else if(x$soilClass[i] == "Lu"){
        x$values[i] <- 17
      }
      else if(x$soilClass[i] == "Tt"){
        x$values[i] <- 13
      }
      else if(x$soilClass[i] == "Tl"){
        x$values[i] <- 13
      }
      else if(x$soilClass[i] == "Tu2"){
        x$values[i] <- 12
      }
      else if(x$soilClass[i] == "Tu3"){
        x$values[i] <- 15
      }
      else if(x$soilClass[i] == "Tu4"){
        x$values[i] <- 15
      }
      else if(x$soilClass[i] == "Ts2"){
        x$values[i] <- 13
      }
      else if(x$soilClass[i] == "Ts3"){
        x$values[i] <- 14
      }
      else if(x$soilClass[i] == "Ts4"){
        x$values[i] <- 14
      }
    }
    else {
      if(x$soilClass[i] == "Ss"){
        x$values[i] <- 7
      }
      else if(x$soilClass[i] == "Sl"){
        x$values[i] <- 16
      }
      else if(x$soilClass[i] == "Su"){
        x$values[i] <- 19
      }
      else if(x$soilClass[i] == "Slu"){
        x$values[i] <- 19
      }
      else if(x$soilClass[i] == "St"){
        x$values[i] <- 13
      }
      else if(x$soilClass[i] == "Uu"){
        x$values[i] <- 23
      }
      else if(x$soilClass[i] == "Us"){
        x$values[i] <- 22
      }
      else if(x$soilClass[i] == "Uls"){
        x$values[i] <- 21
      }
      else if(x$soilClass[i] == "Ut"){
        x$values[i] <- 22
      }
      else if(x$soilClass[i] == "Ls"){
        x$values[i] <- 14
      }
      else if(x$soilClass[i] == "Lt"){
        x$values[i] <- 11
      }
      else if(x$soilClass[i] == "Lts"){
        x$values[i] <- 11
      }
      else if(x$soilClass[i] == "Lu"){
        x$values[i] <- 15
      }
      else if(x$soilClass[i] == "Tt"){
        x$values[i] <- 12
      }
      else if(x$soilClass[i] == "Tl"){
        x$values[i] <- 11
      }
      else if(x$soilClass[i] == "Tu2"){
        x$values[i] <- 10
      }
      else if(x$soilClass[i] == "Tu3"){
        x$values[i] <- 13
      }
      else if(x$soilClass[i] == "Tu4"){
        x$values[i] <- 13
      }
      else if(x$soilClass[i] == "Ts2"){
        x$values[i] <- 12
      }
      else if(x$soilClass[i] == "Ts3"){
        x$values[i] <- 11
      }
      else if(x$soilClass[i] == "Ts4"){
        x$values[i] <- 11}
    }
    
  }
  return(x$values)
}

# 05.2 Compute AWC function on layers ==========================================

for (i in 2:6) {
  t <- i - 1
  cli_text("Running i = {.val {t}} ({.val {5}} layers)")
  cli_progress_bar(
    format = "Running AWC {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = length(list[[1]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$awc <- AWC(list[[i]][[j]]$texture, list[[i]][[j]]$bulk)
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# Create the function for whole soil depth
AWCtex <- function(value, AWC1, AWC2, AWC3, AWC4, AWC5) {
  result <- ifelse(value == 0,
                   AWC1,
                   ifelse(value == 1,
                          (AWC1 * 10 + AWC2 * 20),
                          ifelse(value == 2,
                                 (AWC1 * 10 + AWC2 * 20 + AWC3 * 20),
                                 ifelse(value == 3,
                                        (AWC1 * 10 + AWC2 * 20 + AWC3 * 20 + AWC4 * 20),
                                        (AWC1 * 10 + AWC2 * 20 + AWC3 * 20 + AWC4 * 20 + AWC5 * 30)))))
  return(result)
}

# Compute the function
for (j in 1:length(list[[1]])) {
  list[[1]][[j]]$AWCtex <- AWCtex(list[[1]][[j]]$class, list[[2]][[j]]$awc, list[[3]][[j]]$awc,
                                  list[[4]][[j]]$awc, list[[5]][[j]]$awc, list[[6]][[j]]$awc)
}

# 05.3 Calculate the water deficit =============================================

# Calculate the Water deficit in mm
for (j in 1:length(list[[1]])) {
  list[[1]][[j]]$Wdef <- list[[1]][[j]]$AWCtex + list[[1]][[j]]$Wbal
}

# IWater function Vogel et al. 2019 Fig.1
Iwater <- function(water_deficit) {
  # If entry is lower than -200, the score is 0
  if (water_deficit < -200) {
    score <- 0
  }
  # If entry is between -200 and 0, follow a linear function from 0 to 1
  else if (water_deficit >= -200 && water_deficit <= 0) {
    slope_linear <- 1 / (0 - (-200))
    intercept_linear <- -slope_linear * (-200)
    score <- slope_linear * water_deficit + intercept_linear
  }
  # If entry is over 0, the score is 1
  else {
    score <- 1
  }
  return(score)
}

# Compute IWater function
cli_progress_bar(
  format = "Running Iwater {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(list[[1]]), clear = FALSE)
for (j in 1:length(list[[1]])) {
  list[[1]][[j]]$IWater <- apply(list[[1]][[j]]['Wdef'], 1, Iwater)
  cli_progress_update()
}
cli_progress_done()

# 05.4 Isand function ==========================================================

# For sand (Isand) Vogel et al. 2019 Fig.2
Isand <- function(entry_value) {
  
  # If entry is below 10, score is 1
  if (entry_value < 10) {
    score <- 1
  }
  # If entry is between 10 and 80, score decreases from 1 to 0.3
  else if (entry_value >= 10 && entry_value <= 80) {
    slope <- (0.3 - 1) / (80 - 10)
    intercept <- 1 - slope * 10
    score <- slope * entry_value + intercept
  }
  # If entry is over 80, score is always 0.3
  else {
    score <- 0.3
  }
  return(score)
}


# Compute Isand function on layers 

for (i in 2:6) {
  t <- i - 1
  cli_text("Running i = {.val {t}} ({.val {5}} layers)")
  cli_progress_bar(
    format = "Running Isand {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = length(list[[i]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$Isand <- apply(list[[i]][[j]]['sand'], 1, Isand)
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# 05.5 Iclay function ==========================================================

# For clay (Iclay) Vogel et al. 2019 Fig.2
Iclay <- function(entry_value) {
  
  # If entry is below 30, score is 1
  if (entry_value < 30) {
    score <- 1
  }
  # If entry is between 30 and 80, score decreases from 1 to 0.3
  else if (entry_value >= 30 && entry_value <= 80) {
    slope <- (0.3 - 1) / (80 - 30)
    intercept <- 1 - slope * 30
    score <- slope * entry_value + intercept
  }
  # If entry is over 80, score is always 0.3
  else {
    score <- 0.3
  }
  return(score)
}

# Compute Iclay function on layers

for (i in 2:6) {
  t <- i - 1
  cli_text("Running i = {.val {t}} ({.val {5}} layers)")
  cli_progress_bar(
    format = "Running Iclay {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = length(list[[i]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$Iclay <- apply(list[[i]][[j]]['clay'], 1, Iclay)
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# 05.6 Harmonic mean of the both values ========================================

for (i in 2:6) {
  t <- i - 1
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$Itext <- 2 / ((1/list[[i]][[j]]$Iclay) + (1/list[[i]][[j]]$Isand))
  }
}

# 05.7 Compute and calculate the potential Isoil equation ======================

# Isoil equation based on Vogel et al. 2019 Eq4. Stone were not taken into acount
# and depth distribution of roots (Wi) was settle based on evaluation on the field

# Create the function for whole soil depth
Isoil<- function(value, Itext1, Itext2, Itext3, Itext4, Itext5) {
  result <- ifelse(value == 0,
                   Itext1,
                   ifelse(value == 1,
                          (Itext1 * 10 + (Itext2 * 20 *0.9))/30,
                          ifelse(value == 2,
                                 (Itext1 * 10 + (Itext2 * 20 *0.9) + (Itext3 * 20 *0.6))/50,
                                 ifelse(value == 3,
                                        (Itext1 * 10 + (Itext2 * 20 *0.9) + (Itext3 * 20 *0.6) + (Itext4 * 20 *0.4))/70,
                                        (Itext1 * 10 + (Itext2 * 20 *0.9) + (Itext3 * 20 *0.6) + (Itext4 * 20 *0.4) + 
                                           (Itext5 * 30 *0.2))/100))))
  
  return(result)
}

# Compute the function

for (j in 1:length(list[[1]])) {
  list[[1]][[j]]$Isoil <- Isoil(list[[1]][[j]]$class, list[[2]][[j]]$Itext , list[[3]][[j]]$Itext ,
                                list[[4]][[j]]$Itext , list[[5]][[j]]$Itext , list[[6]][[j]]$Itext )
}

# 05.8 Compute and calculate the potential Iprod equation ======================

harm_mean <- function(x) {
  n <- length(x)
  return(n / sum(1 / x))  # Calcul de la moyenne harmonique
}

# Iprod equation based on Vogel et al. 2019 Eq5. 
cli_progress_bar(
  format = "Running Iprod potential {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(list[[1]]), clear = FALSE)
for (j in 1:length(list[[1]])) {
  list[[1]][[j]]$IProd <- apply(list[[1]][[j]][c("IWater", "Isoil")], 1, harm_mean)
  cli_progress_update()
}
cli_progress_done()

# 06 Create the actual Iprod equation ##########################################

# 06.1 Iclay/Corg function =====================================================

# For clay/Corg
IClay.Corg <- function(clay, Corg) {
  entry_value <- clay/Corg
  # If entry is below 10, score is 1
  if (entry_value < 10) {
    score <- 1
  }
  # If entry is between 10 and 18, score decreases from 1 to 0
  else if (entry_value >= 10 && entry_value <= 18) {
    slope <-   -1 / (18 - 10)
    intercept <- 1 - slope * 10
    score <- slope * entry_value + intercept
  }
  # If entry is over 18, score is always 0
  else {
    score <- 0
  }
  return(score)
}

# Only for top soil regarding Vogel et al. 2019
cli_progress_bar(
  format = "Running Iclay/corg {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(list[[1]]), clear = FALSE)
for (j in 1:length(list[[2]])) {
  list[[2]][[j]]$Iclay.corg <- mapply(IClay.Corg, list[[2]][[j]]$clay, list[[2]][[j]]$Corg)
  cli_progress_update()
}
cli_progress_done()

# 06.2 Bulk density function ===================================================

# For Bulk density in the top soil
IBulk_top <- function(entry_value) {
  
  # If entry is below 1.3, score is 1
  if (entry_value < 1.3) {
    score <- 1
  }
  # If entry is between 1.3 and 1.8, score decreases from 1 to 0
  else if (entry_value>= 1.3 && entry_value <= 1.8) {
    slope <-   -1 / (1.8 - 1.3)
    intercept <- 1 - slope * 1.3
    score <- slope * entry_value + intercept
  }
  # If entry is over 1.8, score is always 0
  else {
    score <- 0
  }
  return(score)
}

# Only for top soil regarding Vogel et al. 2019
for (i in 2:3) {
  t <- i - 1
  cli_text("Running i = {.val {t}} ({.val {2}} layers)")
  cli_progress_bar(
    format = "Running Ibulk top layers {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = length(list[[i]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$IBulk <- apply(list[[i]][[j]]['bulk'], 1, IBulk_top)
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# For Bulk density in the sub soil
IBulk_lower <- function(entry_value) {
  
  # If entry is below 1.5, score is 1
  if (entry_value < 1.5) {
    score <- 1
  }
  # If entry is between 1.5 and 1.8, score decreases from 1 to 0
  else if (entry_value>= 1.5 && entry_value <= 1.8) {
    slope <-   -1 / (1.8 - 1.5)
    intercept <- 1 - slope * 1.5
    score<- slope * entry_value + intercept
  }
  # If entry is over 1.8, score is always 0
  else {
    score <- 0
  }
  return(score)
}

# Only for sub soil regarding Vogel et al. 2019
for (i in 4:6) {
  t <- i - 3
  cli_text("Running i = {.val {t}} ({.val {3}} layers)")
  cli_progress_bar(
    format = "Running Ibulk lower layers {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = length(list[[i]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$IBulk <- apply(list[[i]][[j]]['bulk'], 1, IBulk_lower)
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# 06.3 pH function =============================================================

IpH <- function(entry_value) {
  
  # If entry is below 3.3, score is 0
  if (entry_value < 3.3) {
    score <- 0
  }
  # If entry is between 3.3 and 5.2, score follows a linear function from 0 to 1
  else if (entry_value >= 3.3 && entry_value <= 5.2) {
    slope <- 1 / (5.2 - 3.3)
    intercept <- -slope * 3.3
    score <- slope * entry_value + intercept
  }
  # If entry is between 5.2 and 8.2, score is 1
  else if (entry_value > 5.2 && entry_value <= 8.2) {
    score <- 1
  }
  # If entry is between 8.2 and 9.0, score follows a linear function from 1 to 0
  else if (entry_value > 8.2 && entry_value<= 9.0) {
    slope <- -1 / (9.0 - 8.2)
    intercept <- 1 - slope * 8.2
    score <- slope * entry_value + intercept
  }
  # If entry is over 9, score is 0
  else {
    score <- 0
  }
  return(score)
}

# Compute the fonction

for (i in 2:6) {
  t <- i - 1
  cli_text("Running i = {.val {t}} ({.val {5}} layers)")
  cli_progress_bar(
    format = "Running IpH {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = length(list[[i]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$IpH<- apply(list[[i]][[j]]['pH'], 1, IpH)
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# 06.4 CaCO3 function ==========================================================

# For CaC03 (Umer et al. 2020)
ICaCO3 <- function(entry_value) {
  
  # If entry is between 0 and 10, score follows a linear function from 0 to 1
  if (entry_value >= 0 && entry_value <= 10) {
    slope <- 1 / (10)
    intercept <- -slope * 1
    score <- slope * entry_value + intercept
  }
  
  # If entry is between 10 and 20, score is 1
  else if (entry_value > 10 && entry_value <= 20) {
    score <- 1
  }
  # If entry is between 20 and 50, score follows a linear function from 1 to 0
  else if (entry_value > 20 && entry_value <= 50) {
    slope <- -1 / (50 - 20)
    intercept <- 1 - slope * 20
    score <- slope * entry_value + intercept
  }
  # If entry is over 50, score is 0
  else {
    score <- 0
  }
  
  return(score)  # Return the score
}

# Compute the fonction

for (i in 2:6) {
  t <- i - 1
  cli_text("Running i = {.val {t}} ({.val {5}} layers)")
  cli_progress_bar(
    format = "Running ICaCO3 {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = length(list[[i]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$ICaCO3 <- apply(list[[i]][[j]]['CaCO3'], 1, ICaCO3)
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}


# 06.5 Harmonic mean of all values =============================================

harm_mean <- function(x) {
  n <- length(x)
  return(n / sum(1 / x))  # Calcul de la moyenne harmonique
}

# Iprod equation based on Vogel et al. 2019 Eq6.
# For 0 - 10 soil
cli_progress_bar(
  format = "Running Harmonic mean top layer {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(list[[i]]), clear = FALSE)
for (j in 1:length(list[[2]])) {
  list[[2]][[j]]$IProd.actual <- apply(list[[2]][[j]][,c("ICaCO3", "IBulk","IpH","Iclay.corg")], 1, harm_mean)
  cli_progress_update()
}
cli_progress_done()

# For lower depths
for (i in 3:6) {
  t <- i - 2
  cli_text("Running i = {.val {t}} ({.val {4}} layers)")
  cli_progress_bar(
    format = "Running Harmonic mean lower layers {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = length(list[[i]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$IProd.actual <- apply(list[[i]][[j]][c("ICaCO3", "IBulk","IpH")], 1, harm_mean)
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# 06.5 Iprod actual fonction ===================================================

# Iprod equation mean based on Vogel et al. 2019 Eq7.
# and depth distribution of roots (Wi) was settle based on evaluation on the field
Iprod.actual <- function(value, Iprod1, Iprod2, Iprod3, Iprod4, Iprod5) {
  result <- ifelse(value == 0,
                   Iprod1,
                   ifelse(value == 1,
                          (Iprod1 * 10 + (Iprod2 * 20 *0.9))/30,
                          ifelse(value == 2,
                                 (Iprod1 * 10 + (Iprod2 * 20 *0.9) + (Iprod3 * 20 *0.6))/50,
                                 ifelse(value == 3,
                                        (Iprod1 * 10 + (Iprod2 * 20 *0.9) + (Iprod3 * 20 *0.6) + (Iprod4 * 20 *0.4))/70,
                                        (Iprod1 * 10 + (Iprod2 * 20 *0.9) + (Iprod3 * 20 *0.6) + (Iprod4 * 20 *0.4) + 
                                           (Iprod5 * 30 *0.2))/100))))
  
  return(result)
}

# Compute the function

for (j in 1:length(list[[1]])) {
  list[[1]][[j]]$IProd.actual <- Iprod.actual(list[[1]][[j]]$class, list[[2]][[j]]$IProd.actual , list[[3]][[j]]$IProd.actual ,
                                              list[[4]][[j]]$IProd.actual , list[[5]][[j]]$IProd.actual , list[[6]][[j]]$IProd.actual )
}

save(list, file =  file.path(save_dir, "save/Iprod.RData"))

# 06.7 Export information as Raster ============================================

# Export Iprod potential raster
x_normalise <- list()
for (j in 1:length(list[[1]])) {
  x_df <- list[[1]][[j]][,c(1,2,10)]
  x_normalise[[j]] <- rast(x_df, type = "xyz")
}

raster_potential <- do.call(merge, x_normalise)
crs(raster_potential) <- "EPSG:32638"
plot(raster_potential)

# Export Iprod actual raster
x_normalise <- list()
for (j in 1:length(list[[1]])) {
  x_df <- list[[1]][[j]][,c(1,2,11)]
  x_normalise[[j]] <- rast(x_df, type = "xyz")
}

raster_actual <- do.call(merge, x_normalise)
crs(raster_actual) <- "EPSG:32638"
plot(raster_actual)

terra::writeRaster(raster_potential,  file.path(save_dir, "maps/Iprod_potential.tif"), overwrite = TRUE)
terra::writeRaster(raster_actual, file.path(save_dir, "maps/Iprod_potential.tif"), overwrite = TRUE)