####################################################################
# This script is for creating soil quality index based             #
# Nabiollahi et al. 2018                                           #                                                         
#                                                                  #                                                  
# Author: Mathias Bellat                                           #
# Affiliation : Tübingen University                                #
# Creation date : 08/01/2025                                       #
# E-mail: mathias.archaeology@gmail.com                            #
####################################################################


# 0 Environment setup ##########################################################

# 0.1 Prepare environment ======================================================

# Folder check
getwd()

# Set folder direction
save_dir <- file.path(getwd(),"analysis/data/derived_data/01 - Soil Indexes/")
setwd(dir="./analysis/data/raw_data/01 - Soil Indexes/")

# Clean up workspace
rm(list=setdiff(ls(), "save_dir"))

# 0.2 Install packages =========================================================

install.packages("pacman")#Install and load the "pacman" package (allow easier download of packages)
library(pacman)

pacman::p_load(psych, soiltexture, ggplot2, dplyr, raster, cli, stringr, terra) # Specify required packages and download it if needed

library(remotes)
install_github("PredictiveEcology/SpaDES.tools", dependencies = TRUE)
library(SpaDES.tools)

# 0.3 Show session infos =======================================================

sessionInfo()

# 01 Import data sets ##########################################################

# 01.1 Import previously computed values =======================================

load(file.path(save_dir, "Iprod/save/Pedotransfer-process.RData"))

# 01.2 Import additional soils info for different depths =======================

# Soil from 0 - 10 cm depth
rlist <- list.files("./Iprod/soil_info/0_10/", full.names=T)
rlist <- rlist[c(4:7)]
zero <- rast(rlist)

# Soil from 10 - 30 cm depth
rlist <- list.files("./Iprod/soil_info/10_30/", full.names=T)
rlist <- rlist[c(4:7)]
ten <- rast(rlist)

# Soil from 30 - 50 cm depth
rlist <- list.files("./Iprod/soil_info/30_50/", full.names=T)
rlist <- rlist[c(4:7)]
thirty <- rast(rlist)

# Soil from 50 - 70 cm depth
rlist <- list.files("./Iprod/soil_info/50_70/", full.names=T)
rlist <- rlist[c(4:7)]
fifty <- rast(rlist)

# Soil from 70 - 100 cm depth
rlist <- list.files("./Iprod/soil_info/70_100/", full.names=T)
rlist <- rlist[c(4:7)]
seventy <- rast(rlist)

Soil <- c(zero, ten, thirty, fifty, seventy)

# 01.3 Divide the raster in tiles and df =======================================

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
x <- tiles[c(1:4)]
zero <- list()
for (i in 1:length(x[[1]])) {
  zero[i] <- c(x[[1]][[i]], x[[2]][[i]], x[[3]][[i]], x[[4]][[i]])
}

zero_df <- list()
for (i in 1:length(zero)) {
  zero_df[[i]] <-  as.data.frame(zero[[i]], xy = TRUE)
  names(zero_df[[i]]) <- c("x", "y", "Ct","EC","MWD","Nt")
}

# 10 - 30 cm df
x <- tiles[c(5:8)]
ten <- list()
for (i in 1:length(x[[1]])) {
  ten[i] <- c(x[[1]][[i]], x[[2]][[i]], x[[3]][[i]], x[[4]][[i]])
}

ten_df <- list()
for (i in 1:length(ten)) {
  ten_df[[i]] <- as.data.frame(ten[[i]], xy = TRUE)
  names(ten_df[[i]]) <- c("x", "y", "Ct","EC","MWD","Nt")
}

# 30 - 50 cm df
x <- tiles[c(9:12)]
thirty <- list()
for (i in 1:length(x[[1]])) {
  thirty[i] <- c(x[[1]][[i]], x[[2]][[i]], x[[3]][[i]], x[[4]][[i]])
}

thirty_df <- list()
for (i in 1:length(thirty)) {
  thirty_df[[i]] <- as.data.frame(thirty[[i]], xy = TRUE)
  names(thirty_df[[i]]) <- c("x", "y", "Ct","EC","MWD","Nt")
}

# 50 - 70 cm df
x <- tiles[c(13:16)]
fifty <- list()
for (i in 1:length(x[[1]])) {
  fifty[i] <- c(x[[1]][[i]], x[[2]][[i]], x[[3]][[i]], x[[4]][[i]])
}

fifty_df <- list()
for (i in 1:length(fifty)) {
  fifty_df[[i]] <- as.data.frame(fifty[[i]], xy = TRUE)
  names(fifty_df[[i]]) <- c("x", "y", "Ct","EC","MWD","Nt")
}

# 70 - 10 cm df
x <- tiles[c(17:20)]
seventy <- list()
for (i in 1:length(x[[1]])) {
  seventy[i] <- c(x[[1]][[i]], x[[2]][[i]], x[[3]][[i]], x[[4]][[i]])
}

seventy_df <- list()
for (i in 1:length(seventy)) {
  seventy_df[[i]] <- as.data.frame(seventy[[i]], xy = TRUE)
  names(seventy_df[[i]]) <- c("x", "y", "Ct","EC","MWD","Nt")
}

list_new <- list(zero = zero_df, ten = ten_df, thirty = thirty_df, 
                 fifty = fifty_df, seventy = seventy_df)

for (i in 2:6){
  t <- i -1
  cli_text("Running i = {.val {t}} ({.val {5}} layers)")
  cli_progress_bar(
    format = "Running combining {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \\ ETA: {cli::pb_eta} - {cli::pb_elapsed_clock}", 
    total = length(list[[i]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]] <- cbind(list[[i]][[j]], list_new[[t]][[j]][,c(3:6)])
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

rm(list=setdiff(ls(), c("save_dir", "list")))

# 02 Create the SQI ############################################################

# 02.1 pH score ================================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$pH.score <- 1-((list[[i]][[j]]$pH-7.025466)/0.601771)
  }
}

# 02.2 CaCO3 score =============================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$CaCO3.score <- 1-((list[[i]][[j]]$CaCO3-3.81821609)/55.2429272)
  }
}

# 02.3 Nt score ================================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$Nt.score <- (list[[i]][[j]]$Nt-0.03410605)/0.60781488
  }
}

# 02.4 Ct score ================================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$Ct.score <- (list[[i]][[j]]$Ct-1.4818877)/9.1861288
  }
}

# 02.5 Corg score ==============================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$Corg.score <- (list[[i]][[j]]$Corg-0.22)/58.84114
  }
}

# 02.6 Sand score ==============================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$sand.score <- 1-((list[[i]][[j]]$sand-2.106411)/54.38745)
  }
}

# 02.7 Clay score ==============================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$clay.score <- 1-((list[[i]][[j]]$clay-6.706386)/50.3021)
  }
}

# 02.8 MWD score ===============================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$MWD.score <- (list[[i]][[j]]$MWD-0.020378841)/0.220139997
  }
}

# 02.9 EC score ================================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$EC.score <- (list[[i]][[j]]$EC-0.083222702)/0.255893204/1000
  }
}

# 02.10 Bulk score =============================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$Bulk.score <- (list[[i]][[j]]$bulk-0.55)/1.55
  }
}



# 02.11 SE score ===============================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$SE.score <- 1-((list[[i]][[j]]$se-0.002493)/0.050634)
  }
}

# 02.12 CEC score ==============================================================

for (i in 2:6) {
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$CEC.score <- (list[[i]][[j]]$cec-20.16465377)/27.0828928
  }
}

# 02.13 Combine all scores =====================================================

for (i in 2:6) {
  t <- i -1
  cli_text("Running i = {.val {t}} ({.val {5}} layers)")
  cli_progress_bar(
    format = "Running SQI {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \\ ETA: {cli::pb_eta} - {cli::pb_elapsed_clock}", 
    total = length(list[[i]]), clear = FALSE)
  for (j in 1:length(list[[i]])) {
    list[[i]][[j]]$SQI <- apply(list[[i]][[j]][,22:33], 1, function(x) sum(x, na.rm = TRUE)/12)
    cli_progress_update()
  }
  cli_progress_done()
  cat("\n")
}

# 02.14 Compute for all depths =================================================


# Create the function for whole soil depth
Isoil<- function(value, SQI1, SQI2, SQI3, SQI4, SQI5) {
  result <- ifelse(value == 0,
                   SQI1,
                   ifelse(value == 1,
                          (SQI1 * 10 + (SQI2 * 20))/30,
                          ifelse(value == 2,
                                 (SQI1 * 10 + (SQI2 * 20) + (SQI3 * 20))/50,
                                 ifelse(value == 3,
                                        (SQI1 * 10 + (SQI2 * 20) + (SQI3 * 20) + (SQI4 * 20))/70,
                                        (SQI1 * 10 + (SQI2 * 20) + (SQI3 * 20) + (SQI4 * 20) + 
                                           (SQI5 * 30))/100))))
  
  return(result)
}

# Compute the function
for (j in 1:length(list[[1]])) {
  list[[1]][[j]]$SQI <- Isoil(list[[1]][[j]]$class, list[[2]][[j]]$SQI , list[[3]][[j]]$SQI ,
                              list[[4]][[j]]$SQI , list[[5]][[j]]$SQI , list[[6]][[j]]$SQI )
}

# 03 Export the SQI ############################################################
x_normalise <- list()
for (j in 1:length(list[[1]])) {
  x_df <- list[[1]][[j]][,c(1,2,6)]
  x_normalise[[j]] <- rast(x_df, type = "xyz")
}

raster_SQI <- do.call(merge, x_normalise)
crs(raster_SQI) <- "EPSG:32638"
terra::writeRaster(raster_SQI, file.path(save_dir, "SQI/maps/SQI.tif"), overwrite = TRUE)
plot(raster_SQI)