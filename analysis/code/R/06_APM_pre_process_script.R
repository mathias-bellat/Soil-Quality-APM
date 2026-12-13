####################################################################
# This script is for pre-process of APM models                     #
#                                                                  #                                                   
# Author: Mathias Bellat                                           #
# Affiliation : Tubingen University                                #
# Creation date : 17/01/2025                                       #
# E-mail: mathias.archaeology@gmail.com                            #
####################################################################

# 0 Environment setup ##########################################################

# 0.1 Prepare environment ======================================================

# Folder check
getwd()

# Set folder direction
save_dir <- file.path(getwd(),"/analysis/data/derived_data/")
setwd(dir="./analysis/data/raw_data")

# Clean up workspace
rm(list=setdiff(ls(), "save_dir"))

# 0.2 Install packages =========================================================

install.packages("pacman")        
#Install and load the "pacman" package (allow easier download of packages)
library(pacman)
pacman::p_load(terra, cli, sf, doParallel, exactextractr, foreach, mapview, yardstick, dplyr, ggplot2, patchwork, 
               viridis, caret, MLmetrics, readr, corrplot)

# 0.3 Show session infos =======================================================

sessionInfo()

# 01 Prepare the tiles and rasters #############################################

# 1.1 Import all predictors ====================================================

# Rasterised distance
distance_rast <- rast(list.files("./03 - APM/covariates/distance/", 
                              pattern = "\\.tif$", full.names = TRUE, recursive = TRUE))

# Rasterised maps and DEM derivated
diverse_rast <- rast(c("./covariates_raw/Geology.tif", "./covariates_raw/Geomorphology.tif", "./covariates_raw/Geohydrology.tif", 
                       "./covariates_raw/NDVI.tif", "./covariates_raw/NDWI.tif", "./covariates_raw/TWI.tif" , "./covariates_raw/DEM_smooth.tif", 
                       "./covariates_raw/MRVBF.tif", "./covariates_raw/Aspect.tif", "./covariates_raw/Slope.tif", "./covariates_raw/TPI.tif" ))

# Soil indexes
soil <- rast(c(file.path(save_dir,"01 - Soil Indexes/Iprod/maps/Iprod_actual.tif"), file.path(save_dir,"01 - Soil Indexes/Iprod/maps/Iprod_potential.tif"), 
               file.path(save_dir,"01 - Soil Indexes/SQI/maps/SQI.tif")))

# Oak suitability
oak <- rast(file.path(save_dir,"02 - Oak suitability/Oak_map.tif"))

# Soil depth
depth <- rast("./01 - Soil Indexes/Iprod/Prediction_depth.tif")


# 1.2 Import each period predictors ============================================

periods <- c("EBA", "MBA", "LBA", "IA")

cli_progress_bar(
format = "Running predictors {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
total = length(periods), clear = FALSE)

for (era in periods) {
palaeosol <- rast(file.path(save_dir,paste0("01 - Soil Indexes/Palaeosol/maps/Palaeosol_",era, ".tif")))
palaeosol <- palaeosol[[1]] # Select final prediction layer only

climate <- rast(c(paste0("./01 - Soil Indexes/Palaeosol/CHELSA_PAST/",era,"/bio01.tif"),paste0("./01 - Soil Indexes/Palaeosol/CHELSA_PAST/",era,"/bio12.tif")))

r <- c(distance_rast, diverse_rast, soil, oak, depth, palaeosol, climate)

names(r) <- c("Road_dis", "Water_dis", "Geology", "Geomorphology", "Geohydrology", "NDVI", "NDWI", "TWI", "DEM",
              "MRVBF", "Aspect", "Slope", "TPI", "Iprod_actual", "Iprod_potential", "SQI",  "Oak_suitability", "Soil_depth", paste0("Palaeosol_",era),
              paste0("Temp_",era), paste0("Prec_",era))

r[[3:5]] <- as.factor(r[[3:5]])
r[[17]] <- as.factor(r[[17]])

writeRaster(r, filename = paste0("./03 - APM/covariates/predictors_",era,".tif"), overwrite=T)
  cli_progress_update()
}
cli_progress_done()

rm(list=setdiff(ls(), c("save_dir", "periods")))

# 1.3 Convert into tiles =======================================================

EBA_predictors <- rast("./03 - APM/covariates/predictors_EBA.tif")
MBA_predictors <- rast("./03 - APM/covariates/predictors_MBA.tif")
LBA_predictors <- rast("./03 - APM/covariates/predictors_LBA.tif")
IA_predictors <- rast("./03 - APM/covariates/predictors_IA.tif")

hex_grid <- st_make_grid(
  st_as_sf(as.polygons(ext(EBA_predictors))),
  cellsize = 100,
  square = FALSE
)

hex_grid <- st_sf(id = 1:length(hex_grid), geometry = hex_grid, crs = crs(EBA_predictors))
st_write(hex_grid, "./shapefiles/Hex_grid.gpkg", layer = "Grid_100")

# Set the discrete and continuous raster
type <- as.factor(c("cont", "cont", "disc", "disc", "disc", "cont", "cont", "cont", "cont", "cont", 
                    "cont", "cont", "cont", "cont", "cont", "cont", "disc", "cont", "disc", "cont", 
                    "cont", "disc", "cont", "cont", "disc", "cont", "cont", "disc", "cont", "cont"))

r <- c(EBA_predictors, MBA_predictors[[19:21]], LBA_predictors[[19:21]], IA_predictors[[19:21]])
hex_sf <- hex_grid

cl <- makeCluster(4)
registerDoParallel(cl)

cli_progress_bar(
  format = "Processing layer {.val {i}}: {.val {layer_name}} {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(type), 
  clear = FALSE
)
  
for(i in 1:length(type)){
    layer_name <- names(r)[i]
    layer_type <- type[i]
    if (layer_type == "cont") {
      hex_sf[[layer_name]] <- exact_extract(r[[i]], hex_sf, "mean")
    } else if (layer_type == "disc") {
      hex_sf[[layer_name]] <- exact_extract(r[[i]], hex_sf, "mode")
    }
    cli_progress_update()
}
cli_progress_done()
stopCluster(cl)

st_write(hex_sf, "./shapefiles/Hex_grid.gpkg", layer = "Covariates", overwrite = TRUE, append = FALSE)

# 1.4 Validation of the transformation  ========================================

cent_sf <- st_centroid(hex_grid)

cli_progress_bar(
  format = "Processing centroid {.val {i}}: {.val {layer_name}} {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(type), 
  clear = FALSE
)

for(i in 1:length(type)){
  layer_name <- names(r)[i]
  layer_type <- type[i]
  if (layer_type == "cont") {
    cent_sf[[layer_name]] <- extract(r[[i]], vect(cent_sf), method = "bilinear")[,2]
  } else if (layer_type == "disc") {
    cent_sf[[layer_name]] <- extract(r[[i]], vect(cent_sf), method = "near")[,2]
  }
  cli_progress_update()
}
cli_progress_done()

metrics <- data.frame(Layer = "", Type = "", RMSE = 0, MAE = 0, RSQ = 0, F1 = 0, Accuracy = 0)
summaries <- data.frame(Layer = "", Type = "", Min. = 0, `1st Qu.` = 0, Median = 0, Mean = 0, `3rd Qu.` = 0, Max. = 0)
hex_val <- hex_grid

cli_progress_bar(
  format = "Processing validation {.val {i}}: {.val {layer_name}} {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(type), 
  clear = FALSE
)

for(i in 1:length(type)){
  layer_name <- names(r)[i]
  layer_type <- type[i]
  if (layer_type == "cont") {
    comparison_table <- tibble(
      hex_mean = hex_sf[[layer_name]],
      cent_bilinear = cent_sf[[layer_name]]
    )
    comparison_table$id <- seq(1, nrow(comparison_table))
    comparison_table[comparison_table[,2] == "NaN", 2] <- NA
    comparison_data <- na.omit(comparison_table)
    values <- metric_set(rmse, mae, rsq)(comparison_data, hex_mean, cent_bilinear)
    metrics[i,] <- data.frame(Layer = layer_name, Type = layer_type, RMSE = round(values[[1,3]], digit = 3), MAE = round(values[[2,3]], digit = 3), 
    RSQ = round(values[[3,3]], digit = 3), NA, NA)
    
    comparison_data$difference <- comparison_data$hex_mean - comparison_data$cent_bilinear
    comparison_data$abs_difference <- abs(comparison_data$difference)
    comparison_data$relative_diff_pct <- (comparison_data$difference / comparison_data$cent_bilinear) * 100

    set.seed(1070)
    plot_data <- comparison_data[sample(nrow(comparison_data), min(10000, nrow(comparison_data))),]
    
    gg1 <- ggplot(plot_data, aes(x = cent_bilinear, y = hex_mean)) +
      geom_point(alpha = 0.6) +
      geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed") +
      geom_smooth(method = "lm", color = "blue") +
      labs(x = "Centroid extraction (bilinear)", 
           y = "Hexagon mean",
           title = paste0("D) Correlation between raster and hexagon for ", layer_name)) +
      theme_classic()
    
    ggsave(file.path(save_dir,paste0("03 - APM/pre-process/Hexagon_raster_correlation_for_",layer_name, ".png")), gg1, width = 6, height = 6)
    ggsave(file.path(save_dir,paste0("03 - APM/pre-process/Hexagon_raster_correlation_for_",layer_name, ".pdf")), gg1, width = 6, height = 6)
    
    r_df <- as.data.frame(r[[i]])
    r_df$Type <- "Raster"
    hex_df <- as.data.frame(comparison_data$hex_mean)
    hex_df$type <- "Hexagon"
    colnames(hex_df) <- c(layer_name, "Type")
    data_df <- rbind(r_df, hex_df)
    colnames(data_df) <- c("Value", "Type")
    
    gg2 <- ggplot(data_df, aes(x = Type, y = Value, fill = Type)) +
      geom_violin() +
      scale_fill_viridis(discrete = TRUE) +
      geom_boxplot(fill="white", width=.1, size=0.1) +
      xlab("Type") +
      ylab(paste0(layer_name)) +
      theme_minimal() +
      theme(legend.position="none")
    
    ggsave(file.path(save_dir,paste0("03 - APM/pre-process/Hexagon_raster_distribution_for_",layer_name, ".png")), gg2, width = 5, height = 6)
    ggsave(file.path(save_dir,paste0("03 - APM/pre-process/Hexagon_raster_distribution_for_",layer_name, ".pdf")), gg2, width = 5, height = 6)
    
    x <- summary(comparison_data[[1]])
    n <- nrow(summaries)+1
    summaries[n,] <- data.frame(Layer = layer_name, Type = "Hexagon", Min. = round(x[[1]], digit = 3), `1st Qu.` = round(x[[2]], digit = 3), 
                                Median = round(x[[3]], digit = 3), Mean = round(x[[4]], digit = 3), `3rd Qu.` = round(x[[5]], digit = 3), Max. = round(x[[6]], digit = 3))
    
    x <- summary(r_df[,1])
    n <- nrow(summaries)+1
    summaries[n,] <- data.frame(Layer = layer_name, Type = "Raster", Min. = round(x[[1]], digit = 3), `1st Qu.` = round(x[[2]], digit = 3), 
                                Median = round(x[[3]], digit = 3), Mean = round(x[[4]], digit = 3), `3rd Qu.` = round(x[[5]], digit = 3), Max. = round(x[[6]], digit = 3))
    
    colnames(comparison_data) <- c("hex_mean", paste0(layer_name,"_centroid"), "id", paste0(layer_name,"_difference"), 
                                   paste0(layer_name,"_abs_diff"), paste0(layer_name,"_realtive_diff"))
    x <- merge(comparison_table[,-c(1:2)], comparison_data[,-1], by = "id", all = TRUE)
    hex_val <- cbind(hex_val, x[,c(2:5)]) 
    
  } else if (layer_type == "disc") {
    comparison_table <- tibble(
      hex_mean = hex_sf[[layer_name]],
      cent_bilinear = cent_sf[[layer_name]]
    ) 
    comparison_table$id <- seq(1, nrow(comparison_table))
    comparison_data <- as.data.frame(comparison_table)
    comparison_data[comparison_data[,2] == "NaN", 2] <- NA
    comparison_data <- na.omit(comparison_data)
    comparison_data[,1] <- as.factor(comparison_data[,1])
    comparison_data[,2] <- as.factor(comparison_data[,2])
    
    F1 <- F1_Score(comparison_data[,1], comparison_data[,2])
    accuracy <- sum(comparison_data[,1] == comparison_data[,2]) / nrow(comparison_data)
    metrics[i,] <- data.frame(Layer = layer_name, Type = layer_type, NA , NA, NA, F1 = round(F1, digit = 3), Accuracy = round(accuracy, digit = 3))
    
    cm <- conf_mat(comparison_data, cent_bilinear, hex_mean)
    gg1 <- autoplot(cm, type = "heatmap") +
      scale_fill_gradient(low = "white", high = "steelblue")+
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(title = paste0("Confusion Matrix for ", layer_name),
           x = "Centroïd",
           y = "Hexagon mean",
           fill = "Count")
    
    ggsave(file.path(save_dir,paste0("03 - APM/pre-process/Hexagon_raster_matrix_for_",layer_name, ".png")), gg1, width = 6, height = 6)
    ggsave(file.path(save_dir,paste0("03 - APM/pre-process/Hexagon_raster_matrix_for_",layer_name, ".pdf")), gg1, width = 6, height = 6)
    
    r_df <- as.data.frame(r[[i]])
    r_df$Type <- "Raster"
    hex_df <- as.data.frame(comparison_data$hex_mean)
    hex_df$type <- "Hexagon"
    colnames(hex_df) <- c(layer_name, "Type")
    data_df <- rbind(r_df, hex_df)
    colnames(data_df) <- c("Value", "Type")
    
    levels <- levels(factor(data_df[,1]))
    viridis_colors <- viridis(length(levels), option = "D")
    
    gg2 <- ggplot(data_df, aes(x = Type, fill = Value)) +
      geom_bar(position = "fill", width = 0.7) +
      scale_fill_manual(values = setNames(viridis_colors, levels), drop = FALSE) +
      ggtitle(paste0("Distribution for ", layer_name)) +
      xlab("Type") +
      ylab("Proportion") +
      theme_minimal() +
      theme(legend.position = "right") 
    
    ggsave(file.path(save_dir,paste0("03 - APM/pre-process/Hexagon_raster_distribution_class_for_",layer_name, ".png")), gg2, width = 5, height = 7)
    ggsave(file.path(save_dir,paste0("03 - APM/pre-process/Hexagon_raster_distribution_class_for_",layer_name, ".pdf")), gg2, width = 5, height = 7)
    
    colnames(comparison_data) <- c("hex_mean", paste0(layer_name,"_centroid"), "id")
    name <- colnames(comparison_data[2])
    x <- merge(comparison_table[,-c(1:2)], comparison_data[,-1], by = "id", all = TRUE)
    hex_val <- cbind(hex_val, setNames(data.frame(x[[name]]), name))
  }
  cli_progress_update()
}
cli_progress_done() 

summaries <- summaries[-1,]
write.table(summaries, file.path(save_dir,"03 - APM/pre-process/Summary_stats_cells.txt"))
write.table(metrics, file.path(save_dir,"03 - APM/pre-process/Hexagon_transformation_results.txt"))
st_write(hex_val, "./shapefiles/Hex_grid.gpkg", layer = "Validation", overwrite = TRUE)
 
rm(list=setdiff(ls(), c("save_dir", "periods")))

# 02 Compute basic statistics ##################################################
# This part will not be computable by non-reviewer or people without the data set
# 2.1 Import files =============================================================

area <- st_read("./shapefiles/Borders.gpkg", layer = "Survey_zones_merged") 
sites_surface <- st_read("./shapefiles/Sites.gpkg", layer = "Sites_polygons")
sites <- st_read("./shapefiles/Sites.gpkg", layer = "EHAS_sites")
survey_tracks <- st_read("./shapefiles/Sites.gpkg", layer = "Survey_tracks")

# 2.2 Compute reoccupation stats ===============================================
# Site from a period reusing located on the location of the previous period site

reoccupation <- data.frame(EBA = 0, MBA = 0, LBA = 0, IA = 0)

reoccupation[1,] <- c(sum(sites_surface$EBA == 1), sum(sites_surface$MBA == 1), 
                      sum(sites_surface$LBA == 1), sum(sites_surface$IA == 1))

reoccupation[2,] <- c(round(sum(st_area(sites_surface[sites_surface$EBA == 1,])))/10000, round(sum(st_area(sites_surface[sites_surface$MBA == 1,])))/10000, 
                      round(sum(st_area(sites_surface[sites_surface$LBA == 1,])))/10000, round(sum(st_area(sites_surface[sites_surface$IA == 1,])))/10000)

# Percent of reoccupation from previous surface 
reoccupation[3,1] <- round(sum(st_area(sites_surface[sites_surface$NN == 1 & sites_surface$EBA == 1,]))/sum(st_area(sites_surface[sites_surface$NN == 1,]))*100, digit = 2)
reoccupation[3,2] <- round(sum(st_area(sites_surface[sites_surface$EBA == 1 & sites_surface$MBA == 1,]))/sum(st_area(sites_surface[sites_surface$EBA == 1,]))*100, digit = 2)
reoccupation[3,3] <- round(sum(st_area(sites_surface[sites_surface$MBA == 1 & sites_surface$LBA == 1,]))/sum(st_area(sites_surface[sites_surface$MBA == 1,]))*100, digit = 2)
reoccupation[3,4] <- round(sum(st_area(sites_surface[sites_surface$LBA == 1 & sites_surface$IA == 1,]))/sum(st_area(sites_surface[sites_surface$LBA == 1,]))*100, digit = 2)

# Percent of reoccupation from previous site in number
reoccupation[4,1] <- round(sum(sites$NN == 1 & sites$EBA == 1)/sum(sites$NN == 1)*100, digit = 2)
reoccupation[4,2] <- round(sum(sites$EBA == 1 & sites$MBA == 1) / sum(sites$EBA == 1)*100, digit = 2)
reoccupation[4,3] <- round(sum(sites$MBA == 1 & sites$LBA == 1) / sum(sites$MBA == 1)*100, digit = 2)
reoccupation[4,4] <- round(sum(sites$LBA == 1 & sites$IA == 1) / sum(sites$LBA == 1)*100, digit = 2)

# Percent of re-use surface 
reoccupation[5,1] <- round(sum(st_area(sites_surface[sites_surface$NN == 1 & sites_surface$EBA == 1,]))/sum(st_area(sites_surface[sites_surface$EBA == 1,]))*100, digit = 2)
reoccupation[5,2] <- round(sum(st_area(sites_surface[sites_surface$EBA == 1 & sites_surface$MBA == 1,]))/sum(st_area(sites_surface[sites_surface$MBA == 1,]))*100, digit = 2)
reoccupation[5,3] <- round(sum(st_area(sites_surface[sites_surface$MBA == 1 & sites_surface$LBA == 1,]))/sum(st_area(sites_surface[sites_surface$LBA == 1,]))*100, digit = 2)
reoccupation[5,4] <- round(sum(st_area(sites_surface[sites_surface$LBA == 1 & sites_surface$IA == 1,]))/sum(st_area(sites_surface[sites_surface$IA == 1,]))*100, digit = 2)

# Percent of re-use site in number
reoccupation[6,1] <- round(sum(sites$NN == 1 & sites$EBA == 1)/sum(sites$EBA == 1)*100, digit = 2)
reoccupation[6,2] <- round(sum(sites$EBA == 1 & sites$MBA == 1) / sum(sites$MBA == 1)*100, digit = 2)
reoccupation[6,3] <- round(sum(sites$MBA == 1 & sites$LBA == 1) / sum(sites$LBA == 1)*100, digit = 2)
reoccupation[6,4] <- round(sum(sites$LBA == 1 & sites$IA == 1) / sum(sites$IA == 1)*100, digit = 2)

row.names(reoccupation) <- c("Number of sites", "Surface of sites (ha)",  "Surface of sites (%) from previous era re-occupied", 
                             "Number of sites (%) from previous era re-occupied", "Surface of sites (%) based on previous site", 
                             "Number of sites (%) based on previous site")
reoccupation

# Percent of occupation surface
occupation_area <- round(sum(st_area(sites_surface$geom))/sum(st_area(area$geom))*100, digit = 3)
occupation_survey <- round(sum(st_area(sites_surface$geom))/sum(st_area(survey_tracks$geom))*100, digit = 3)

occupation <- data.frame(Occupation_area = occupation_area, Occupation_survey = occupation_survey)

occupation

write.table(reoccupation, file.path(save_dir,"03 - APM/pre-process/Reoccupation_stats.csv"))
write.table(occupation, file.path(save_dir,"03 - APM/pre-process/Occupation_stats.csv"))

mapview(survey_tracks, layer.name = "Intensive survey tracks", alpha = 0.5) +
mapview(sites_surface, layer.name = "Sites surface", col.regions = "lightgreen", alpha = 0.7) + 
mapview(sites, layer.name = "Sites points", col.regions = "red", cex = 2) 

# 03 Compute negative site points ##############################################

# 3.1 Import the data ==========================================================
real_absence_points <- st_read("./shapefiles/Soils.gpkg", layer = "soil_classification") 

# 3.2 Create a intersection of absence points in a buffer of 500 m around site polygons 
negative_buffer <- st_buffer(sites_surface, dist = 500)
buffer_union <- st_union(negative_buffer)
points_outside_buffer <- real_absence_points[!st_intersects(real_absence_points, buffer_union, sparse = FALSE), ]


# 3.2 Plot the negative data ===================================================
#EBA
ggplot() + 
  geom_sf(data= sites[sites$EB == TRUE,], aes(color = "Sites EBA"), size=1)+
  geom_sf(data= points_outside_buffer, aes(color = "True absences"), size=1)+
  ggtitle("Sampling point for EBA") +
  geom_sf(data = area, fill = "grey", color = "black", alpha = 0.5)+
  scale_color_manual(values = c("Sites EB" = "green", "True absences" = "red"),
                     name = "Samples") +
  theme_minimal()

#MBA
ggplot() + 
  geom_sf(data= sites[sites$MB == TRUE,], aes(color = "Sites MBA"), size=1)+
  geom_sf(data= points_outside_buffer, aes(color = "True absences"), size=1)+
  ggtitle("Sampling point for MBA") +
  geom_sf(data = area, fill = "grey", color = "black", alpha = 0.5) +
  scale_color_manual(values = c("Sites MBA" = "green", "True absences" = "red"),
                     name = "Samples") +
  theme_minimal()

#LBA
ggplot() + 
  geom_sf(data= sites[sites$LB == TRUE,], aes(color = "Sites LBA"), size=1)+
  geom_sf(data= points_outside_buffer, aes(color = "True absences"), size=1)+
  ggtitle("Sampling point for LBA") +
  geom_sf(data = area, fill = "grey", color = "black", alpha = 0.5) +
  scale_color_manual(values = c("Sites LB" = "green", "True absences" = "red"),
                     name = "Samples") +
  theme_minimal()

#IA
ggplot() + 
  geom_sf(data= sites[sites$IA == TRUE,], aes(color = "Sites IA"), size=1)+
  geom_sf(data= points_outside_buffer, aes(color = "True absences"), size=1)+
  ggtitle("Sampling point for IA") +
  geom_sf(data = area, fill = "grey", color = "black", alpha = 0.5) +
  scale_color_manual(values = c("Sites IA" = "green", "True absences" = "red"),
                     name = "Samples") +
  theme_minimal()


# 3.3 Export the data ==========================================================

st_negative <- st_drop_geometry(points_outside_buffer)
st_negative <- st_negative[,-c(3:5)]
write_delim(st_negative, file.path(save_dir,"03 - APM/inputs/Negative_sites.csv"), delim = ";")

# 04 Extract variables #########################################################

# 4.1 Extract variables for positive sites =====================================

cov <- st_read("./shapefiles/Hex_grid.gpkg", layer = "Covariates")

# Replace the missing aspect value by 0
cov$Aspect[is.na(cov$Aspect)]  <- 0
cov <- na.omit(cov)
sites_with_cov <- st_join(sites, cov)

# Check if any missing value
sum(is.na(sites_with_cov) == TRUE)

cov_sites <- list()

for (era in periods) {
  cov_name <- c(paste0("Temp_",era), paste0("Prec_",era), paste0("Palaeosol_",era) )
  df_cov <- st_drop_geometry(sites_with_cov)
  df_cov <- df_cov[df_cov[era] == TRUE,]
  cov_sites[[era]] <- df_cov[,c(3,4,15:32)]
  cov_era <-  df_cov[cov_name]
  colnames(cov_era) <- c("Temp", "Prec", "Palaeosol")
  cov_sites[[era]] <- cbind(cov_sites[[era]], cov_era)
  cov_sites[[era]]$Oak_suitability <- as.factor(cov_sites[[era]]$Oak_suitability)
  cov_sites[[era]]$Geomorphology <- as.factor(cov_sites[[era]]$Geomorphology)
  cov_sites[[era]]$Geology <- as.factor(cov_sites[[era]]$Geology)
  cov_sites[[era]]$Geohydrology <- as.factor(cov_sites[[era]]$Geohydrology)
  cov_sites[[era]]$Palaeosol <- as.factor(cov_sites[[era]]$Palaeosol)
  write_delim(cov_sites[[era]], file.path(save_dir, paste0("03 - APM/inputs/",era,"_sites_cov.csv")), delim = ";")
}


# 4.2 Extract variables for negative sites =====================================

# Check if any missding value
absence_with_cov <- st_join(points_outside_buffer, cov)
sum(is.na(absence_with_cov) == TRUE)

cov_absence <- list()

for (era in periods) {
  cov_name <- c(paste0("Temp_",era), paste0("Prec_",era), paste0("Palaeosol_",era) )
  df_cov <- st_drop_geometry(absence_with_cov)
  cov_absence[[era]] <- df_cov[,c(1,2,7:24)]
  cov_era <-  df_cov[cov_name]
  colnames(cov_era) <- c("Temp", "Prec", "Palaeosol")
  cov_absence[[era]] <- cbind(cov_absence[[era]], cov_era)
  cov_absence[[era]]$Oak_suitability <- as.factor(cov_absence[[era]]$Oak_suitability)
  cov_absence[[era]]$Geomorphology <- as.factor(cov_absence[[era]]$Geomorphology)
  cov_absence[[era]]$Geology <- as.factor(cov_absence[[era]]$Geology)
  cov_absence[[era]]$Geohydrology <- as.factor(cov_absence[[era]]$Geohydrology)
  cov_absence[[era]]$Palaeosol <- as.factor(cov_absence[[era]]$Palaeosol)
  write_delim(cov_absence[[era]], file.path(save_dir, paste0("03 - APM/inputs/",era,"_absence_cov.csv")), delim = ";")
}

# 4.3 Save the data ============================================================

save(cov_sites, cov_absence, file = file.path(save_dir, "03 - APM/save/Pre-process.RData"))
rm(list=setdiff(ls(), c("save_dir", "periods")))

# 05 Visualisations ############################################################
load(file = file.path(save_dir, "03 - APM/save/Pre-process.RData"))

# 5.1 Correlation for Maxent (positive only) ===================================

for (era in periods) {  
  pdf(file.path(save_dir, paste0("03 - APM/pre-process/Correlation_Maxent_", era, ".pdf")),    # File name
      width = 10, height = 10,  # Width and height in inches
      bg = "white",          # Background color
      colormodel = "cmyk")   # Color model 
  
  # Correlation of the data (removed discrete variables)
  corrplot(cor(cov_sites[[era]][,-c(1:2,5:7,19,23)]),  method = "color", col = viridis(200), 
           type = "upper", 
           addCoef.col = "black", # Add coefficient of correlation
           tl.col = "black", tl.srt = 45, # Text label color and rotation
           number.cex = 0.7, # Size of the text labels
           cl.cex = 0.7) # Size of the color legend text
  
  dev.off()
}


# 5.2 Correlation for others (positives and negatives) =========================

cov_full <- list()

for (era in periods) {
  cov_full[[era]] <- rbind(cov_sites[[era]],cov_absence[[era]])
  pdf(file.path(save_dir, paste0("03 - APM/pre-process/Correlation_full_", era, ".pdf")),    # File name
      width = 10, height = 10,  # Width and height in inches
      bg = "white",          # Background color
      colormodel = "cmyk")   # Color model 
    
  # Correlation of the data (removed discrete variables)
  corrplot(cor(cov_full[[era]][,-c(1:2,5:7,19,23)]),  method = "color", col = viridis(200), 
            type = "upper", 
           addCoef.col = "black", # Add coefficient of correlation
            tl.col = "black", tl.srt = 45, # Text label color and rotation
            number.cex = 0.7, # Size of the text labels
            cl.cex = 0.7) # Size of the color legend text
    
  dev.off()
}  
    