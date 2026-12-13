####################################################################
# This script is for APM with RF and GBM models                    #
#                                                                  #                                                   
# Author: Mathias Bellat Edward Leland                             #
# Affiliation : Tubingen University                                #
# Creation date : 17/01/2025                                       #
# E-mail: mathias.bellat@uni-tuebingen.de                          #
####################################################################


# 0 Environment setup ##########################################################

# 0.1 Prepare environment ======================================================

# Folder check
getwd()

# Set folder direction
save_dir <- file.path(getwd(),"/analysis/data/derived_data/03 - APM")
setwd(dir="./analysis/data/")

# Clean up workspace
rm(list=setdiff(ls(), "save_dir"))

# 0.2 Install packages =========================================================

install.packages("pacman")        
#Install and load the "pacman" package (allow easier download of packages)
library(pacman)
pacman::p_load(sf, ggplot2, cli, mapview, readr, usdm, corrplot, doParallel, SDMtune, zeallot, dismo, rJava, patchwork, 
               terra, grid, gridExtra, rasterVis)

# 0.3 Show session infos =======================================================

sessionInfo()

# 01 Import data sets ##########################################################
load(file.path(save_dir,"save/Pre-process.RData"))
periods <- c("EBA","MBA","LBA","IA")

# 01.1 Create the pseudo-absence points ========================================
area <- st_read("./raw_data/shapefiles/Borders.gpkg", layer = "Survey_zones_merged") 
sites_surface <- st_read("./raw_data/shapefiles/Sites.gpkg", layer = "Sites_polygons")

PA_Maxent <- list()

for (era in periods) {
  sites_buffer <- st_buffer(sites_surface[sites_surface[[era]] == 1,], dist = 500)
  buffer_union <- st_union(sites_buffer)
  mask<- st_difference(area, buffer_union)
  
  set.seed(1070)
  pa.1 <- st_sample(mask, size = 10000, type = "hexagonal")
  pa.1_sf <- st_as_sf(pa.1)
  coords <- st_coordinates(pa.1_sf$x)
  PA.1 <- as.data.frame(coords)
  
  set.seed(2070)
  pa.2 <- st_sample(mask, size = 10000, type = "hexagonal")
  pa.2_sf <- st_as_sf(pa.2)
  coords <- st_coordinates(pa.2_sf$x)
  PA.2 <- as.data.frame(coords)
  
  PA_Maxent[[era]] <- list("PA.1" = PA.1,
                              "PA.2" = PA.2)
  
}

# 01.2 Plot the absence and presences ==========================================

for (era in periods) {
presence <- as.data.frame(cov_sites[era])
colnames(presence) <- names(cov_sites[[era]])
absence.1 <- as.data.frame(PA_Maxent[[era]]$PA.1)
absence.2 <- as.data.frame(PA_Maxent[[era]]$PA.2)

# Extract response variable and coordinates for training data

presence_sf <- st_as_sf(presence, coords = c("X", "Y"), crs = 32638) 
absence.1_sf <- st_as_sf(absence.1, coords = c("X", "Y"), crs = 32638)
absence.2_sf <- st_as_sf(absence.2, coords = c("X", "Y"), crs = 32638) 

mapview(presence_sf, layer.name = paste0("Sites ", era), col.regions = "lightgreen", cex = 5) + 
mapview(absence.1_sf, layer.name = paste0("Sites absence 1 ", era), col.regions = "red", cex = 2) +
mapview(absence.2_sf, layer.name = paste0("Sites absence 2 ", era), col.regions = "orange", cex = 2)
}
  
# 01.3 Extract pseudo-absence covariates =======================================
cov <- st_read("./raw_data/shapefiles/Hex_grid.gpkg", layer = "Covariates")

# Replace the missing aspect value by 0
cov$Aspect[is.na(cov$Aspect)]  <- 0
cov <- na.omit(cov)

# Check if any missing value
sum(is.na(cov) == TRUE)

cov_pa <- list()

cli_progress_bar(
  format = "Processing pa cov {.val {era}} {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(periods), 
  clear = FALSE
)

for (era in periods) {
  cov_name <- c(paste0("Temp_",era), paste0("Prec_",era), paste0("Palaeosol_",era))
  PA <- list()
  
  for (i in 1:2) {
    pa_sf <- st_as_sf(PA_Maxent[[era]][[i]], coords = c("X", "Y"), crs = 32638)
    pa_cov <- st_join(pa_sf, cov)
    df_cov <- st_drop_geometry(pa_cov)
    PA[[i]] <- df_cov[,c(2:19)]
    cov_era <-  df_cov[cov_name]
    colnames(cov_era) <- c("Temp", "Prec", "Palaeosol")
    PA[[i]] <- cbind(PA[[i]], cov_era)
    PA[[i]]$Oak_suitability <- as.factor(PA[[i]]$Oak_suitability)
    PA[[i]]$Geomorphology <- as.factor(PA[[i]]$Geomorphology)
    PA[[i]]$Geology <- as.factor(PA[[i]]$Geology)
    PA[[i]]$Geohydrology <- as.factor(PA[[i]]$Geohydrology)
    PA[[i]]$Palaeosol <- as.factor(PA[[i]]$Palaeosol)
  }
  pa.1 <- cbind(PA_Maxent[[era]][[1]], PA[[1]])
  pa.2 <- cbind(PA_Maxent[[era]][[2]], PA[[2]])
  pa.1$pa <- 1
  pa.2$pa <- 2
  df_pa <- rbind(pa.1, pa.2)
  write_delim(df_pa, file.path(save_dir,paste0("inputs/PA_cov_",era,".csv")), delim = ";")
  
  cov_pa[[era]] <- list("PA.1" = PA[[1]],
                        "PA.2" = PA[[2]])
  
  cli_progress_update()
  
}
cli_progress_done()

save(cov_sites, cov_absence, cov_pa, PA_Maxent, file = file.path(save_dir,"save/PA_APM.RData"))

rm(list=setdiff(ls(), c("save_dir", "periods")))

# 02 Feature selection #########################################################

# 02.1 Realise the VIF =========================================================

load(file.path(save_dir,"save/PA_APM.RData"))

for (era in periods) {
  presence <- cov_sites[[era]]
  presence <- presence[,-c(1:2)]
  absence <- cov_absence[[era]]
  absence <- absence[,-c(1:2)]
  PA.1 <- cov_pa[[era]]$PA.1
  PA.2 <- cov_pa[[era]]$PA.2
  points <- rbind(presence, PA.1, PA.2, absence)
  
  vif <- vifcor(points[,-c(3:6,17,21)], th=0.8)
  print(vif)
  cat("Excluded variables for", era,":", vif@excluded)
  vif_df <- as.data.frame(vif@results)
  vif_plot <- ggplot(vif_df, aes(x = reorder(Variables, VIF), y = VIF)) +
    geom_bar(stat = "identity", fill = "lightblue") +
    coord_flip() +
    theme_minimal() +
    labs(title = paste0("VIF values for ", era, " period"), x = "Variables", y = "VIF") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  vif_plot
  
  ggsave(file.path(save_dir, paste0("pre-process/VIF_",era,".png")), vif_plot, width = 12, height = 8)
  ggsave(file.path(save_dir, paste0("pre-process/VIF_",era,".pdf")), vif_plot, width = 12, height = 8)
  
  write.table(vif_df, file.path(save_dir, paste0("pre-process/vif_results_",era,".txt")))
}

# 02.2 Human validation =========================================================

# Through the process DEM, Past_Temp and Iprod actual always came
# We removed Soil_depth and DEM

variables <- c(colnames(points[,-c(9,18)]))

write.table(variables, file.path(save_dir, "pre-process/vif_selection.txt"))

rm(list=setdiff(ls(), c("save_dir", "periods", "variables")))

# 03 Maxent modelling ##########################################################

# 03.1 Prepare the data ========================================================
load(file.path(save_dir,"save/PA_APM.RData"))
seeds <- c(1070,2707)

area <- st_read("./raw_data/shapefiles/Borders.gpkg", layer = "Survey_zones_merged")

# 03.2 Format the data ========================================================

for (era in periods) {
  cl <- makeCluster(4)
  registerDoParallel(cl)
  
  Maxent_models <- list("PA.1" = NA, 
                        "PA.2" = NA)
  cli_progress_bar(
    format = "MaxEnt models {.val {i}}: {.val {era}} {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
    total = 2, 
    clear = FALSE
  )
  
  for (i in 1:2){
    nb <- seeds[i]
    ifelse(era == "IA", nb <- nb + 1000, NA)
    
    coords_all <- rbind(cov_sites[[era]][, c(1:2)], PA_Maxent[[era]][[i]])
    data_all   <- rbind(cov_sites[[era]][, variables], cov_pa[[era]][[i]][, variables])
    pa <- c(rep(1, nrow(cov_sites[[era]])), rep(0, nrow(cov_pa[[era]][[i]])))
    
    data <- new("SWD",
                   species = era,
                   coords  = coords_all,
                   data    = data_all,
                   pa      = as.numeric(pa))  
    
    # Split with 60/20/20 training validation and testing
    c(train, val, test) %<-% trainValTest(data, 
                                          val = 0.2, 
                                          test = 0.25, 
                                          only_presence = TRUE, 
                                          seed = nb)
    
    # Modify the test absence with "real-absence" data  
    test_modify <- cbind(test@coords, test@data, test@pa)
    test_modify <- test_modify[test_modify$`test@pa` == TRUE,]
    colnames(test_modify) <- c(colnames(test_modify[,-22]), "pa")
    real_absence <- cov_absence[[era]][, variables]
    real_absence <- cbind(cov_absence[[era]][, c(1:2)], real_absence)
    real_absence$pa <- 0
    test_modify <- rbind(test_modify, real_absence)
    
    test@coords <- test_modify[,1:2]
    test@data <- test_modify[,-c(1:2,22)] 
    test@pa <- test_modify[,22] 
    
    # 03.3 Train a first model and then tune with genetic algorithm ================
    
    first_model <- train("Maxent", 
                         data = train)
    
    h <- list(fc = c("l", "lq", "lh", "lqp", "lqph", "lqpht"),
              reg = seq(0.2, 5, 0.2),
              iter = c(500,1000,2000))
    
    
    genetic <- optimizeModel(first_model, 
                             hypers = h, 
                             metric = "auc", 
                             test = val, 
                             pop = 10, 
                             gen = 3,
                             keep_best = 0.4,
                             keep_random = 0.2,
                             mutation_chance = 0.4,
                             interactive = TRUE,
                             progress = TRUE,
                             seed = nb)
    
    # 03.4 Select best parameters and train final model ============================
    
    index <- which.max(genetic@results$test_AUC)
    final_model <- combineCV(genetic@models[[which.max(genetic@results$test_AUC)]])
    new_train <- genetic@models[[index]]@data 
    
    # Merge validation and training data
    merged_data <- mergeSWD(new_train,
                            val,
                            only_presence = TRUE)
    
    # Prepare 4 kfold
    folds <- randomFolds(data = merged_data, 
                         k = 4, 
                         only_presence = TRUE, 
                         seed = nb)
    
    # Final model traing
    final_model <- train("Maxent", 
                         data = merged_data, 
                         fc = final_model@model@fc , 
                         reg = final_model@model@reg,
                         folds = folds)
    
    # Save the run
    Maxent_models[[i]] <- c("data"= data, 
                            "first_model" = first_model, 
                            "genetic" = genetic, 
                            "final_model" = final_model, 
                            "train" = train, 
                            "test" = test, 
                            "val" = val, 
                            "merged_data" = merged_data)
    cli_progress_update()
  }
  save(Maxent_models, file = file.path(save_dir, paste0("save/",era,"_MaxEnt.RData")))
  cli_progress_done()
  cat("\n")
}
stopCluster(cl)  
    
# 03.5 Create a merge report ===================================================

# Load the functions
source("../code/R/report_figures/plotROC_kfold_script.R/")
source("../code/R/report_figures/modelReportCV_script.R")

for (era in periods) {
  cl <- makeCluster(4)
  registerDoParallel(cl)
  
  load(file.path(save_dir, paste0("save/",era,"_MaxEnt.RData")))
  
  for (i in 1:2) {
    modelReportCV(model = Maxent_models[[i]]$final_model,
                  folder = paste0("./derived_data/03 - APM/models/",era,"/PA.",i),
                  test = Maxent_models[[i]]$test,
                  type = "cloglog",
                  response_curves = TRUE,
                  only_presence = FALSE,
                  jk = FALSE,
                  clamp = TRUE,
                  permut = 4,
                  verbose = TRUE)
  }
}  
stopCluster(cl)  

rm(list=setdiff(ls(), c("save_dir", "periods", "variables")))

# 03.6 Check both models =======================================================

cli_progress_bar(
  format = "MaxEnt figures {.val {era}} {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(periods), 
  clear = FALSE
)
Figures <- list()

cl <- makeCluster(4)
registerDoParallel(cl)

for (era in periods) {
  load(file.path(save_dir, paste0("save/",era,"_MaxEnt.RData")))
  
  cat("Training AUC: ",era, SDMtune::auc(Maxent_models[[1]]$final_model), "\n")
  cat("Testing AUC: ",era, SDMtune::auc(Maxent_models[[1]]$final_model, test = Maxent_models[[1]]$test), "\n")
  plot(Maxent_models[[1]]$genetic, title = paste0("My experiment PA1 for ",era), interactive = TRUE)
  
  cat("Training AUC: ",era ,SDMtune::auc(Maxent_models[[2]]$final_model), "\n")
  cat("Testing AUC: ",era, SDMtune::auc(Maxent_models[[2]]$final_model, test = Maxent_models[[2]]$test), "\n")
  plot(Maxent_models[[2]]$genetic, title = paste0("My experiment PA2",era), interactive = TRUE)
  
  # Select your model
  ifelse(SDMtune::auc(Maxent_models[[1]]$final_model) > SDMtune::auc(Maxent_models[[2]]$final_model), x <- 1, x <- 2)
  model <- Maxent_models[[x]]$final_model
  test <- Maxent_models[[x]]$test

  # 03.7 Explore the results ===================================================
  # Change variables names for plots
  
  patterns  <- colnames(model@data@data)
  replacers <- c("Distance to road", "Distance to water", colnames(model@data@data)[3:12], "Iprod actual", "Iprod potential", "SQI", 
                 "Oak sutability", "Past temperatures", "Past precipitations", "Palaeosol")
  
  # Jacknife with all variables
  jK <- doJk(model,
             metric = "auc",
             with_only = TRUE,
             test = test)
  
  jKtrain <- plotJk(jK, type = c("train"))
  jKtrain$data$Variable <- as.factor(replacers)
  
  jKtest <- plotJk(jK, type = c("test"))
  jKtest$data$Variable <- as.factor(replacers)
  
  combined_plot <- jKtrain + jKtest +
    plot_layout(guides = "collect")
  
  combined_plot <- combined_plot +
    plot_annotation(title = paste0("Jackknife Plot - AUC for ",era, " (Train vs Test)"),
                    theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold")))
  
  print(combined_plot)
  
  ggsave(file.path(save_dir, paste0("models/",era,"/jK_",era,".png")), combined_plot, width = 12, height = 5)
  ggsave(file.path(save_dir, paste0("models/",era,"/jK_",era,".pdf")), combined_plot, width = 12, height = 5)
  
  
  # AUC for export
  source("../code/R/report_figures/plotROC_kfold_script.R")
  ROC <- plotROC_kfold(model, test = test, show_folds = TRUE)
  ggsave(file.path(save_dir, paste0("models/",era,"/AUC_",era,".png")), ROC , width = 6, height = 6)
  ggsave(file.path(save_dir, paste0("models/",era,"/AUC_",era,".pdf")), ROC , width = 6, height = 6)
  
  # Var importance
  var <- varImp(model, permut = 10)
  for (i in seq_along(patterns)) {
    var[,1] <- gsub(patterns[i], replacers[i], var[,1])
  }
  
  write.table(var, file.path(save_dir, paste0("models/",era,"/Variables_importance_",era,".txt")))
  
  var_plot <- plotVarImp(var, color = "#abd9e9")
  var_plot
  ggsave(file.path(save_dir, paste0("models/",era,"/Variables_importance_",era,".png")), var_plot , width = 6, height = 6)
  ggsave(file.path(save_dir, paste0("models/",era,"/Variables_importance_",era,".pdf")), var_plot , width = 6, height = 6)
  
  Figures[[era]] <- list(jk = jK,
                         roc = ROC,
                         var_imp = var)
  
  cli_progress_update()
}
cli_progress_done()
stopCluster(cl)  

PA_selection <- data.frame(EBA = 2, MBA = 2, LBA = 1, IA = 2)
write.table(PA_selection, file.path(save_dir,"models/PA_selection.txt"))

save(Figures, file = file.path(save_dir,"save/Figures_APM.RData"))
rm(list=setdiff(ls(), c("save_dir", "periods", "variables", "PA_selection")))

# 04 Prediction model ##########################################################
# 04.1 Prepare the data ========================================================

area <- st_read("./raw_data/shapefiles/Borders.gpkg", layer = "Survey_zones_merged")
cov <- st_read("./raw_data/shapefiles/Hex_grid.gpkg", layer = "Covariates")
pred <- cov[,-c(2:31)]
df_cov <- st_drop_geometry(cov)

cli_progress_bar(
  format = "Predictions {.val {era}} {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(periods), 
  clear = FALSE
)

cl <- makeCluster(4)
registerDoParallel(cl)

# 04.2 Run the predictions =====================================================

ths_PA <- data.frame(NULL)

for (era in periods) {
  cov_name <- c(paste0("Temp_",era), paste0("Prec_",era), paste0("Palaeosol_",era))
  cov_pred <- df_cov[,c(1:19)]
  cov_era <-  df_cov[cov_name]
  colnames(cov_era) <- c("Temp", "Prec", "Palaeosol")
  cov_pred <- cbind(cov_pred, cov_era)
  cov_pred <- na.omit(cov_pred)
  row.names(cov_pred) <- cov_pred$id
  cov_pred <- cov_pred[variables]
  
  load(file.path(save_dir, paste0("save/",era,"_MaxEnt.RData")))
  
  nb <- PA_selection[[era]]
  model <- Maxent_models[[nb]]$final_model  
  
  maps <- predict(model,
                  data = cov_pred,
                  fun = c("mean", "sd", "min", "max", "median"),
                  type = "cloglog")
  maps_df <- as.data.frame(maps)
  

  ths <- list()
  for (i in 1:4) {
    ths[[i]] <- SDMtune::thresholds(model@models[[i]], 
                                    type = "cloglog")
  }
  
  id_col <- ths[[1]][, 1, drop = FALSE]
  
  numeric_matrices <- lapply(ths, function(df) {
    as.matrix(df[, -1]) |> apply(2, as.numeric)
  })
  
  numeric_mean <- Reduce("+", numeric_matrices) / length(numeric_matrices)
  ths_mean <- data.frame(id_col, numeric_mean, check.names = FALSE)
  ths_PA[1,era] <- ths_mean[3, 2]
  maps_df$ths <- maps_df$mean
  maps_df$ths <- ifelse(maps_df$ths> ths_PA[1,era], 1, 0)
  
  maps_df$id <- row.names(cov_pred)
  pred_era <- merge(pred, maps_df, by = "id", all = TRUE)
  pred_era <- na.omit(pred_era)
  pred_era <- pred_era[,-1]
  
  st_write(pred_era, "./derived_data/03 - APM/maps/Predictions_maps.gpkg", layer = paste0("Prediction_",era),  append = FALSE)
  
  cli_progress_update()
}
cli_progress_done()

stopCluster(cl)

write.table(ths_PA, file.path(save_dir, "models/Thresholds.txt"))

rm(list=setdiff(ls(), c("save_dir", "periods", "variables", "PA_selection")))
# 04.3 Create raster maps ======================================================
dem <- rast("./raw_data/covariates_raw/DEM_smooth.tif")

for (era in periods) {
 sf <- st_read("./derived_data/03 - APM/maps/Predictions_maps.gpkg", layer = paste0("Prediction_",era))
 raster_mean  <- rasterize(vect(sf), dem, field = "mean", background=NA)
 raster_sd  <- rasterize(vect(sf), dem, field = "sd", background=NA)
 raster_binary  <- rasterize(vect(sf), dem, field = "ths", background=NA)
 
 # Plot mean map
 plotPred(raster_mean,
          lt = paste0("Site probality mean\nfor ", era, " period"),
          colorramp = c("#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"))
 
 # Plot SD map
 plotPred(raster_sd,
          lt = paste0("Site probality sd\nfor ", era, " period"),
          colorramp = c("#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"))
 
 plotPred(raster_binary,
          lt = paste0("Site binary values\nfor ", era, " period"),
          colorramp = c("#ffffbf", "darkgreen"))
 
 writeRaster(raster_mean, file.path(save_dir, paste0("maps/Prediction_maps_",era,".tif")), overwrite=TRUE)
 writeRaster(raster_binary, file.path(save_dir, paste0("maps/Prediction_maps_binary_",era,".tif")), overwrite=TRUE)
}  

rm(list=setdiff(ls(), c("save_dir", "periods", "variables", "PA_selection")))

# 04.4 Check model statistics ==================================================

# Function to evaluate metrics

eval_metrics <- function(values, map, model, test = NULL) {
  conf <- table(factor(values[["pred"]], levels = c(0, 1)), factor(values[["obs"]], levels = c(0, 1)))
  
  TP <- conf["1", "1"]
  TN <- conf["0", "0"]
  FP <- conf["1", "0"]
  FN <- conf["0", "1"]
  
  sensitivity <- ifelse((TP + FN) > 0, TP / (TP + FN), NA)
  specificity <- ifelse((TN + FP) > 0, TN / (TN + FP), NA)
  accuracy    <- (TP + TN) / sum(conf)
  
  expected_acc <- (((TP + FP) * (TP + FN) + (FN + TN) * (FP + TN)) / sum(conf)^2)
  kappa <- (accuracy - expected_acc) / (1 - expected_acc)
  
  tss <- SDMtune::tss(model, test =  test)
  auc <- SDMtune::auc(model, test = test)
  
  
  # Kvame gain as: gain = 1 - (pm / ps)
  pm <- as.numeric(global(map, fun = function(x) sum(x == 1, na.rm = TRUE) / sum(!is.na(x))))
  ps <- sum(values$obs == 1 & values$pred == 1)/sum(values$obs == 1)
  
  KG = 1 - (pm/ps)
  
  results <- data.frame(
    Metric      = c("Accuracy", "Kappa", "Sensitivity", "Specificity", "TSS", "AUC", "KG"),
    Value       = c(accuracy, kappa, sensitivity, specificity, tss, auc, KG)
  )
  if (!is.null(test)){
    test <- "test"
  }
  
  if (is.null(test)){
    test <- "train"
  }
  write.table(results, file.path(save_dir, paste0("models/Metrics_",test, "_" ,era,".txt")))
  
  return(results)
}


cli_progress_bar(
  format = "Metrics {.val {era}} {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(periods), 
  clear = FALSE
)

cl <- makeCluster(4)
registerDoParallel(cl)

for (era in periods) {
  load(file.path(save_dir, paste0("save/",era,"_MaxEnt.RData")))
  sf <- st_read("./derived_data/03 - APM/maps/Predictions_maps.gpkg", layer = paste0("Prediction_",era))
  
  nb <- PA_selection[[era]]
  model <- Maxent_models[[nb]]$final_model
  test <- Maxent_models[[nb]]$test
  
  # For training
  train_df <- cbind(model@data@coords, model@data@pa)
  train_df$id <- as.numeric(row.names(train_df))
  
  train_sf <- st_as_sf(train_df, coords = c("X", "Y"), crs = 32638) 
  train_sf <- st_intersection(train_sf, sf["ths"])
  train_sf <- train_sf[,-2]
  train_df <- st_drop_geometry(train_sf)
  colnames(train_df) <- c("obs", "pred")
  
  # For test
  test_df <- cbind(test@coords, test@pa)
  test_df$id <- as.numeric(row.names(test_df))
  
  test_sf <- st_as_sf(test_df, coords = c("X", "Y"), crs = 32638) 
  test_sf <- st_intersection(test_sf, sf["ths"])
  test_sf <- test_sf[,-2]
  test_df <- st_drop_geometry(test_sf)
  colnames(test_df) <- c("obs", "pred")
  
  map <- rast(file.path(save_dir, paste0("maps/Prediction_maps_binary_",era,".tif")))
  
  train_metrics <- eval_metrics(train_df, map, model)
  train_metrics
  
  test_metrics <- eval_metrics(test_df, map, model, test)
  test_metrics
  
  cli_progress_update()
}
cli_progress_done()
stopCluster(cl)

rm(list=setdiff(ls(), c("save_dir", "periods", "variables", "PA_selection")))

# 05 Create the pseudo-absence point from the APMs #############################
# 05.1 Create the opposite map =================================================
area <- st_read("./raw_data/shapefiles/Borders.gpkg", layer = "Survey_zones_merged") 
sites_surface <- st_read("./raw_data/shapefiles/Sites.gpkg", layer = "Sites_polygons")
dem <- rast("./raw_data/covariates_raw/DEM_smooth.tif")
load(file.path(save_dir, paste0("save/Pre-process.RData")))

negative_buffer <- st_buffer(sites_surface, dist = 500)
union_buffer <- st_union(negative_buffer)
mask <- st_difference(area, union_buffer)

for (era in periods) {
  sf <- st_read("./derived_data/03 - APM/maps/Predictions_maps.gpkg", layer = paste0("Prediction_",era))
  sf$absence <- 1 - sf$mean
  
  raster_abs  <- rasterize(vect(sf), dem, field = "absence", background=NA)
  plot(raster_abs, main = paste0("Weigthed maps of pseudo-absence for ",era))
  writeRaster(raster_abs, file.path(save_dir, paste0("maps/APMs_weights_map_",era, ".tif")), overwrite = TRUE)
  
}  

# 05.2 Sample the opposite to the presence =====================================

for (era in periods) {
  raster_abs <- rast(file.path(save_dir, paste0("maps/APMs_weights_map_",era, ".tif")))
  abs_mask <- mask(raster_abs, mask)
  abs_crop <- crop(abs_mask, mask)
  
  presence_sf <- cov_sites[[era]][,c(1:2)]
  presence_sf <- st_as_sf(presence_sf, coords = c("X", "Y"), crs = 32638) 
  
  set.seed(1070)
  points_abs <- spatSample(abs_crop, size = nrow(presence_sf), method = "weights", na.rm = TRUE, xy = TRUE)
  points_abs <- st_as_sf(points_abs, coords = c("x", "y"), crs = 32638)
  abs_df <- as.data.frame(st_coordinates(points_abs))
  write.csv(abs_df, file.path(save_dir, paste0("inputs/",era,"_opposite_presence.csv")), row.names = FALSE)
}

# 05.3 Plot maps ===============================================

for (era in periods) {
  pred_map <- rast(file.path(save_dir, paste0("maps/Prediction_maps_",era, ".tif")))
  weight_map <- rast(file.path(save_dir, paste0("maps/APMs_weights_map_",era, ".tif")))
  abs <- read.csv(file.path(save_dir, paste0("inputs/",era,"_opposite_presence.csv")))
  abs$type <- "Opposite to presence"
  presence <- cov_sites[[era]][,c(1:2)]
  presence$type <- "Presence"
  all_points <- rbind(abs, presence)
  all_points <- st_as_sf(all_points, coords = c("X", "Y"), crs = 32638)
  
  # For opposite APM map
  abs_df <- as.data.frame(weight_map, xy = TRUE, na.rm = TRUE)
  colnames(abs_df)[3] <- "prob_absence"
  
  gg1 <- ggplot() +
    geom_raster(data = abs_df, aes(x = x, y = y, fill = prob_absence)) +
    scale_fill_viridis_c(name = "Prob. of absence") +
    geom_sf(data = all_points, aes(color = type), size = 1, show.legend = "point") +
    scale_color_manual(values = c("Presence" = "#0079FF", "Opposite to presence" = "#d7191c")) +
    labs(title = paste0("Observation on MaxEnt \nopposite presence map for ", era)) +
    theme_void() +
    theme(legend.position = "none") 
  
  # For APM map
  pre_df <- as.data.frame(pred_map, xy = TRUE, na.rm = TRUE)
  colnames(pre_df)[3] <- "prob_presence"
  
  gg2 <- ggplot() +
    geom_raster(data = pre_df, aes(x = x, y = y, fill = prob_presence)) +
    scale_fill_viridis_c(name = "Prob. of presence") +
    geom_sf(data = all_points, aes(color = type), size = 1, show.legend = "point") +
    scale_color_manual(
      name = "Type of observation",
      values = c("Presence" = "#0079FF", "Opposite to presence" = "#d7191c")) +
    labs(title = paste0("Observation on MaxEnt \npresence map for ", era)) +
    theme_void() +
    theme(legend.position = "right")
  
  combined_plot <- gg1 + gg2 + plot_layout(ncol = 2)
  
  print(combined_plot)
  ggsave(file.path(save_dir, paste0("maps/",era,"_PA_map.png")), combined_plot, width = 10, height = 6)
  ggsave(file.path(save_dir, paste0("maps/",era,"_PA_map.pdf")), combined_plot, width = 10, height = 6)
}  


rm(list=setdiff(ls(), c("save_dir", "periods", "variables", "PA_selection")))

# 06 Final figures for publication #############################################

# 06.1 Import the layers =======================================================

APM_list <- list.files(file.path(save_dir, "maps/"), 
                            pattern = "Prediction" , 
                            full.names = TRUE, 
                            ignore.case = TRUE)

APM_maps <- lapply(APM_list[-9], rast)

area <- st_read("./raw_data/shapefiles/Borders.gpkg", layer = "Survey_zones_merged")
box <- ext(APM_maps[[1]])
box <- st_as_sf(as.polygons(box))
st_crs(box) <- 32638
non_area <- st_difference(box, area[[3]])

# 06.2 Run for the predictive values ===========================================

rasters <- list(EBA = APM_maps[[5]], MBA = APM_maps[[8]], LBA = APM_maps[[7]], IA = APM_maps[[6]])

# Map function
plots <- list()
  
for (era in periods) {
  raster <- rasters[[era]]
  study <- mask(raster, area)
  study <- crop(study, area)
  outside <- mask(raster, non_area)
  outside <- crop(outside, non_area)
  
  df_study <- as.data.frame(study, xy = TRUE)
  names(df_study)[3] <- "value"
  df_outside <- as.data.frame(outside, xy = TRUE)
  names(df_outside)[3] <- "value"
  
  plot <- ggplot() +
    geom_raster(data = df_outside, aes(x = x, y = y, fill = value), alpha = 0.4) +
    geom_raster(data = df_study, aes(x = x, y = y, fill = value)) +
    scale_fill_viridis_c(name = NULL) + 
    coord_equal() +
    annotate("text", 
             x = -Inf, y = Inf, 
             label = era,
             hjust = -1.3, vjust = 2.3,
             size = 2, 
             color = "black",
             fontface = "bold") +
    theme_void() +
    theme(legend.position = "none",
          plot.margin = margin(0, 0, 0, 0)
    )
  
  plots[[era]] <- plot
}

# Add the legend
p1_legend <- ggplot(df_study, aes(x = x, y = y, fill = value)) +
  geom_raster() +
  scale_fill_viridis_c(name = "Probability\nof sites") +
  coord_equal() +
  theme_void() +
  theme(legend.position = "right",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 4)
  )

g_full <- ggplotGrob(p1_legend)
legend_grob <- g_full$grobs[[which(sapply(g_full$grobs, function(x) x$name) == "guide-box")]]

# Create a grid
grid <- arrangeGrob(
  plots[[1]], plots[[2]],
  plots[[3]], plots[[4]],
  ncol = 2,
  nrow = 2,
  widths = unit(rep(1, 2), "null"),
  heights = unit(rep(1, 2), "null"),
  padding = unit(0, "pt")
)

tiff("../figures/Predictive_plot.tiff", width = 1400, height = 900, res = 300, bg = "transparent")
png("../figures/Predictive_plot.png", width = 1400, height = 900, res = 300, bg = "transparent")

grid.newpage()
grid.draw(arrangeGrob(
  grid,
  legend_grob,
  ncol = 2,
  widths = unit.c(unit(10, "cm"), unit(1.5, "cm"))
))
dev.off() 

# 06.3 Run for the binary values ===============================================

rasters <- list(EBA = APM_maps[[1]], MBA = APM_maps[[4]], LBA = APM_maps[[3]], IA = APM_maps[[2]])
ths <- read.table(file.path(save_dir, "models/Thresholds.txt"))

# Map function
plots <- list()

# Map function
for (era in periods) {
  raster <- rasters[[era]]
  study <- mask(raster, area)
  study <- crop(study, area)
  outside <- mask(raster, non_area)
  outside <- crop(outside, non_area)
  
  df_study <- as.data.frame(study, xy = TRUE)
  names(df_study)[3] <- "value"
  df_outside <- as.data.frame(outside, xy = TRUE)
  names(df_outside)[3] <- "value"
  
  plot <- ggplot() +
    geom_raster(data = df_outside, aes(x = x, y = y, fill = factor(value)), alpha = 0.4) +
    geom_raster(data = df_study, aes(x = x, y = y, fill = factor(value))) +
    scale_fill_manual(
      values = c("0" = "grey", "1" = "green4"),
      name = "Classe",
      labels = c("0" = "Absence", "1" = "Presence")
    ) +
    coord_equal() +
    annotate("text", 
             x = -Inf, y = Inf, 
             label = era,
             hjust = -1.3, vjust = 2.3,
             size = 2, 
             color = "black",
             fontface = "bold") +
    theme_void() +
    theme(legend.position = "none",
          plot.margin = margin(0, 0, 0, 0)
    )
  plots[[era]] <- plot
}

# Add the legend
p1_legend <- ggplot(df_study, aes(x = x, y = y, fill = factor(value))) +
  geom_raster() +
  scale_fill_manual(
    values = c("0" = "grey", "1" = "green4"),
    name = "Site presence\nbased on threshold",
    labels = c("0" = "Absence", "1" = paste0("Presence \n threholds: \n",
               "EBA = ", round(ths[1], digit = 3), "\n", 
               "MBA = ", round(ths[2], digit = 3), "\n", 
               "LBA = ", round(ths[3], digit = 3), "\n", 
               "IA = ", round(ths[4], digit = 3))))  +
  coord_equal() +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 6),
    legend.text = element_text(size = 4)
  )

g_full <- ggplotGrob(p1_legend)
legend_grob <- g_full$grobs[[which(sapply(g_full$grobs, function(x) x$name) == "guide-box")]]

# Create a grid
grid <- arrangeGrob(
  plots[[1]], plots[[2]],
  plots[[3]], plots[[4]],
  ncol = 2,
  nrow = 2,
  widths = unit(rep(1, 2), "null"),
  heights = unit(rep(1, 2), "null"),
  padding = unit(0, "pt")
)

tiff("../figures/Binary_plot.tiff", width = 1400, height = 900, res = 300, bg = "transparent")
png("../figures/Binary_plot.png", width = 1400, height = 900, res = 300, bg = "transparent")

grid.newpage()
grid.draw(arrangeGrob(
  grid,
  legend_grob,
  ncol = 2,
  widths = unit.c(unit(10, "cm"), unit(1.5, "cm"))
))
dev.off() 
