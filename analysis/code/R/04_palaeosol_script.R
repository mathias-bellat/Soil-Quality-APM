####################################################################
# This script is the digital paleo-soil mapping for the            #
# Northern Kurdistan region (Iraq) soils                           #                       
#                                                                  #                                                   
# Author: Mathias Bellat                                           #
# Affiliation : Tubingen University                                #
# Creation date : 08/12/2024                                       #
# E-mail: mathias.archaeology@gmail.com                            #
####################################################################


# 0 Environment setup ##########################################################

# 0.1 Prepare environment ======================================================

# Folder check
getwd()

# Set folder direction
save_dir <- file.path(getwd(),"analysis/data/derived_data/01 - Soil Indexes/Palaeosol")
setwd(dir="./analysis/data/raw_data/")

# Clean up workspace
rm(list = setdiff(ls(), "save_dir"))

# 0.2 Install packages =========================================================

install.packages("pacman")        
#Install and load the "pacman" package (allow easier download of packages)
library(pacman)
pacman::p_load(tidyr, sf, mapview, terra, clhs, mapview, corrplot, viridis, usdm, ggplot2, caret, cli, MLmetrics, 
               yardstick, pROC, gridExtra, ranger, randomForest)

# 0.3 Show session infos =======================================================

sessionInfo()

# 01 Import data sets ##########################################################

# 01.1 Import layers and AOI ===================================================
DEM <- rast("./covariates_raw/DEM_smooth.tif")
Soil <- rast("./covariates_raw/Soil.tif")
Geol <- rast("./covariates_raw/Geology.tif")
Geomorpho <- rast("./covariates_raw/Geomorphology.tif")
Precipitation <- rast("./01 - Soil Indexes/Palaeosol/WorldClim_BIO12.tif")
Temperature <- rast("./01 - Soil Indexes/Palaeosol/WorldClim_BIO01.tif")

# 1.2 Clean and prepare the covariates =========================================

# Transform the Soil
Soil <- as.factor(Soil)
levels(Soil) <- data.frame(ID = c(2:7,9:13),
                           classe = c("LP", "RG", "CCcm", "FL", "GY", "KZ", "VR", "CM", "CCrg", "CCvrfl", "CMvr"))

# Create a list of the different variables
stack <- c(DEM, Soil, Geol, Geomorpho, Precipitation, Temperature)
names(stack) <- c("DEM", "Soil", "Geology", "Geomorphology", "Precipitation", "Temperature")

# 1.3 Save and export the predictors ===========================================
writeRaster(stack ,filename = file.path(save_dir, "predictors_clhs.tif"), overwrite = TRUE)
plot(stack)

rm(list = setdiff(ls(), "save_dir"))

# 2 Create the Conditioned Latin Hypercube Sampling  ###########################
# 2.1 Import and prepare the files =============================================
predictors <- rast(file.path(save_dir,"predictors_clhs.tif"))
crs(predictors) <- "EPSG:32638"

# Convert the file into Data Frame
PredForMap  <- as.data.frame(predictors, xy=TRUE) 
stack_frame <- PredForMap[complete.cases(PredForMap),] # Remove NA values
stack_frame <- na.omit(stack_frame) 

# 2.2 Conditioned Latin Hypercube sampling parameters ==========================

# Select the predictors for the Conditioned Latin Hypercube
preds <- c(names(stack_frame[,-c(1:2)])) 

# Set the size of the sampling 
c = 5000

# Set a seed
set.seed(1070) 

# Run the sampling
res <- clhs(stack_frame[, preds], size = c, iter = 20000, simple = FALSE, progress = TRUE)

pdf(file.path(save_dir,"model/CLHS_iter.pdf"),    # File name
    width = 5, height = 6,  # Width and height in inches
    bg = "white",          # Background color
    colormodel = "cmyk")   # Color model 

dev.off()
plot(res)

# 2.3 Export the results =======================================================

CLHS_sampled_res <- stack_frame[res$index_samples, ] #fit the results with the line in the table
write.table(CLHS_sampled_res, file.path(save_dir, "CLHS.csv"), col.names = TRUE, sep = ";", row.names = FALSE, 
            fileEncoding = "UTF-8")

CLHS_sampled_sf <- st_as_sf(CLHS_sampled_res, coords = c("x", "y"), crs = 32638)
mapview(CLHS_sampled_sf)
rm(list = setdiff(ls(), "save_dir"))

# 03 Import data sets for model ################################################

# 03.1 Import soils infos ======================================================
CLHS <- read.csv(file.path(save_dir, "CLHS.csv"), sep=";")
DEM <- rast("./covariates_raw/DEM_smooth.tif")
Soil <- rast("./covariates_raw/Soil.tif")
covariates <- rast("./01 - Soil Indexes/Palaeosol/CHELSA_present.tif")
covariates <- c(covariates, DEM)

Soil <- as.factor(Soil)
levels(Soil) <- data.frame(ID = c(2:7,9:13),
                           classe = c("LP", "RG", "CCcm", "FL", "GY", "KZ", "VR", "CM", "CCrg", "CCvrfl", "CMvr"))

CLHS_soil <- terra::extract(Soil, CLHS[1:2], method = "simple")
CLHS_df <- cbind(CLHS[,1:2], CLHS_soil[,2])
CLHS_df[,3] <- as.factor(CLHS_df[,3]) 
plot(Soil)
plot(CLHS_df[,3])
CLHS_df[,3] <- droplevels(CLHS_df[,3])
  
# Extract the values of each band for the sampling location
df_cov <- raster::extract(covariates, CLHS_df[,1:2] , method = "bilinear")
df_cov <- as.data.frame(df_cov)
soil_infos <- cbind(CLHS_df, df_cov)
soil_infos <- soil_infos[,-4]
colnames(soil_infos) <- c("x", "y", "soil", colnames(soil_infos[4:22]), "DEM")
df_cov <- df_cov[,-1]
names(df_cov) <- colnames(soil_infos[4:23])
names(covariates) <- colnames(df_cov)

# 03.2 Export and save data ====================================================
writeRaster(covariates, file.path(save_dir,"predictors.tif"), overwrite = TRUE)
write.csv(df_cov, file.path(save_dir,"df_cov.csv"))
save(df_cov, soil_infos, file = file.path(save_dir,"save/Pre_process_model.RData"))
rm(list = setdiff(ls(), "save_dir"))

# 04 Check the data ############################################################

# 04.1 Import the data =========================================================
load(file = file.path(save_dir,"save/Pre_process_model.RData"))
covariates <- rast(file.path(save_dir,"predictors.tif"))

# 04.2 Plot and export the correlation matrix ==================================

pdf(file.path(save_dir,"model/Correlation_matrix.pdf"),    # File name
    width = 10, height = 10,  # Width and height in inches
    bg = "white",          # Background color
    colormodel = "cmyk")   # Color model 


# Correlation of the data
corrplot(cor(df_cov),  method = "color", col = viridis(200), 
         type = "upper", 
         addCoef.col = "black", # Add coefficient of correlation
         tl.col = "black", tl.srt = 45, # Text label color and rotation
         number.cex = 0.7, # Size of the text labels
         cl.cex = 0.7) # Size of the color legend text) # Color legend limits

dev.off()

# 04.3 Select with VIF correlation =============================================

vif <-vifcor(df_cov, th=0.80)
vif_df <- as.data.frame(vif@results)

vif_plot <- ggplot(vif_df, aes(x = reorder(Variables, VIF), y = VIF)) +
  geom_bar(stat = "identity", fill = "lightblue") +
  coord_flip() +
  theme_minimal() +
  labs(title = "VIF Values for soil", x = "Variables", y = "VIF") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

vif_plot

ggsave(file.path(save_dir,"model/VIF_soil.png"), vif_plot, width = 12, height = 8)
ggsave(file.path(save_dir,"model/VIF_soil.pdf"), vif_plot, width = 12, height = 8)

write.table(vif_df, file.path(save_dir,"model/vif_results.txt"))

# 04.4 Select with RFE correlation =============================================

y <- soil_infos$soil
set.seed(1070)
ctrl <- rfeControl(functions = rfFuncs,
                   method = "repeatedcv",
                   number = 10,
                   repeats = 3,
                   verbose = TRUE)


start_time <- Sys.time()

rfe_rf <- rfe(x = df_cov, y = y,
              sizes = c(5, 10, 15, 20),
              rfeControl = ctrl)

end_time <- Sys.time()
cat("Time spend :", round(difftime(end_time, start_time, units="secs"), 2), "secondes\n")


print(rfe_rf)
predictors(rfe_rf)
plot(rfe_rf)

imp <- varImp(rfe_rf)
imp_df <- data.frame(Variable = rownames(imp),
                     Importance = imp$Overall)
imp_selected <- imp_df[imp_df$Variable %in% predictors(rfe_rf), ]

# Plot ggplot
rfe_plot <- ggplot(imp_selected, aes(x = reorder(Variable, Importance), y = Importance)) +
  geom_bar(stat = "identity", fill = "lightblue") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Importance for RFE",
       x = "Variables",
       y = "Importance (Overall)") 

rfe_plot

ggsave(file.path(save_dir,"model/RFE_soil.png"), rfe_plot, width = 12, height = 8)
ggsave(file.path(save_dir,"model/RFE_soil.pdf"), rfe_plot, width = 12, height = 8)

write.table(imp_selected, file.path(save_dir,"model/rfe_results.txt"))
imp_selected$Variable <- sort(imp_selected$Variable)
covariates <- covariates[[imp_selected$Variable]]
writeRaster(covariates, file.path(save_dir,"predictors_selected.tif"), overwrite = TRUE)
save(rfe_rf, vif, file = file.path(save_dir,"save/Features_selection.RData"))

# 05 Pre models ################################################################

# 05.1 Pre-models preparation ==================================================

# Select the less correlated variables if you want to use RFE or VIF
SoilCovMLCon <- soil_infos[, colnames(soil_infos) %in% imp_selected$Variable] 

# Without VIF or RFE
#SoilCovMLCon <- soil_infos[, -c(1:3)] 

soil_infos[,c(3)] <- droplevels(soil_infos[,c(3)])
SoilCovMLCon <- cbind(SoilCovMLCon, soil_infos[,c(3)])
var_num <- length(SoilCovMLCon) - 1
preproc <- caret::preProcess(SoilCovMLCon[,1:var_num], method=c("range"))
SoilCovMLConTrans <- predict(preproc, SoilCovMLCon[,1:var_num])
SoilCovMLConTrans <- cbind(SoilCovMLConTrans, SoilCovMLCon[,var_num+1])
colnames(SoilCovMLConTrans) <- c(colnames(SoilCovMLConTrans[,1:var_num]),  "soil")

FormulaMLCon = as.formula(paste(names(SoilCovMLConTrans)[var_num+1]," ~ ",paste(names(SoilCovMLConTrans)[1:var_num],collapse="+")))

# 05.2 Develop pre-models ======================================================

# Define traincontrol
TrainControl <- trainControl(method="repeatedcv", 10, 3, allowParallel = TRUE, savePredictions=TRUE, verboseIter = TRUE)
seed=1070

cli_progress_bar(
  format = "  Running pre models {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = 4, clear = FALSE)

# Train different ML algorithms
#rpart (CART)
FitRpartCon <- train(FormulaMLCon, data=SoilCovMLConTrans, 
                     method="rpart", metric="Accuracy", trControl=TrainControl)
cli_progress_update()
print("CART done")

#Knn
FitKnnCon <- train(FormulaMLCon, data=SoilCovMLConTrans, 
                   method="knn", metric="Accuracy", trControl=TrainControl)
cli_progress_update()
print("Knn done")

# SVMr
FitSvrCon  <- train(FormulaMLCon, data=SoilCovMLConTrans, 
                    method="svmRadial", metric="Accuracy", trControl=TrainControl)
cli_progress_update()
print("SVM done")

# RF
FitRaFCon  <- train(FormulaMLCon, data=SoilCovMLConTrans, 
                    method="ranger", metric="Accuracy", trControl=TrainControl, importance = "impurity")
cli_progress_update()
print("RF done")
cli_progress_done()

# 05.3 Combine models statistics ===============================================
# Look at the primary results of ML

ModelConList <- list(CART=FitRpartCon, Knn=FitKnnCon,SVM=FitSvrCon, RF=FitRaFCon)
ResultsModelCon<- resamples(ModelConList)
SummaryModelCon <- summary(ResultsModelCon)
ScalesMolel <- list(x=list(relation="free"), y=list(relation="free"))
BwplotModelCon <- bwplot(ResultsModelCon, scales=ScalesMolel, main = "Comparative models")
plot(BwplotModelCon)

pdf(file.path(save_dir,"model/Models_results.pdf"),    # File name
    width = 10, height = 5,  # Width and height in inches
    bg = "white",          # Background color
    colormodel = "cmyk")   # Color model 
BwplotModelCon

dev.off()

# Calculate Error indices
Error1Con <- NaN*seq(length(FormulaMLCon))
for(j in 1:(2 * length(ModelConList))) { 
  Error1Con[j] <- mean(SummaryModelCon$values[[j]])
}
Error <- as.data.frame(Error1Con[c(1,3,5,7)])
Error <- cbind(Error, as.data.frame(Error1Con[c(2,4,6,8)]))
colnames(Error) <- c("Accuracy", "Kappa")
rownames(Error) <- c("CART", "Knn", "SVMr", "RF")

write.table(Error, file.path(save_dir,"model/Models_errors.txt"))
Error

# 06 Random forest final model #################################################

# 06.1 Develop final models ====================================================

#Split the data
set.seed(1070)
split <- createDataPartition(SoilCovMLConTrans[,var_num+1], p = 0.8, list = FALSE, times = 1)
Train_data <- SoilCovMLConTrans[ split,]
Test_data  <- SoilCovMLConTrans[-split,]

# Training control and hyperparameters
TrainControl <- trainControl(method="repeatedcv", 10, 3, allowParallel = TRUE, savePredictions=TRUE, 
                             verboseIter = TRUE, classProbs = TRUE, summaryFunction = multiClassSummary)


num_trees_values <- c(500, 750, 1000)

grid <- expand.grid(
  mtry = seq(1, ncol(Train_data) - 1),
  splitrule = "extratrees",
  min.node.size = 1
)

results <- list()
FinalRFCon <- list()
cli_progress_bar(
  format = "  Running final models {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}",
  total = length(num_trees_values), clear = FALSE)

# Test for every num.trees
for (num_trees in num_trees_values) {
  cat("Testing num.trees =", num_trees, "\n")
  set.seed(1070)
  model  <- train(FormulaMLCon, data=Train_data, 
                  method="ranger", metric="Accuracy", trControl=TrainControl, importance = "impurity",
                  tuneGrid = grid, num.trees = num_trees)

  FinalRFCon[[as.character(num_trees)]] <- model
  model$results$num.trees <- num_trees
  results[[as.character(num_trees)]] <- model$results
  cli_progress_update()
}
cli_progress_done()

final_results <- do.call(rbind, results)

# 06.2 Plot model tuning parameters ============================================
head(final_results[order(-final_results$Accuracy), ], 5)


gg1 <- ggplot(final_results, aes(x = mtry, y = Accuracy, color = factor(num.trees))) +
  geom_line() +
  geom_point() +
  labs(
    title = "Model performance regarding mtry and num.trees",
    x = "Number of variables used (mtry)",
    y = "Accuracy",
    color = "num.trees"
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 12),  
    legend.position = "bottom"          
  )

ggsave(file.path(save_dir, "model/Tuning_parameters.png"), gg1, width = 12, height = 8)
ggsave(file.path(save_dir,"model/Tuning_parameters.pdf"), gg1, width = 12, height = 8)
gg1

# 06.3 Final model metrics evaluation ==========================================

predictions <- predict(FinalRFCon[[3]]$finalModel, Test_data)
head(predictions$predictions)
predictions <- as.data.frame(predictions$predictions)
predictions$predicted <- colnames(predictions)[max.col(predictions, ties.method = "random")]
predictions$predicted <- as.factor(predictions$predicted)
predictions$real <- Test_data$soil
conf_matrix <- confusionMatrix(factor(predictions$predicted, levels = levels(predictions$real)), 
                               predictions$real)
print(conf_matrix)

# Function for a nice plot of a confusion matrix
predictions$predicted <- factor(predictions$predicted, levels = levels(Test_data$soil))
cm <- conf_mat(predictions, real, predicted)
p1 <- autoplot(cm, type = "heatmap") +
  scale_fill_gradient(low = "white", high = "steelblue")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Confusion Matrix",
       x = "Actual Class",
       y = "Predicted Class",
       fill = "Count")

# Function to plot ROC curves for all labels
plot_roc_curves <- function(data) {
  # Get probability columns
  prob_cols <- c("LP", "RG", "CCcm", "FL", "KZ", "VR", "CM", "CCrg")
  
  roc_data_list <- list()
  auc_values <- numeric()
  
  for(label in prob_cols) {
    true_binary <- data$real == label
    
    roc_obj <- roc(true_binary, data[[label]])
    auc_values[label] <- auc(roc_obj)
    
    roc_data_list[[label]] <- data.frame(
      FPR = 1 - roc_obj$specificities,
      TPR = roc_obj$sensitivities,
      Label = label
    )
  }
  
  
  all_roc_data <- do.call(rbind, roc_data_list)
  
  # Create AUC annotation text
  auc_text <- paste(names(auc_values), 
                    sprintf("%.3f", auc_values), 
                    sep = ": ", 
                    collapse = "\n")
  
  # Plot ROC curves
  ggplot(all_roc_data, aes(x = FPR, y = TPR, color = Label)) +
    geom_line() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
    theme_minimal() +
    labs(title = "ROC Curves for Each Class",
         x = "False Positive Rate",
         y = "True Positive Rate") +
    annotate("text", x = 0.75, y = 0.25, 
             label = paste("AUC values:\n", auc_text),
             hjust = 0, vjust = 0) +
    theme(legend.position = "right")
}

# Function to plot prediction confidence
plot_prediction_confidence <- function(data) {
  confidence_data <- data %>%
    dplyr::select(LP, RG, CCcm, FL, KZ, VR, CM, CCrg) %>%
    as.matrix() %>%
    apply(1, max) %>%
    data.frame(Confidence = ., 
               Correct = data$predicted == data$real)
  
  ggplot(confidence_data, aes(x = Confidence, fill = Correct)) +
    geom_histogram(position = "dodge", bins = 30) +
    scale_fill_manual(values = c("red", "green")) +
    theme_minimal() +
    labs(title = "Prediction Confidence Distribution",
         x = "Confidence Score",
         y = "Count",
         fill = "Correct Prediction")
}

# Function to plot class distribution
plot_class_distribution <- function(data) {
  classes <- levels(data$real)  # toutes les classes possibles
  
  actual_counts <- table(factor(data$real, levels = classes))
  predicted_counts <- table(factor(data$predicted, levels = classes))
  
  distribution_data <- data.frame(
    Class = classes,
    Actual = as.vector(actual_counts),
    Predicted = as.vector(predicted_counts)
  ) %>%
    pivot_longer(cols = c("Actual", "Predicted"),
                 names_to  = "Type", 
                 values_to = "Count")
  
  ggplot(distribution_data, aes(x = Class, y = Count, fill = Type)) +
    geom_bar(stat = "identity", position = "dodge") +
    scale_fill_manual(values = c("palevioletred", "steelblue")) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Class Distribution: Actual vs Predicted",
         x = "Class",
         y = "Count")
}

p2 <- plot_roc_curves(predictions)  
p3 <- plot_prediction_confidence(predictions)
p4 <- plot_class_distribution(predictions)

# Arrange plots in a grid
finalplot <- grid.arrange(p1, p2, p3, p4, ncol = 2)

ggsave(file.path(save_dir, "model/Plots_results_RF.pdf"), finalplot, width = 12, height = 8)
ggsave(file.path(save_dir, "model/Plots_results_RF.png"), finalplot, width = 12, height = 8)

# Calculate and print accuracy
accuracy <- sum(predictions$predicted == predictions$real) / nrow(predictions)
F1 <- F1_Score(predictions$predicted, predictions$real)
cat("Overall Accuracy:", round(accuracy * 100, 2), "and F1 score", round(F1 * 100, 2), "%\n")

# Calculate per-class metrics
class_metrics <- data.frame(
  Class = unique(predictions$real),
  Precision = NA,
  Recall = NA,
  F1_Score = NA
)

for(cls in class_metrics$Class) {
  true_pos <- sum(predictions$predicted == cls & predictions$real == cls)
  false_pos <- sum(predictions$predicted == cls & predictions$real != cls)
  false_neg <- sum(predictions$predicted != cls & predictions$real == cls)
  true_neg <- sum(predictions$predicted != cls & predictions$real != cls)
  
  precision <- true_pos / (true_pos + false_pos)
  recall <- true_pos / (true_pos + false_neg)
  f1 <- 2 * (precision * recall) / (precision + recall)
  accuracy <- sum(true_pos + true_neg) / (true_pos + false_pos + true_neg + false_neg)
  
  class_metrics[class_metrics$Class == cls, c("Precision", "Recall", "F1_Score", "Accuracy")] <- 
    c(precision, recall, f1, accuracy)
}

row.names(class_metrics) <- class_metrics[,1]
class_metrics <- class_metrics[,-1]
write.table(class_metrics, file.path(save_dir, "model/Metrics_RF.txt"))
print(round(class_metrics, 3))

# 06.4 Look at models covariates influences ====================================

importance_df <- as.data.frame(FinalRFCon[[3]]$finalModel$variable.importance)

# Convert row names (variables) to a column for ggplot
importance_df$scale <- (importance_df[,1]/sum(importance_df[,1])*100)
importance_df$Variable <- rownames(importance_df)

# Plot using ggplot2
gg1 <- ggplot(importance_df, aes(x = reorder(Variable, scale), y = scale)) +
  geom_bar(stat = "identity", fill = "lightblue") +
  coord_flip() +
  xlab("Covariates") +
  ylab("Importance scaled (%)") +
  ggtitle("Variable Importance from RF Model")


ggsave(file.path(save_dir, "model/Variables_importance.png"), gg1, width = 12, height = 8)
ggsave(file.path(save_dir, "model/Variables_importance.pdf"), gg1, width = 12, height = 8)
gg1

# 06.5 Save elements ===========================================================

RF_final_model <- FinalRFCon[[3]]$finalModel
save(RF_final_model, FinalRFCon, preproc, file = file.path(save_dir, "save/Models.RData"))
rm(list = setdiff(ls(), "save_dir"))

# 07 Prediction ################################################################
# Here run the 4.1 part for every periods (EBA, MBA, EBA and IA)
################################################################################
# 07.1 Import the data =========================================================
period <- c("EBA", "MBA", "LBA", "IA")
DEM <- rast("./covariates_raw/DEM_smooth.tif")
load(file.path(save_dir,"save/Models.RData"))

# If you made a VIF or RFE selection
rfe <- read.table(file.path(save_dir, "model/rfe_results.txt"))
rfe$Variable <- sort(rfe$Variable)

# 07.2 Set maps ================================================================

cli_progress_bar(
  format = paste0("Running predictions {era} {cli::pb_bar} {cli::pb_percent} [{cli::pb_current}/{cli::pb_total}] | \ ETA: {cli::pb_eta} - Time elapsed: {cli::pb_elapsed_clock}"),
  total = length(period), clear = FALSE)

for (era in period) {
  
  r <- rast(paste0("./01 - Soil Indexes/Palaeosol/CHELSA_PAST/cov_", era,".tif"))
  raster_stack <- c(r, DEM)
  names(raster_stack) <- c(names(r), "DEM")
  raster_stack <- raster_stack[[rfe$Variable]]
  terra::writeRaster(raster_stack, file.path(save_dir, paste0("Cov_selected_",era,".tif")), overwrite = TRUE)
  rm(raster_stack, r)

  # 07.3 Run predictions ========================================================= 
  Cov_rast <- rast(file.path(save_dir, paste0("Cov_selected_",era,".tif")))
  x_df <- as.data.frame(Cov_rast, xy=TRUE) 
  x_df[,-c(1:2)] <- predict(preproc, x_df[,-c(1:2)])
  predicted_block <- predict(RF_final_model, data = x_df[,-c(1:2)])
  prediction_class <- predicted_block$predictions
  prediction <- colnames(prediction_class)[max.col(prediction_class, ties.method = "random")]
  x_pred <- cbind(x_df[,1:2], prediction, prediction_class)
  mapping <- c("LP" = 2, "RG" = 3, "CCcm" = 4, "FL" = 5, "GY" = 6, "KZ" = 7, "VR" = 9, "CM" = 10, "CCrg" = 11, "CCvrfl" = 12, "CMvr" = 13 )
  x_pred$prediction <- as.numeric(mapping[x_pred$prediction])
  x_raster <- rast(x_pred, type = "xyz")
  crs(x_raster) <- "EPSG:32638"
  plot(x_raster$prediction)
  terra::writeRaster(x_raster, file.path(save_dir, paste0("maps/Palaeosol_",era,".tif")), overwrite = TRUE)
  cli_progress_update()
}
cli_progress_done()