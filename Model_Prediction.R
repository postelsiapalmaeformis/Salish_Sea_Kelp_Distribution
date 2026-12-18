#Function for creating the final model predictions and quantifying uncertainty in these
#Create a function for prediction and uncertainty quantification
Prediction <- function(BRT, Glm, Enviro_Layers, k, Seed){
    
  #Set Seed
  set.seed(Seed)

  #Set up a list to store predictions and uncertainty for each CV fold
  All_Predictions <- list()
  count <- 0
  Fold_Predictions <- list()
  Fold_Uncertainty <- list()
  #Loop through each CV fold and create predictions weighted by AUC of the two models, quantify prediction uncertainty for each CV fold
  for (i in 1:k){
    #Predict using the BRT
    BRT_Spat_Preds <- terra::predict(Enviro_Layers, BRT[[i]][[1]], na.rm = TRUE, type = "response")
    #Advance the count
    count <- count + 1
    #Add the BRT Prediction the the All predictions list
    All_Predictions[[count]] <- BRT_Spat_Preds
    #Predict using the GLM
    GLM_Spat_Preds <- terra::predict(Enviro_Layers, Glm[[i]][[1]], na.rm = TRUE, type = "response")
    #Advance Count
    count <- count + 1
    #Add the GLM Prediction the the All predictions list
    All_Predictions[[count]] <- GLM_Spat_Preds
    #Determine the weight to give to each model's predictions
    BRT_Weight <- as.numeric(BRT[[i]][[2]]$AUC)/(as.numeric(BRT[[i]][[2]]$AUC) + as.numeric(Glm[[i]][[2]]))
    GLM_Weight <- as.numeric(Glm[[i]][[2]])/(as.numeric(BRT[[i]][[2]]$AUC) + as.numeric(Glm[[i]][[2]]))
    #Create the final prediction
    Fold_Predictions[[i]] <- BRT_Weight*BRT_Spat_Preds + GLM_Weight*GLM_Spat_Preds
    #Calculate the stderr between model predictions 
    Fold_Uncertainty[[i]] <- terra::stdev(BRT_Spat_Preds, GLM_Spat_Preds)/sqrt(2)
    gc()
  }
  
  #Create a raster stack of all the predictions
  All_Pred_Stack <- terra::rast(All_Predictions)
  #Create a raster stack of all the CV Predictions
  Fold_Pred_Stack <- terra::rast(Fold_Predictions)
  #Create a raster stack of fold uncertainty values
  Model_U_Stack <- terra::rast(Fold_Uncertainty)
  
  #Calculate the total average of predictions across all CVs
  PA_Pred <- terra::mean(Fold_Pred_Stack, na.rm = TRUE)
  #Calculate the CV uncertainty as stderr
  CV_Uncertainty <- terra::stdev(Fold_Pred_Stack, na.rm = TRUE)/sqrt(2)
  gc()
  
  #Return all of these generated rasters
  return(list(terra::wrap(PA_Pred), 
              terra::wrap(All_Pred_Stack), 
              terra::wrap(CV_Uncertainty), 
              terra::wrap(Model_U_Stack)))
}

#Functions for determining the optimal theshold for turning likelihood of occurrence into a binary presence/absence prediction using ommission error/TSS
#Function for determining the optimal TSS and Omission Error cutoff
Optimize_Threshold <- function(Overall_Data, BRT_list, GLM_list, PA_num, klist, Seed_list){
  
  Overall_Data$exp <- factor(Overall_Data$exp, levels = c("1", "2", "3", "4"))
  Overall_Data$rock <- factor(Overall_Data$rock, levels = c("0", "1"))
  
  #Make a list of the overall dataset
  Data_list <- list()
  for (i in 1:PA_num){
    Data_list[[i]] <- Overall_Data
  }
  
  #foreach PA set of models
  PA_Predictions <- foreach::foreach(BRT = BRT_list, 
                                     Glm = GLM_list, 
                                     Data = Data_list, 
                                     k = klist,
                                     Seed = Seed_list,
                                     .packages = c("tidyverse", "gbm", "dismo")) %dopar% {
    #set seed
    set.seed(Seed)
    #Set up a dataframe to store predictions for each CV fold
    Data_Predictions <- data.frame(seq(from = 0, to = 0, length = nrow(Data)))
    #Loop through each CV fold and create predictions weighted by AUC of the two models
    for (i in 1:k){
      BRT_Data_Preds <- predict.gbm(BRT[[i]][[1]], Data, type = "response")
      GLM_Data_Preds <- predict.glm(Glm[[i]][[1]], Data, type = "response")
      BRT_Weight <- as.numeric(BRT[[i]][[2]]$AUC)/(as.numeric(BRT[[i]][[2]]$AUC) + as.numeric(Glm[[i]][[2]]))
      GLM_Weight <- as.numeric(Glm[[i]][[2]])/(as.numeric(BRT[[i]][[2]]$AUC) + as.numeric(Glm[[i]][[2]]))
      Data_Predictions[,i] <- BRT_Weight*BRT_Data_Preds + GLM_Weight*GLM_Data_Preds
    }
    Predictions <- rowMeans(Data_Predictions)
    return(Predictions)
  }
  
  #Average the predictions from all PA models for further threshold tuning
  All_Predictions <- as.data.frame(PA_Predictions[[1]])
  for (i in 2:PA_num){
    All_Predictions[,i] <- PA_Predictions[[i]]
  }
  Threshold_Data <- Overall_Data
  Threshold_Data$Predict <- rowMeans(All_Predictions)
  
  #Set up a dataframe to house TSS and Omission Error Values 
  TSS <- data.frame(seq(from = 0, to = 1, length.out = 1000),(0:0),(0:0))
  colnames(TSS) <- c("Threshold", "TSS", "OErr")
  
  #Now loop through a bunch of different potential thresholds and calculate TSS and omission error
  for (i in 1:length(TSS$Threshold)){
    Threshold_Data$Binary <- (Threshold_Data$Predict > TSS$Threshold[i])
    Threshold_Data$Binary <- as.numeric(Threshold_Data$Binary)
    TP <- nrow(dplyr::filter(Threshold_Data,as.factor(Threshold_Data$Occurrence) == 1 & as.factor(Threshold_Data$Binary) == 1))
    TN <- nrow(dplyr::filter(Threshold_Data,as.factor(Threshold_Data$Occurrence) == 0 & as.factor(Threshold_Data$Binary) == 0))
    FP <- nrow(dplyr::filter(Threshold_Data,as.factor(Threshold_Data$Occurrence) == 0 & as.factor(Threshold_Data$Binary) == 1))
    FN <- nrow(dplyr::filter(Threshold_Data,as.factor(Threshold_Data$Occurrence) == 1 & as.factor(Threshold_Data$Binary) == 0))
    TPR <- TP/(TP+FN)
    FPR <- FP/(TN+FP)
    TSS$TSS[i] <- TPR - FPR
    TSS$OErr[i] <- nrow(dplyr::filter(Threshold_Data, Occurrence == 1 & Predict < TSS$Threshold[i]))/nrow(dplyr::filter(Threshold_Data, Occurrence == 1))
  }
  
  #Generate and return output
  Output <- list(Threshold_Data, TSS)
  return(Output)
}

#Function to create a plot of the density of true and false negative predictions
Density_Plot <- function(Threshold_Data, Threshold){
  #Create a data frame for the plot
  Density_Plot_Frame <- Threshold_Data %>% dplyr::select(Occurrence, Predict)
  Density_Plot_Frame$Occurrence <- as.factor(Density_Plot_Frame$Occurrence)
  
  #Create a column that states whether something is a true or false positive or negative
  Density_Plot_Frame$Nature <- 0
  Density_Plot_Frame$Nature <- ifelse(Density_Plot_Frame$Occurrence == 0 & Density_Plot_Frame$Predict <= Threshold, "True Negative", ifelse(Density_Plot_Frame$Occurrence == 0 & Density_Plot_Frame$Predict > Threshold, "False Positive", ifelse(Density_Plot_Frame$Occurrence == 1 & Density_Plot_Frame$Predict > Threshold, "True Positive", ifelse(Density_Plot_Frame$Occurrence == 1 & Density_Plot_Frame$Predict <= Threshold, "False Negative", Density_Plot_Frame$Nature))))
  Density_Plot_Frame$Nature <- as.factor(Density_Plot_Frame$Nature)
  
  #Create the plot
  Density_Plot <- ggplot(Density_Plot_Frame) + geom_hline(yintercept = Threshold, color = "#5A5A5A", linetype = "longdash", size = 0.75) + geom_point(aes(x = Occurrence, y = Predict, colour = Nature), position = "jitter", pch = 19, size = 3, alpha = 0.5) + scale_color_manual(values = c("#FDE725FF", "#55C667FF", "#404788FF", "#238A8DFF")) + theme_cowplot() + xlab("Observed Presence (1) or Absence (0)") + ylab("Predicted Likelihood of Occurrence") + guides(x.sec = "axis", y.sec = "axis")+theme(axis.line.y.left = element_line(size = 0.75, color = "black"), axis.line.y.right = element_line(size = 0.75, color = "black"), axis.line.x.top = element_line(size = 0.75, color = "black"), axis.line.x.bottom = element_line(size = 0.75, color = "black"),axis.ticks.x.top = element_blank(), axis.ticks.y.right = element_blank(), axis.text.x.top = element_blank(), axis.text.y.right = element_blank()) + theme(legend.position = "bottom", legend.justification = "center", legend.title = element_blank())+ geom_violin(aes(x = Occurrence, y = Predict), color = "black", alpha = 0, size = 0.75) + theme(axis.text = element_text(size=14), axis.title = element_text(size = 16), legend.text = element_text(size = 16))
  
  return(Density_Plot)
}

#Function for averaging model residuals and aggregating to plot for inspection
Model_Residuals <- function(BRT, Glm, Data, Enviro_Layers, k){

  #Create a list to store CV residuals in
  CV_residuals <- list()
  #Calculate the average residuals for each CV fold
  for (i in 1:k){
    #Filter out the training points for each fold
    Points <- sf::st_as_sf(Data)
    Points <- Points %>% dplyr::filter(fold != i & fold <= k)
    #Add the residuals to these points
    Points$residuals <- rowMeans(data.frame(BRT[[i]][[1]]$residuals, Glm[[i]][[1]]$residuals))
    Points <- terra::vect(Points)
    Resid_rast <- terra::rasterize(Points, Enviro_Layers, field = "residuals", fun = "mean", na.rm = TRUE)
    CV_residuals[[i]] <- Resid_rast
  }
  #Create a raster stack of all the CV_residuals 
  Residual_Stack <- terra::rast(CV_residuals)
  #Calculate the total average residuals and aggregate for visual inspection
  Mean_Residuals <- terra::mean(Residual_Stack, na.rm = TRUE) %>% terra::aggregate(fact = 20, fun = "mean", na.rm = TRUE)
  #wrap the mean residuals
  Mean_Residuals_W <- terra::wrap(Mean_Residuals)
  return(Mean_Residuals_W)
}

#Function for creating masks for geographic and environmental extrapolation in the study region
Kelp_Masks <- function(Kelp_Data, Enviro_Layers, PA_num){
  #Create a list of all the predictors
  Predictor_list <- names(Enviro_Layers)
  #Turn all of the Training datasets into one long training dataset
  Data <- Kelp_Data[[1]]
  for (i in 2:PA_num){
    Data <- rbind(Data, Kelp_Data[[i]])
  }
  #Update exp and rock columns to be factors
  Data$exp <- as.factor(Data$exp)
  Data$rock <- as.factor(Data$rock)
  #Select only the data columns that are predictors
  Data <- Data %>% dplyr::select(all_of(Predictor_list))
  
  EMask <- mop::mop(m = Data,
                    g = Enviro_Layers, 
                    type = "simple", 
                    calculate_distance = FALSE, 
                    fix_NA = TRUE, 
                    percentage = 100, 
                    parallel = TRUE, 
                    n_cores = 4, 
                    progress_bar = TRUE)
  
  return(EMask$mop_simple)
}