## Functions for performing evaluation strip method

#Write a function to create evaluation strip predictions for each variable
ES_Predictions <- function(Enviro_df, Evaluation_Strip_Base, Evaluation_Strip_Base_Max, Evaluation_Strip_Base_Min, 
                           Evaluation_Strip_Range, BRT, GLM, k, Seed){
  #set the seed 
  set.seed(Seed)
  #define the rowMin and rowMax functions
  rowMax <- function(data) as.data.frame(sapply(as.data.frame(t(data)), max, na.rm = TRUE))
  rowMin <- function(data) as.data.frame(sapply(as.data.frame(t(data)), min, na.rm = TRUE))
  
  #For each model
  BRT_ES_Median <- list()
  BRT_ES_90 <- list()
  BRT_ES_10 <- list()
  GLM_ES_Median <- list()
  GLM_ES_90 <- list()
  GLM_ES_10 <- list()
  Fold_ES_Median <- list()
  Fold_ES_90 <- list()
  Fold_ES_10 <- list()
  for (i in 1:k){
    #Create a dataframe to hold the median evaluation strip predictions for each variable
    BRT_ES_Median[[i]] <- data.frame()
    BRT_ES_Median[[i]][1:1000,1:ncol(Enviro_df)] <- 0
    colnames(BRT_ES_Median[[i]]) <- colnames(Enviro_df)
    GLM_ES_Median[[i]] <- data.frame()
    GLM_ES_Median[[i]][1:1000,1:ncol(Enviro_df)] <- 0
    colnames(GLM_ES_Median[[i]]) <- colnames(Enviro_df)
    Fold_ES_Median[[i]] <- data.frame()
    Fold_ES_Median[[i]][1:1000,1:ncol(Enviro_df)] <- 0
    colnames(Fold_ES_Median[[i]]) <- colnames(Enviro_df)
    #Create a dataframe to hold the 90th quantile evaluation strip predictions for each variable
    BRT_ES_90[[i]] <- data.frame()
    BRT_ES_90[[i]][1:1000,1:ncol(Enviro_df)] <- 0
    colnames(BRT_ES_90[[i]]) <- colnames(Enviro_df)
    GLM_ES_90[[i]] <- data.frame()
    GLM_ES_90[[i]][1:1000,1:ncol(Enviro_df)] <- 0
    colnames(GLM_ES_90[[i]]) <- colnames(Enviro_df)
    Fold_ES_90[[i]] <- data.frame()
    Fold_ES_90[[i]][1:1000,1:ncol(Enviro_df)] <- 0
    colnames(Fold_ES_90[[i]]) <- colnames(Enviro_df)
    #Create a dataframe to hold the 10th quantile evaluation strip predictions for each variable
    BRT_ES_10[[i]] <- data.frame()
    BRT_ES_10[[i]][1:1000,1:ncol(Enviro_df)] <- 0
    colnames(BRT_ES_10[[i]]) <- colnames(Enviro_df)
    GLM_ES_10[[i]] <- data.frame()
    GLM_ES_10[[i]][1:1000,1:ncol(Enviro_df)] <- 0
    colnames(GLM_ES_10[[i]]) <- colnames(Enviro_df)
    Fold_ES_10[[i]] <- data.frame()
    Fold_ES_10[[i]][1:1000,1:ncol(Enviro_df)] <- 0
    colnames(Fold_ES_10[[i]]) <- colnames(Enviro_df)
  }
  
  #Loop through all of the variables and predict to their full range keeping all other predictors at their mean, max, or min
  for (i in 1:ncol(Enviro_df)){
    #set up the evaluation strip dataframes for predictor i
    #Median
    ES_Predictors_Median <- Evaluation_Strip_Base
    ES_Predictors_Median[,i] <- Evaluation_Strip_Range[,i]
    #90th quantile
    ES_Predictors_90 <- Evaluation_Strip_Base_Max
    ES_Predictors_90[,i] <- Evaluation_Strip_Range[,i]
    #10th quantile
    ES_Predictors_10 <- Evaluation_Strip_Base_Min
    ES_Predictors_10[,i] <- Evaluation_Strip_Range[,i]
    
    #Complete the predictions for each fold
    for (j in 1:k){
      #BRT_Predictions
      BRT_ES_Median[[j]][,i] <- predict.gbm(BRT[[j]][[1]], ES_Predictors_Median, type = "response")
      BRT_ES_90[[j]][,i] <- predict.gbm(BRT[[j]][[1]], ES_Predictors_90, type = "response")
      BRT_ES_10[[j]][,i] <- predict.gbm(BRT[[j]][[1]], ES_Predictors_10, type = "response")
      #GLM_Predictions
      GLM_ES_Median[[j]][,i] <- predict(GLM[[j]][[1]], ES_Predictors_Median, type = "response")
      GLM_ES_90[[j]][,i] <- predict(GLM[[j]][[1]], ES_Predictors_90, type = "response")
      GLM_ES_10[[j]][,i] <- predict(GLM[[j]][[1]], ES_Predictors_10, type = "response")
      #Determine the fold ES strip values
      BRT_Weight <- as.numeric(BRT[[j]][[2]]$AUC)/(as.numeric(BRT[[j]][[2]]$AUC) + as.numeric(GLM[[j]][[2]]))
      GLM_Weight <- as.numeric(GLM[[j]][[2]])/(as.numeric(BRT[[j]][[2]]$AUC) + as.numeric(GLM[[j]][[2]]))
      Fold_ES_Median[[j]][,i] <- BRT_Weight*BRT_ES_Median[[j]][,i] + GLM_Weight*GLM_ES_Median[[j]][,i]
      Fold_ES_90[[j]][,i] <- BRT_Weight*BRT_ES_90[[j]][,i] + GLM_Weight*GLM_ES_90[[j]][,i]
      Fold_ES_10[[j]][,i] <- BRT_Weight*BRT_ES_10[[j]][,i] + GLM_Weight*GLM_ES_10[[j]][,i]
    }
  }
  
  #Return all of the ES predictions
  return(list(Fold_ES_Median, Fold_ES_90, Fold_ES_10))
}

ES_Plotter <- function(ES_Data, var_id, var_name){
  
  #Select the data for the correct variable
  ES_Filter <- ES_Data %>% dplyr::filter(Pred == var_id)
  #Summarise the ES Data by PA_dataset and overall
  ES_PA <- ES_Filter %>% group_by(Row, PA_dataset, Enviro) %>% 
    dplyr::summarise(ES_10 = mean(ES_10), ES_Med = mean(ES_Med), ES_90 = mean(ES_90))
  ES_Overall <- ES_PA %>% group_by(Row, Enviro) %>% 
    dplyr::summarise(ES_10 = mean(ES_10), ES_Med = mean(ES_Med), ES_90 = mean(ES_90))
  
  ES_Filter$ID <- paste0(ES_Filter$PA_dataset, "-", ES_Filter$fold)
  
  #Create a plot with the ensemble response curves showing whefold#Create a plot with the ensemble response curves showing where extrapolation occurs beyond the training dataset and where present-day conditions end
  ES_ENS_Median_Plot <- ggplot() + 
    geom_line(data = ES_Filter, 
              aes(x = Enviro, y = ES_Med, group = ID), 
              linewidth = 0.5, 
              color = "grey",
              linetype = "solid") +
    geom_line(data = ES_PA, 
              aes(x = Enviro, y = ES_Med, group = PA_dataset), 
              linewidth = 0.75, 
              color = "black",
              linetype = "solid") +
    geom_line(data = ES_Overall, 
              aes(x = Enviro, y = ES_Med), 
              linewidth = 3, 
              color = "maroon", 
              linetype = "solid") +
    theme_cowplot() +
    ylab("LO") + 
    xlab(var_name)+ 
    theme(legend.position = "none") + 
    scale_y_continuous(labels = label_number(accuracy = 0.1), limits = c(0,1)) +
    guides(x.sec = "axis", y.sec = "axis") +
    theme(axis.line.y.left = element_line(size = 0.75, color = "black"), 
          axis.line.y.right = element_blank(), 
          axis.line.x.top = element_blank(), 
          axis.line.x.bottom = element_line(size = 0.75, color = "black"),
          axis.ticks.x.top = element_blank(), 
          axis.ticks.y.right = element_blank(), 
          axis.text.x.top = element_blank(), 
          axis.text.y.right = element_blank(),
          axis.title = element_markdown(size = 18),
          axis.text = element_text(size = 16), 
          axis.text.x = element_text(angle = 0))
  
  ES_ENS_90_Plot <- ggplot() + 
    geom_line(data = ES_Filter, 
              aes(x = Enviro, y = ES_90, group = ID), 
              linewidth = 0.5, 
              color = "grey",
              linetype = "solid") +
    geom_line(data = ES_PA, 
              aes(x = Enviro, y = ES_90, group = PA_dataset), 
              linewidth = 0.75, 
              color = "black",
              linetype = "solid") +
    geom_line(data = ES_Overall, 
              aes(x = Enviro, y = ES_90), 
              linewidth = 3, 
              color = "maroon", 
              linetype = "solid") +
    theme_cowplot() +
    ylab("LO") + 
    xlab(var_name)+ 
    theme(legend.position = "none") + 
    scale_y_continuous(labels = label_number(accuracy = 0.1), limits = c(0,1)) +
    guides(x.sec = "axis", y.sec = "axis") +
    theme(axis.line.y.left = element_line(size = 0.75, color = "black"), 
          axis.line.y.right = element_blank(), 
          axis.line.x.top = element_blank(), 
          axis.line.x.bottom = element_line(size = 0.75, color = "black"),
          axis.ticks.x.top = element_blank(), 
          axis.ticks.y.right = element_blank(), 
          axis.text.x.top = element_blank(), 
          axis.text.y = element_blank(),
          axis.title = element_markdown(size = 18),
          axis.text = element_text(size = 16), 
          axis.text.x = element_text(angle = 0))
  
  ES_ENS_10_Plot <- ggplot() + 
    geom_line(data = ES_Filter, 
              aes(x = Enviro, y = ES_10, group = ID), 
              linewidth = 0.5, 
              color = "grey",
              linetype = "solid") +
    geom_line(data = ES_PA, 
              aes(x = Enviro, y = ES_10, group = PA_dataset), 
              linewidth = 0.75, 
              color = "black",
              linetype = "solid") +
    geom_line(data = ES_Overall, 
              aes(x = Enviro, y = ES_10), 
              linewidth = 3, 
              color = "maroon", 
              linetype = "solid") +
    theme_cowplot() +
    ylab("LO") + 
    xlab(var_name)+ 
    theme(legend.position = "none") + 
    scale_y_continuous(labels = label_number(accuracy = 0.1), limits = c(0,1)) +
    guides(x.sec = "axis", y.sec = "axis") +
    theme(axis.line.y.left = element_line(size = 0.75, color = "black"), 
          axis.line.y.right = element_blank(), 
          axis.line.x.top = element_blank(), 
          axis.line.x.bottom = element_line(size = 0.75, color = "black"),
          axis.ticks.x.top = element_blank(), 
          axis.ticks.y.right = element_blank(), 
          axis.text.x.top = element_blank(), 
          axis.text.y = element_blank(),
          axis.title = element_markdown(size = 18),
          axis.text = element_text(size = 16), 
          axis.text.x = element_text(angle = 0))
  
  #Combine all of the plots
  ES_Plot <- ES_ENS_Median_Plot + ES_ENS_90_Plot + ES_ENS_10_Plot + plot_layout(axis_titles = "collect")
  
  #return the plot
  return(ES_Plot)
  
}

ES_Factor_Plotter <- function(ES_Data, var_id, var_name){
  
  #Select the data for the correct variable
  ES_Filter <- ES_Data %>% dplyr::filter(Pred == var_id)
  ES_Filter$Enviro <- as.factor(ES_Filter$Enviro)
  #Summarise the ES Data by PA_dataset and overall
  ES_PA <- ES_Filter %>% group_by(Row, PA_dataset, Enviro) %>% 
    dplyr::summarise(ES_10 = mean(ES_10), ES_Med = mean(ES_Med), ES_90 = mean(ES_90))
  ES_Overall <- ES_PA %>% group_by(Enviro) %>% 
    dplyr::summarise(ES_10 = mean(ES_10), ES_Med = mean(ES_Med), ES_90 = mean(ES_90))
  
  ES_Filter$ID <- paste0(ES_Filter$PA_dataset, "-", ES_Filter$fold)
  
  #Create a plot with the ensemble response curves showing whefold#Create a plot with the ensemble response curves showing where extrapolation occurs beyond the training dataset and where present-day conditions end
  ES_ENS_Median_Plot <- ggplot() + 
    geom_col(data = ES_Overall, 
              aes(x = Enviro, y = ES_Med), 
              fill = "maroon") +
    theme_cowplot() +
    ylab("LO") + 
    xlab(var_name)+ 
    theme(legend.position = "none") + 
    scale_y_continuous(labels = label_number(accuracy = 0.1), limits = c(0,1)) +
    guides(x.sec = "axis", y.sec = "axis") +
    theme(axis.line.y.left = element_line(size = 0.75, color = "black"), 
          axis.line.y.right = element_blank(), 
          axis.line.x.top = element_blank(), 
          axis.line.x.bottom = element_line(size = 0.75, color = "black"),
          axis.ticks.x.top = element_blank(), 
          axis.ticks.y.right = element_blank(), 
          axis.text.x.top = element_blank(), 
          axis.text.y.right = element_blank(),
          axis.title = element_markdown(size = 18),
          axis.text = element_text(size = 16), 
          axis.text.x = element_text(angle = 0))
  
  ES_ENS_90_Plot <- ggplot() + 
    geom_col(data = ES_Overall, 
              aes(x = Enviro, y = ES_90), 
              fill = "maroon") +
    theme_cowplot() +
    ylab("LO") + 
    xlab(var_name)+ 
    theme(legend.position = "none") + 
    scale_y_continuous(labels = label_number(accuracy = 0.1), limits = c(0,1)) +
    guides(x.sec = "axis", y.sec = "axis") +
    theme(axis.line.y.left = element_line(size = 0.75, color = "black"), 
          axis.line.y.right = element_blank(), 
          axis.line.x.top = element_blank(), 
          axis.line.x.bottom = element_line(size = 0.75, color = "black"),
          axis.ticks.x.top = element_blank(), 
          axis.ticks.y.right = element_blank(), 
          axis.text.x.top = element_blank(), 
          axis.text.y = element_blank(),
          axis.title = element_markdown(size = 18),
          axis.text = element_text(size = 16), 
          axis.text.x = element_text(angle = 0))
  
  ES_ENS_10_Plot <- ggplot() + 
    geom_col(data = ES_Overall, 
              aes(x = Enviro, y = ES_10), 
              fill = "maroon") +
    theme_cowplot() +
    ylab("LO") + 
    xlab(var_name)+ 
    theme(legend.position = "none") + 
    scale_y_continuous(labels = label_number(accuracy = 0.1), limits = c(0,1)) +
    guides(x.sec = "axis", y.sec = "axis") +
    theme(axis.line.y.left = element_line(size = 0.75, color = "black"), 
          axis.line.y.right = element_blank(), 
          axis.line.x.top = element_blank(), 
          axis.line.x.bottom = element_line(size = 0.75, color = "black"),
          axis.ticks.x.top = element_blank(), 
          axis.ticks.y.right = element_blank(), 
          axis.text.x.top = element_blank(), 
          axis.text.y = element_blank(),
          axis.title = element_markdown(size = 18),
          axis.text = element_text(size = 16), 
          axis.text.x = element_text(angle = 0))
  
  #Combine all of the plots
  ES_Plot <- ES_ENS_Median_Plot + ES_ENS_90_Plot + ES_ENS_10_Plot + plot_layout(axis_titles = "collect")
  
  #return the plot
  return(ES_Plot)
  
}